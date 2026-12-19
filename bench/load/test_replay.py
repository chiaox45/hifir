###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Small deterministic controls for the replay and offline analysis."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from replay import STEPS, probes, sample, scores, solve
from report import panel, summarize


class ReplayTests(unittest.TestCase):
    def test_recipe(self):
        rng = lambda k: np.random.Generator(np.random.PCG64(77 + k))
        mag = abs(rng(0).normal(size=40))
        mag /= np.linalg.norm(mag)
        p = probes(77, 40)
        for i in (0, 1):
            np.testing.assert_array_equal(
                p[i], mag * rng(i + 1).choice([-1.0, 1.0], 40)
            )
        np.testing.assert_array_equal(p[2], np.ones(40) / np.sqrt(40))
        np.testing.assert_array_equal(
            p[3], rng(3).choice([-1.0, 1.0], 40) / np.sqrt(40)
        )
        self.assertEqual(
            sample(77, 40), sorted(rng(4).choice(40, 8, replace=False) + 1)
        )
        self.assertEqual(sample(77, 2), [1, 2])
        self.assertEqual(sample(77, 0), [])

    def test_destination(self):
        e = {"vo": 0.11, "vi": 0.09}
        for i in range(4):
            for k, x in zip(
                ("y", "do", "di", "mo", "mi"),
                (1.0, 0.0, (-1) ** i * 0.09, 0.0, 0.09),
                strict=True,
            ):
                e[k + str(i)] = x
        a, b = scores(e)
        self.assertLess(a["magnitude"], 0)
        self.assertGreater(b["absolute"], 0)
        self.assertGreater(a["actual"], 0)
        self.assertEqual(a["actual"], b["wrong"])
        self.assertLess(b["actual"], 0)

    def test_first_cycle(self):
        def identity(b):
            identity.calls += 1
            return b.copy()

        identity.calls = 0

        def drive(a, b, path=None):
            return solve(a, identity, b, np.zeros(len(b)), None, path)[0]

        swap = drive(np.eye(2)[::-1], np.array([1.0, 0.0]))
        np.testing.assert_allclose(swap["curve"], [1.0, 0.0], atol=1e-14)
        self.assertEqual(drive(np.zeros((2, 2)), np.ones(2))["flag"], "breakdown")
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "images.npz"
            a = np.diag(np.geomspace(1, 500, 32))
            b = np.ones(32)
            r = drive(a, b, path)
            self.assertGreater(r["calls"], 16)
            with np.load(path) as z:
                np.testing.assert_allclose(z["W"][:, 0], a @ b / np.linalg.norm(b))
                self.assertEqual(z["W"].shape, (32, 16))

    def test_denominators(self):
        def result(n, r, flag="ok"):
            return {
                "calls": n,
                "flag": flag,
                "curve": [r] * n,
                "diag": {
                    str(k): {"delta": 0.75, "lead_change": 0.0} for k in STEPS if k <= n
                },
            }

        data = {"factor": [{"nnz": 100}], "attempt": [{"committed": 3}] * 2}
        scan = {"solutions": [result(3, 1.0), result(5, 1.0)], "data": data}
        values = {"wrong": -1, "blind": -1, "ones": -1, "absolute": -1, "magnitude": -1}
        row = {
            "scores": [dict(actual=1, **values), dict(actual=-1, **values)],
            "solutions": [result(2, 0.5, "breakdown"), result(4, 0.5)],
            "data": data,
        }
        r = summarize(scan, [row])
        self.assertEqual(r["steps"][4]["paired"], 1)
        self.assertEqual(r["rules"]["force"]["delta4"], 0.75)
        self.assertEqual(r["rules"]["actual"]["delta4"], 0.0)
        self.assertEqual(r["rules"]["actual"]["calls_saved"], (3 - 97) / 2)
        self.assertEqual(r["rules"]["actual"]["added_failures"], 1)
        self.assertEqual(panel([r] * 8, 42)["status"], "insufficient coverage")
        row["scores"].reverse()
        scan["solutions"][0] = result(6, 1.0)
        row["solutions"][0] = result(6, 0.5)
        rows = [summarize(scan, [row] * 8) for _ in range(8)]
        self.assertEqual(panel(rows, 42)["status"], "thresholds met")
        rows[0]["rules"]["actual"]["added_failures"] = 1
        self.assertEqual(panel(rows, 42)["status"], "retain")


if __name__ == "__main__":
    unittest.main()
