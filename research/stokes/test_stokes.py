# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Small, standalone regression tests. Run this file directly."""

import tempfile
import unittest
from argparse import Namespace
from pathlib import Path

import numpy as np
from assemble import export, operators, profile, system
from check import check, stability
from element import element_patch
from reference import physical, run, solve


class Fixtures(unittest.TestCase):
    def test_patch(self):
        for d in (1, 10000):
            ops = operators(6, d)
            row = check(ops)
            self.assertEqual(row["rows"], 2 * 11**2 + 48)
            self.assertLess(row["momentum"], 1e-9)
            self.assertLess(row["continuity"], 1e-14)
            self.assertLess(max(element_patch(ops[0], ops[2], ops[3], np.float64)), 1e-9)
            self.assertGreater(stability(ops)["beta_dense"], 0.3)

    def test_smooth(self):
        # Check sign, scaling and convergence against the continuous fields.
        errors = []
        for n in (6, 12):
            ops = operators(n, 1)
            x, y = ops[0].T
            X, Y = profile(x), profile(y)
            nv = (n + 1) ** 2
            row = []
            for poisson in (True, False):
                A, b, _, ids, _ = system(ops, "smooth", poisson=poisson)
                fields = physical(solve(A, b), ids, ops)
                if poisson:
                    target = (X[0] * Y[0])[:nv]
                else:
                    target = np.r_[X[0] * Y[1], -X[1] * Y[0]]
                    row.append(abs(fields[1] - (x + y - 1)[:nv]).max())
                row.append(abs(fields[0] - target).max() / abs(target).max())
            errors.append(row)
        self.assertTrue(np.all(np.array(errors[1]) < 0.5 * np.array(errors[0])), errors)

    def test_round_trip(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = Namespace(
                out=Path(tmp) / "case",
                n=6,
                denominator=10,
                su2=None,
                load="discrete",
                seed=19,
                order=17,
                pin=48,
                poisson=False,
                solution=None,
            )
            export(args, operators(6, 10), {})
            args.solution = args.out / "exact.f64"
            report = run(args)
            self.assertLess(report["gauge"]["pressure_l2"], 1e-10)
            self.assertLess(report["vs_reference"]["h1"], 1e-10)
            self.assertLess(report["trial"]["omitted"], 1e-14)
            self.assertLess(report["trial"]["rho"], 1e-14)
            args.seed += 1
            with self.assertRaisesRegex(ValueError, "rhs"):
                run(args)


if __name__ == "__main__":
    unittest.main()
