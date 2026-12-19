# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Dense oracle for asymmetric partitions and interactions."""

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from actions import Level, Pressure, check_columns
from numpy.testing import assert_allclose
from scipy.sparse import csc_matrix, csr_matrix


def tiny(path):
    rng = np.random.default_rng(1729)
    k = rng.normal(size=(5, 5))
    k = k.T @ k + np.eye(5)
    b = rng.normal(size=(2, 5))
    a = np.block([[k, b.T], [b, np.zeros((2, 2))]])
    p = np.array([0, 2, 6, 4, 5, 3, 1])
    q = np.array([3, 0, 2, 5, 1, 4, 6])
    s, t = rng.uniform(0.1, 4, size=(2, 7))
    for key, v in zip("pqst", [p, q, s, t]):
        v.astype("<i4" if key in "pq" else "<f8").tofile(path / ("l1" + key))
    z = (s[:, None] * a * t)[p][:, q]

    def save(name, x, kind=csc_matrix):
        mat = kind(x)
        mat.indptr.astype("<i8").tofile(path / (name + "ptr"))
        mat.indices.astype("<i4").tofile(path / (name + "ind"))
        mat.data.tofile(path / (name + "val"))

    save("l1E", z[2:, :2])
    save("l1F", z[:2, 2:])
    save("l1L", [[0.0, 0.0], [-0.7, 0.0]])
    save("l1U", [[0.0, 0.3], [0.0, 0.0]])
    d = np.array([2.0, -1.0])
    d.tofile(path / "l1d")
    left, right = rng.normal(size=(2, 5, 2))
    for stage in ("pre", "post"):
        if stage == "post":
            left[1, 0] = right[3, 0] = 0
        save("c1" + stage + "L", left, csr_matrix)
        save("c1" + stage + "U", right.T)
    tail = z[2:, 2:] - (left * d) @ right.T
    save("c1S", tail, csr_matrix)
    step = Level(path, 1, csr_matrix(a), 2, [(np.arange(7), np.ones(7))] * 2)
    return step, a, p, q, tail / s[p[2:], None] / t[q[2:]]


class TestActions(unittest.TestCase):
    def test_signed(self):
        with TemporaryDirectory() as folder:
            step, a, p, q, tail = tiny(Path(folder))
        ordered = a[p][:, q]
        ref = ordered[2:, 2:] - ordered[2:, :2] @ np.linalg.solve(
            ordered[:2, :2], ordered[:2, 2:]
        )
        x = np.eye(5)
        assert_allclose(step.exact(x), ref, atol=1e-13)
        assert_allclose(step.actual(x), tail, atol=1e-13)
        parts = step.components(x)
        self.assertTrue(all(np.any(v) for v in parts.values()))
        assert_allclose(sum(parts.values()), tail - ref, atol=1e-13)
        press = Pressure(csr_matrix(a), 5, step)
        direct, computed = press.compare(np.eye(2))
        assert_allclose(direct, -a[5:, :5] @ np.linalg.solve(a[:5, :5], a[:5, 5:]))
        ordered = tail[np.argsort(p[2:])][:, np.argsort(q[2:])]
        assert_allclose(
            computed,
            ordered[3:, 3:]
            - ordered[3:, :3] @ np.linalg.solve(ordered[:3, :3], ordered[:3, 3:]),
        )

    def test_abort(self):
        with self.assertRaises(ValueError):
            check_columns(np.array([[1e-6, 0]]), np.array([[1.0, 1e9]]), "bad column")


if __name__ == "__main__":
    unittest.main()
