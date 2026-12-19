# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Algebraic tests. No PDE solves."""

import unittest
from fractions import Fraction

import numpy as np
from choices import choose, coupling, equal, scaled
from scipy.sparse import csr_matrix
from verify import exchanged


class TestPlans(unittest.TestCase):
    def test_asymmetric_retry(self):
        n, m = 149, 129
        p = np.arange(n)[::-1]
        q = np.roll(np.arange(n), 7)
        swap = exchanged(n, m, [2, 63])
        for x in (p, q):
            equal(x[swap][m:], x[m:])
            equal(x[swap][swap], x)
            equal(x[swap][[2, 63]], x[[66, 127]])
            equal(x[swap][np.argsort(x[swap])], np.arange(n))
        with self.assertRaises(ValueError):
            exchanged(n, m, [3, 3])
        with self.assertRaises(ValueError):
            exchanged(n, m, [3, 64])

    def test_blind_tie_and_exact_delta(self):
        m = 128
        score = [Fraction(1)] * m
        equal(choose(m, 9, score)[0], choose(m, 6)[0])
        score[8] += Fraction(1, 10**22)
        score[11] += Fraction(1, 10**21)
        score[64] += 100
        equal(choose(m, 9, score)[0], [8, 11])

    def test_scaled_coupling(self):
        a = np.array([[0.0, -1.0, 2.0], [3.0, 0.0, 4.0], [2.0, 1.0, 0.0]])
        s, t = np.array([2.0, 4.0, 1.0]), np.array([1.0, 2.0, 4.0])
        p, q = np.array([1, 0, 2]), np.array([0, 1, 2])
        c = scaled(csr_matrix(a), p, q, s, t)
        expected = (s[:, None] * a * t)[p][:, q]
        equal(c.toarray(), expected)
        for i, x in enumerate(coupling(c)):
            cross = np.outer(np.delete(expected[:, i], i), np.delete(expected[i], i))
            self.assertEqual(
                x, np.abs(cross).sum() / abs(expected[i, i]) if i != 2 else np.inf
            )


if __name__ == "__main__":
    unittest.main()
