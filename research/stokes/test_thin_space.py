# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Local energy, graph and residual projection checks. No HIF runs."""

import unittest

import numpy as np
from assemble import mesh, moments, operators
from scipy import sparse
from thin_space import algebraic_edges, capture, components, geometry_edges


class TestThinSpace(unittest.TestCase):
    def test_leading_form(self):
        # Positive orientation a,c,b. Subtract two aspect ratios to cancel
        # the mixed derivative, and eliminate the transverse term.
        I = np.eye(6)
        a, _c, b, ac, bc, ab = I
        D = np.stack([ab - a, b - ab, bc - ac])
        H = D.T @ np.array([[3, -1, 0], [-1, 3, 0], [0, 0, 8]]) @ D / 6
        for t in [-2, 0, 1]:
            matrices = []
            for d in (1, 10, 100):
                points = np.array([[0, 0], [d, d * t], [0, 1]])
                matrices.append(moments(points, 1, np.array([[0, 1, 2]]))[2][0])
            # K(d) = d L + C + R/d.
            K1, K10, K100 = matrices
            np.testing.assert_allclose((10 * K100 - 11 * K10 + K1) / 891, (1 + t * t) * H, atol=1e-12)
            u = ac + bc
            self.assertAlmostEqual(u @ K100 @ u, 8 / 300, places=11)

    def test_edges(self):
        n = 12
        for d in (1000, 10000):
            source = mesh(n, d)
            _, _, nodes, _, cells, fixed = source
            active = np.flatnonzero(~fixed)
            K = operators(n, d, source)[5][active][:, active]
            geom = geometry_edges(cells, nodes, 1 / n, d)
            shuffle = np.random.default_rng(184).permutation(len(active))
            M = K[shuffle][:, shuffle]
            alg = algebraic_edges(M)[0]
            mapped = np.sort(active[shuffle[alg]], axis=1)
            np.testing.assert_array_equal(mapped[np.lexsort(mapped.T[::-1])], geom)
            Z, counts = components(alg, len(active))
            self.assertEqual(sorted(counts.tolist()), [2] * 16 + [9] * 10)
            np.testing.assert_allclose((Z.T @ Z).toarray(), np.eye(26), atol=1e-14)

    def test_projection(self):
        rng = np.random.default_rng(184)
        A = rng.normal(size=(9, 9))
        Z = rng.normal(size=(9, 3))
        X = rng.normal(size=(9, 2))
        X /= np.linalg.norm(X, axis=0)
        Y = A @ Z
        oracle = Y @ np.linalg.lstsq(Y, X, rcond=None)[0]
        observed = capture(sparse.csr_matrix(A), sparse.csr_matrix(Z), X)
        np.testing.assert_allclose(observed["fraction"], np.linalg.norm(oracle, axis=0), rtol=1e-12)
        Z[:, 1] = Z[:, 0]
        with self.assertRaises(ValueError):
            capture(sparse.csr_matrix(A), sparse.csr_matrix(Z), X)


if __name__ == "__main__":
    unittest.main()
