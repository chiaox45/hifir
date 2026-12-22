# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Tiny analytical cases for the sparse transform and propagation signs."""

import numpy as np
from basis import c, canonical, rotate
from scipy.sparse import csr_matrix


def check():
    a = np.array(
        [
            [4.0, -2.0, 1.0, 0.0],
            [-2.0, 4.0, -1.0, 0.0],
            [1.0, -1.0, 0.0, 2.0],
            [0.0, 0.0, 2.0, 3.0],
        ]
    )
    p = np.array([[0, 1]])
    x = np.array([3.0, 1.0, 2.0, 4.0])
    np.testing.assert_array_equal(rotate(x, p), [4 * c, -2 * c, 2.0, 4.0])
    np.testing.assert_allclose(rotate(rotate(x, p), p, False), x, atol=1e-15)
    expected = np.array(
        [
            [2.0, 0.0, 0.0, 0.0],
            [0.0, 6.0, -2 * c, 0.0],
            [0.0, -2 * c, 0.0, 2.0],
            [0.0, 0.0, 2.0, 3.0],
        ]
    )
    r = canonical(csr_matrix(a), p)
    assert r.nnz == 7
    np.testing.assert_array_equal(r.toarray(), expected)
    # Retain an input difference even next to a large cancellation.
    a[1, 1] = np.nextafter(a[1, 1], np.inf)
    assert canonical(csr_matrix(a), p)[0, 1] == (a[1, 1] - 4.0) / 2
    xy = np.array([[0, 2], [1, 3]])
    b = np.kron(np.eye(2), a[:2, :2])
    np.testing.assert_array_equal(canonical(csr_matrix(b), xy).toarray(), b)
    # A mixed plane next to an untouched velocity may change the pattern.
    for planes in (p, xy):
        z = rotate(np.eye(4), planes, False)
        r = canonical(csr_matrix(a), planes)
        np.testing.assert_allclose(r.toarray(), z.T @ a @ z, atol=2e-15)
        assert r.has_canonical_format and not np.any(r.data == 0)


if __name__ == "__main__":
    check()
