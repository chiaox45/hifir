# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Symmetric small-grid algebraic oracle and residual-space tests."""

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh, splu


def smallest(A, k, pressure=None):
    """Lowest nonzero absolute eigenvalues for symmetric A with one known gauge.

    With unit constant pressure z, P = I - zz^T. Invert on the quotient via
    P R^T (R A R^T)^(-1) R P, where R removes one pressure. The extension
    solves the missing equation by compatibility, and P fixes Euclidean gauge.
    """
    n = A.shape[0]
    if (A != A.T).nnz or not 0 < k < n - 1:
        raise ValueError("symmetric operator and valid mode count required")
    keep = np.ones(n, bool)
    if pressure is not None:
        z = pressure.astype(float) / np.linalg.norm(pressure)
        if not np.isfinite(z).all() or np.linalg.norm(A @ z) > 1e-12:
            raise ValueError("invalid pressure gauge")
        keep[np.flatnonzero(pressure)[0]] = False
    lu = splu(A[keep][:, keep].tocsc())

    def project(v):
        return v if pressure is None else v - z * (z @ v)

    def inverse(v):
        x = np.zeros(n)
        x[keep] = lu.solve(project(v)[keep])
        return project(x)

    vals, V = eigsh(
        LinearOperator(A.shape, matvec=inverse, dtype=float),
        k=k,
        which="LM",
        tol=1e-13,
        v0=np.random.default_rng(184).normal(size=n),
    )
    order = np.argsort(-abs(vals))
    lam, V = 1 / vals[order], V[:, order]
    errors = np.linalg.norm(A @ V - V * lam, axis=0) / abs(lam)
    return lam, V, errors


def images(A, V, rtol):
    """Require independent fields and images. No zero-mode normalization."""
    if not 0 < rtol < 1:
        raise ValueError("invalid tolerance")
    if V.ndim != 2 or not V.shape[1]:
        raise ValueError("empty space")
    AV = A @ V
    # Reject even a one-column gauge containing only assembly roundoff.
    floor = 16 * np.finfo(float).eps * np.linalg.norm(abs(A) @ abs(V), axis=0)
    if np.any(np.linalg.norm(AV, axis=0) <= floor):
        raise ValueError("unresolved image")
    U, s, _ = np.linalg.svd(AV, full_matrices=False)
    f = np.linalg.svd(V, compute_uv=False)
    if len(s) != V.shape[1] or s[-1] <= s[0] * rtol or f[-1] <= f[0] * rtol:
        raise ValueError("deficient field or image block")
    return U, s


def angles(Q, W):
    """Principal angles in degrees for two Euclidean orthonormal image bases."""
    if Q.shape != W.shape:
        raise ValueError("unmatched ranks")
    from scipy.linalg import subspace_angles

    return np.degrees(subspace_angles(Q, W))
