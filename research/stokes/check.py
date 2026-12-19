# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Contributor checks on the ungauged pair and lifted patch."""

import argparse
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la
from assemble import operators, system
from element import element_patch
from scipy.sparse.linalg import LinearOperator, eigsh, splu


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def stability(ops):
    """Move only the constant eigenvalue to 1. Never pin a pressure here."""
    _, _, _, fixed, _, K, B, M, _ = ops
    B = B[:, np.tile(~fixed, 2)]
    lu = splu(K[~fixed][:, ~fixed].tocsc())
    m = M @ np.ones(M.shape[0])
    volume = m.sum()
    halves = (B[:, : lu.shape[0]], B[:, lu.shape[0] :])

    def schur(p):
        return sum(C @ lu.solve(C.T @ p) for C in halves)

    S = LinearOperator(M.shape, matvec=lambda p: schur(p) + m * ((m @ p) / volume), dtype=float)
    rng = np.random.default_rng(101)
    vals, vecs = eigsh(
        S, M=M, k=3, which="SA", tol=1e-10, maxiter=300, ncv=24, v0=rng.normal(size=len(m))
    )
    defect = schur(vecs) - (M @ vecs) * vals
    dual = splu(M.tocsc()).solve(defect)
    errors = np.sqrt((defect * dual).sum(axis=0))
    mean = np.abs(m @ vecs) / np.sqrt(volume)
    require(errors.max() < 1e-7 and mean.max() < 1e-7, "unresolved Ritz modes")
    result = {
        "lambda_low": vals.tolist(),
        "dual_error": errors.tolist(),
        "constant_overlap": mean.tolist(),
    }
    if len(m) <= 169:
        # Independent restriction using an explicit M-mean-zero basis.
        Z = la.null_space(m[None, :])
        D = schur(np.eye(len(m)))
        all_vals = la.eigvalsh(D, M.toarray())
        restricted = la.eigvalsh(Z.T @ D @ Z, Z.T @ (M @ Z))
        require(abs(all_vals[0]) < 1e-10 and all_vals[1] > 1e-10, "nullity")
        require(np.allclose(vals, restricted[:3], atol=1e-9, rtol=0), "restriction")
        result.update(lambda_zero=all_vals[0], beta_dense=np.sqrt(restricted[0]))
    return result


def check(ops):
    nodes, edges, cells, fixed, area, K, B, M, L = ops

    nv = M.shape[0]
    require(np.array_equal(nodes[nv:], nodes[edges].mean(axis=1)), "midpoints")
    require(
        np.array_equal(
            np.sort(np.stack((cells[:, :3], np.roll(cells[:, :3], -1, axis=1)), axis=2)),
            edges[cells[:, 3:] - nv],
        ),
        "local edges",
    )
    require((L - L.T).nnz == 0 and (K - K.T).nnz == 0, "stiffness symmetry")
    require(abs(M.sum() - area.sum()) < 1e-13, "mass")
    F = B[:, np.tile(~fixed, 2)]
    constant = np.max(np.abs(F.T @ np.ones(nv)))
    A, b, f, ids, exact = system(ops, "patch")
    require((A - A.T).nnz == 0 and A.has_canonical_format and np.all(A.data != 0), "CSR")
    require(np.array_equal(ids[ids >= 0], np.arange(len(b))), "IDs")
    require(A[f == 4][:, f == 4].nnz == 0 and (np.diff(A.indptr) > 0).all(), "blocks")
    x, y = nodes.T
    boundary = np.r_[fixed * x * x, fixed * (-2 * x * y)]
    compatibility = abs((B @ boundary).sum())
    div = B @ np.r_[x * x, -2 * x * y]
    r = b - A @ exact
    scale = abs(A) @ abs(exact) + abs(b)
    backward = np.max(np.abs(r) / np.maximum(scale, np.finfo(float).tiny))
    require(max(compatibility, constant, abs(div).max()) < 1e-12, "continuity")
    require(backward < 1e-12, "lifted patch backward error")
    return {
        "rows": len(b),
        "nnz": A.nnz,
        "min_area": area.min(),
        "max_area": area.max(),
        "constant": constant,
        "compatibility": compatibility,
        "momentum": abs(r[f < 4]).max(),
        "continuity": abs(r[f == 4]).max(),
        "full_divergence": abs(div).max(),
        "backward": backward,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("d", nargs="+", type=int)
    parser.add_argument("--element", action="store_true")
    parser.add_argument("--spectrum", action="store_true")
    parser.add_argument("--su2", type=Path)
    args = parser.parse_args()
    for d in args.d:
        if args.su2:
            from airfoil import airfoil

            require(args.n in (0, 1), "refinement")
            source, tags = airfoil(args.su2, args.n, d)
            ops = operators(args.n, d, source)
        else:
            ops = operators(args.n, d)
        row = dict(n=args.n, denominator=d, **check(ops))
        if args.element:
            for dtype in (np.float64, np.longdouble):
                row[dtype.__name__] = element_patch(ops[0], ops[2], ops[3], dtype)
        if args.spectrum:
            row.update(stability(ops))
        print(json.dumps(row, allow_nan=False), flush=True)
        del ops
