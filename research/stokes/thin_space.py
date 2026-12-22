# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Compare two graphs on archived unpinned Phase V squares, without running HIF."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components


def geometry_edges(cells, nodes, h, d):
    """Use vertical edges of length h/d."""
    if d == 1:
        raise ValueError("use a distorted geometry to define the sites")
    delta = nodes[cells[:, [1, 2, 0]]] - nodes[cells[:, :3]]
    thin = (delta[..., 0] == 0) & np.isclose(abs(delta[..., 1]), h / d, rtol=1e-8, atol=0)
    row, k = np.nonzero(thin)
    a, b = cells[row, k], cells[row, (k + 1) % 3]
    mid = cells[row, 3 + k]
    left, right = cells[row, 3 + (k + 1) % 3], cells[row, 3 + (k + 2) % 3]
    return np.unique(np.sort(np.column_stack((np.r_[a, mid, left], np.r_[mid, b, right])), axis=1), axis=0)


def algebraic_edges(A):
    """Use only unscaled matrix entries. Skip rows with zero or negative diagonal."""
    diag = A.diagonal()
    upper = sparse.triu(A, k=1, format="coo")
    i, j = upper.row, upper.col
    mask = (diag[i] > 0) & (diag[j] > 0) & (upper.data < 0)
    weights = -upper.data[mask]
    scale = np.median(diag[diag > 0])
    threshold = max(10 * scale, 0.1 * weights.max(initial=0.0))
    keep = weights > threshold
    edges = np.column_stack((i[mask][keep], j[mask][keep]))
    return edges, threshold, weights[~keep].max(initial=0.0), weights[keep].min() if keep.any() else None


def components(edges, n):
    """Return column-normalized indicators of all nonsingleton components."""
    graph = sparse.coo_matrix((np.ones(len(edges)), edges.T), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    sizes = np.bincount(labels)
    rows = np.flatnonzero(sizes[labels] > 1)
    _, cols, counts = np.unique(labels[rows], return_inverse=True, return_counts=True)
    Z = sparse.csr_matrix((counts[cols] ** -0.5, (rows, cols)), shape=(n, len(counts)))
    return Z, counts


def capture(A, Z, X):
    """Norm of projection of each unit input onto range(AZ). Only the small Gram is dense."""
    Y = A @ Z
    gram = (Y.T @ Y).toarray()
    eigs = np.linalg.eigvalsh(gram)
    if eigs[0] <= 1e-8 * eigs[-1]:
        raise ValueError("image rank or conditioning requires a different projection")
    proj = Y @ np.linalg.solve(gram, Y.T @ X)
    normal = np.linalg.norm(Y.T @ (X - proj), axis=0) / np.sqrt(eigs[0])
    return {
        "fraction": np.linalg.norm(proj, axis=0).tolist(),
        "condition": float(np.sqrt(eigs[-1] / eigs[0])),
        "normal_residual_over_sigma_min": float(max(normal)),
    }


def audit(root, n, d):
    """Check the exact edge set in both velocity components against the Phase V map."""
    label = f"{n}-{d}-smooth"
    path = root / label
    with np.load(path / "map.npz") as data:
        ids, nodes, cells = (data[k] for k in ("ids", "nodes", "cells"))
    nt = len(nodes)
    size = 2 * (2 * n - 1) ** 2 + (n + 1) ** 2
    if len(ids) != 2 * nt + (n + 1) ** 2 or not np.array_equal(np.sort(ids[ids >= 0]), np.arange(size)):
        raise ValueError("expected the unpinned active map")
    raw = [np.fromfile(path / f, t) for f, t in (("val.f64", "<f8"), ("col.i32", "<i4"), ("ptr.i64", "<i8"))]
    A = sparse.csr_matrix(tuple(raw), shape=(size, size))
    if (A != A.T).nnz or not np.isfinite(A.data).all():
        raise ValueError("invalid symmetric system")
    alg, threshold, below, above = algebraic_edges(A)
    result = {
        "N": n,
        "d": d,
        "selected": len(alg),
        "cutoff": float(threshold),
        "outside_max": float(below),
        "inside_min": None if above is None else float(above),
    }
    if d == 1:
        if len(alg):
            raise ValueError("unexpected strong edges on regular grid")
        return result
    geom = geometry_edges(cells, nodes, 1 / n, d)
    full = np.sort(np.vstack([ids[geom], ids[geom + nt]]), axis=1)
    if full.min() < 0 or not np.array_equal(full[np.lexsort(full.T[::-1])], alg[np.lexsort(alg.T[::-1])]):
        raise ValueError("algebraic edges differ from geometric edges")
    Z, counts = components(full, size)
    r = n // 6
    if Counter(counts) != {2: 16 * r, 4 * r + 1: 8 * r + 4}:
        raise ValueError("unexpected connected components")
    b = np.fromfile(path / "rhs.f64", "<f8")
    X = np.column_stack(
        [b]
        + [b - A @ np.fromfile(root / f"{label}.{order}.BC/base30.f64", "<f8") for order in ("stock", "auto")]
    )
    norms = np.linalg.norm(X, axis=0)
    result.update(
        relative_norm=(norms / norms[0]).tolist(),
        scalar_pairs=int(sum(counts == 2) // 2),
        scalar_chains=int(sum(counts > 2) // 2),
        chain_size=int(max(counts)),
    )
    X /= norms
    result["pairs"] = capture(A, Z[:, counts == 2], X)
    result["all_components"] = capture(A, Z, X)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "phase5", type=Path, help="directory containing smooth exports and BC checkpoint vectors"
    )
    args = parser.parse_args()
    for N in (72, 150):
        for distortion in (1, 1000, 10000):
            print(json.dumps(audit(args.phase5, N, distortion), allow_nan=False))
