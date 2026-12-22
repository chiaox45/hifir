# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Affine triangular Taylor-Hood and P1 fixtures on the unit square."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse


def mesh(n, d):
    """Interior tent warp, epsilon=1/d. Construct edge nodes after warping."""
    if n % 6 or not 6 <= n <= 150 or d not in (1, 10, 100, 1000, 10000):
        raise ValueError("use a multiple of six in [6,150] and a ladder denominator")
    j, i = np.indices((n + 1, n + 1), dtype=np.int64).reshape(2, -1)
    a = np.interp(i, np.arange(7) * (n // 6), [0, -n, -n, 0, n, n, 0])
    tent = np.maximum(0, n // 3 - abs(j - n // 2))
    scale = n * n * d
    grid = np.column_stack((i * n * d, j * n * d + (d - 1) * a.round().astype(int) * tent))
    sw = np.arange(i.size).reshape(n + 1, n + 1)[:-1, :-1].ravel()
    tri = sw[:, None, None] + np.array([[0, 1, n + 2], [0, n + 2, n + 1]])
    tri = tri.reshape(-1, 3)
    pairs = np.stack((tri, np.roll(tri, -1, axis=1)), axis=2).reshape(-1, 2)
    edges, ids, counts = np.unique(np.sort(pairs), axis=0, return_inverse=True, return_counts=True)
    cells = np.column_stack((tri, len(i) + ids.reshape(-1, 3)))
    xy = grid / scale
    nodes = np.vstack((xy, xy[edges].mean(axis=1)))
    fixed = np.any((nodes == 0) | (nodes == 1), axis=1)
    if (
        len(edges) != 3 * n * n + 2 * n
        or np.any(counts > 2)
        or not np.array_equal(counts == 1, fixed[len(i) :])
        or (~fixed).sum() != (2 * n - 1) ** 2
    ):
        raise ValueError("invalid boundary or topology")
    return grid, scale, nodes, edges, cells, fixed


def moments(grid, scale, tri):
    """Return element area, P1/P2 stiffness, negative divergence and P1 mass."""
    # Rotated opposite edges are twice-area times barycentric gradients.
    diff = grid[:, ::-1][tri[:, [1, 2, 0]]] - grid[:, ::-1][tri[:, [2, 0, 1]]]
    g = diff * [1, -1]
    det = g[:, 0, 0] * g[:, 1, 1] - g[:, 1, 0] * g[:, 0, 1]
    if det.min() <= 0:
        raise ValueError("nonpositive Jacobian")
    area = det.astype(float) / (2 * scale**2)
    if scale != 1 and abs(area.sum() - 1) > 1e-13:
        raise ValueError("area")
    mass12 = np.eye(3, dtype=int) + 1
    # D[t,i,j,:] is the scaled gradient of P2 shape i at vertex j.
    D = np.zeros((len(tri), 6, 3, 2), dtype=grid.dtype)
    D[:, :3] = (4 * np.eye(3, dtype=int) - 1)[None, :, :, None] * g[:, :, None, :]
    for k in range(3):
        m = (k + 1) % 3
        D[:, 3 + k, k] = 4 * g[:, m]
        D[:, 3 + k, m] = 4 * g[:, k]
    integrated = np.einsum("ij,tkjd->tikd", mass12, D)
    # For i != j, integral lambda_i (4 lambda_j - 1) vanishes.
    integrated[:, :, :3] = 4 * np.eye(3, dtype=int)[None, :, :, None] * g[:, :, None, :]
    stiff = np.einsum("tjid,tikd->tjk", D, integrated)
    # Enforce the same analytic zeros on vertex/opposite-edge products.
    stiff[:, [0, 1, 2], [4, 5, 3]] = 0
    i, j = np.triu_indices(6, 1)
    stiff[:, j, i] = stiff[:, i, j]
    return (
        area,
        (g @ g.transpose(0, 2, 1)) / (2 * det[:, None, None]),
        stiff / (24 * det[:, None, None]),
        -integrated,
        area[:, None, None] * mass12 / 12,
    )


def scatter(rows, cols, values, shape):
    """Accumulate before eliminating exact zeros. No numerical drop tolerance."""
    rr = np.broadcast_to(rows[:, :, None], values.shape)
    cc = np.broadcast_to(cols[:, None, :], values.shape)
    mat = sparse.coo_matrix((values.ravel(), (rr.ravel(), cc.ravel())), shape=shape).tocsr()
    mat.eliminate_zeros()
    return mat


def operators(n, d, source=None):
    grid, scale, nodes, edges, cells, fixed = mesh(n, d) if source is None else source
    nv, nt = len(grid), len(nodes)
    tri = cells[:, :3]
    area, p1, p2, div, mass = moments(grid, scale, tri)
    K = scatter(cells, cells, p2, (nt, nt))
    B = sparse.hstack(
        [scatter(tri, cells, div[..., k], (nv, nt)) for k in range(2)], format="csr"
    ) / (24 * scale)
    M = scatter(tri, tri, mass, (nv, nv))
    L = scatter(tri, tri, p1, (nv, nv))
    return nodes, edges, cells, fixed, area, K, B, M, L


def profile(t):
    """t^2(1-t)^2 and its first three derivatives."""
    return (
        t**2 * (1 - t) ** 2,
        2 * t * (1 - t) * (1 - 2 * t),
        2 - 12 * t + 12 * t * t,
        24 * t - 12,
    )


def smooth(nodes, cells, area, poisson, swirl):
    """Integrate the smooth body force by a 5x5 Duffy product rule."""
    z, w = np.polynomial.legendre.leggauss(5)
    z = (z + 1) / 2
    rhs = np.zeros((len(cells), 1 if poisson else 2, 3 if poisson else 6))
    for u, wu in zip(z, w):
        for v, wv in zip(z, w):
            lam = np.array([(1 - u) * (1 - v), u, (1 - u) * v])
            x, y = (lam @ nodes[cells[:, :3]]).T
            X, Y = profile(x), profile(y)
            if poisson:
                force = -(X[2] * Y[0] + X[0] * Y[2])[:, None]
                shape = lam
            else:
                force = np.column_stack(
                    (1 - X[2] * Y[1] - X[0] * Y[3], 1 + X[3] * Y[0] + X[1] * Y[2])
                )
                shape = np.r_[lam * (2 * lam - 1), 4 * lam * np.roll(lam, -1)]
            if swirl:
                force = np.ones_like(force) if poisson else np.column_stack((-y, x))
            rhs += (wu * wv * (1 - u) / 2) * force[:, :, None] * shape
    ids = cells[:, : rhs.shape[-1]].ravel()
    return np.concatenate(
        [np.bincount(ids, (area[:, None] * r).ravel()) for r in rhs.transpose(1, 0, 2)]
    )


def system(ops, load, pin=0, poisson=False, seed=19):
    """Return system (pin=None retains all Stokes pressures), effective RHS, original field and maps, known vector."""
    nodes, _edges, cells, fixed, area, K, B, M, L = ops
    nv, nt = M.shape[0], len(nodes)
    if (pin is None and poisson) or (pin is not None and not 0 <= pin < nv) or (poisson and load == "patch"):
        raise ValueError("invalid pressure pin or patch")
    free = np.flatnonzero(~fixed)
    if poisson:
        keep = free[free < nv]
        full = L
        field = np.full(nv, 5)
    else:
        pressures = np.arange(nv)
        if pin is not None:
            pressures = np.delete(pressures, pin)
        keep = np.r_[free, nt + free, 2 * nt + pressures]
        full = sparse.bmat(
            [[K, None, B[:, :nt].T], [None, K, B[:, nt:].T], [B[:, :nt], B[:, nt:], None]],
            format="csr",
        )
        field = np.repeat(np.arange(5), [nv, nt - nv, nv, nt - nv, nv])
    ids = np.full(len(field), -1)
    ids[keep] = np.arange(len(keep))
    A = full[keep][:, keep]
    A.sort_indices()
    known = None
    if load == "patch":
        x, y = nodes.T
        p = x[:nv] + y[:nv] - 1
        exact = np.r_[x * x, -2 * x * y, p if pin is None else p - p[pin]]
        known = exact[keep]
        lift = exact.copy()
        lift[keep] = 0
        f = np.bincount(cells[:, 3:].ravel(), np.repeat(area / 3, 3), minlength=nt)
        b = (np.r_[-f, f, np.zeros(nv)] - full @ lift)[keep]
    elif load in ("smooth", "swirl"):
        f = smooth(nodes, cells, area, poisson, load == "swirl")
        b = (f if poisson else np.r_[f, np.zeros(nv)])[keep]
    elif load == "discrete":
        exact = np.random.default_rng(seed).choice([-1.0, 1.0], size=len(field))
        if not poisson and pin is not None:
            exact[2 * nt :] -= exact[2 * nt + pin]
        known = exact[keep]
        b = A @ known
    else:
        raise ValueError(load)
    return A, b, field[keep].astype(np.uint8), ids, known


def ordered(ops, args):
    A, b, field, ids, known = system(ops, args.load, args.pin, args.poisson, args.seed)
    if args.order is not None:
        perm = np.random.default_rng(args.order).permutation(len(b))
        A = A[perm][:, perm]
        A.sort_indices()
        b = b[perm]
        field = field[perm]
        ids[ids >= 0] = np.argsort(perm)
        if known is not None:
            known = known[perm]
    return A, b, field, ids, known


def export(args, ops, tags):
    A, b, field, ids, known = ordered(ops, args)
    out = args.out
    nodes, edges, cells, fixed = ops[:4]
    out.mkdir()
    for file, array, dtype in (
        ("ptr.i64", A.indptr, "<i8"),
        ("col.i32", A.indices, "<i4"),
        ("val.f64", A.data, "<f8"),
        ("rhs.f64", b, "<f8"),
        ("field.u8", field, "u1"),
    ):
        array.astype(dtype, copy=False).tofile(out / file)
    np.savez(
        out / "map.npz",
        nodes=nodes,
        edges=edges,
        cells=cells,
        fixed=fixed,
        ids=ids,
        pin=-1 if args.poisson or args.pin is None else args.pin,
        **tags,
    )
    if known is not None:
        known.astype("<f8").tofile(out / "exact.f64")
    print(
        json.dumps(
            {
                "rows": len(b),
                "nnz": A.nnz,
                "fields": np.bincount(field).tolist(),
                "min_area": ops[4].min(),
                "max_area": ops[4].max(),
            }
        )
    )


def arguments(parser):
    parser.add_argument("n", type=int, help="square subdivisions or SU2 refinement depth (0,1)")
    parser.add_argument("denominator", type=int, help="reciprocal compression parameter")
    parser.add_argument("load", choices=("smooth", "discrete", "patch", "swirl"))
    parser.add_argument("out", type=Path)
    gauge = parser.add_mutually_exclusive_group()
    gauge.add_argument("--pin", type=int, default=0)
    gauge.add_argument("--full-pressure", dest="pin", action="store_const", const=None,
                       help="keep every Stokes pressure and continuity row")
    parser.add_argument("--seed", type=int, default=19)
    parser.add_argument("--order", type=int, help="seed of a simultaneous row/column permutation")
    parser.add_argument("--poisson", action="store_true")
    parser.add_argument("--su2", type=Path)
    return parser.parse_args()


def inputs(args):
    if args.su2:
        from airfoil import airfoil

        if args.n not in (0, 1) or args.load == "smooth":
            raise ValueError("use depth 0 or 1, and swirl for the physical load")
        source, tags = airfoil(args.su2, args.n, args.denominator)
        return operators(args.n, args.denominator, source), tags
    return operators(args.n, args.denominator), {}


if __name__ == "__main__":
    args = arguments(argparse.ArgumentParser(description=__doc__))
    ops, tags = inputs(args)
    export(args, ops, tags)
