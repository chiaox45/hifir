# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Frozen transformations, input controls and normalized physical actions."""

import hashlib
import json
import math
import sys
from pathlib import Path
from time import perf_counter as clock

import numpy as np
from numpy.linalg import norm
from scipy import sparse as sp
from scipy.sparse.linalg import splu

sys.path.insert(0, "research/order")
from choices import original
from thin_space import algebraic_edges, components, geometry_edges

if not __debug__:
    raise RuntimeError("Python assertions required")
base = Path("phase-v")
fixed = Path("fixed")
loads = ["smooth", "14601", "14602"]
c = float.fromhex("0x1.6a09e667f3bcdp-1")


def sha(f):
    with f.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def read(f, t="<f8"):
    return np.fromfile(f, t)


def dump(p, A):
    p.mkdir()
    A.indptr.astype("<i8").tofile(p / "ptr.i64")
    A.indices.astype("<i4").tofile(p / "col.i32")
    A.data.tofile(p / "val.f64")


def rotate(x, planes, tr=True, absolute=False):
    i, j = planes.T
    y = x.copy()
    y[i] = (x[i] + (1 if absolute or tr else -1) * x[j]) * c
    y[j] = (x[j] + (1 if absolute or not tr else -1) * x[i]) * c
    return y


def canonical(A, planes):
    if not len(planes):
        return A
    lookup = {}
    for i, j in planes:
        lookup[i] = [(i, 1), (j, -1)]
        lookup[j] = [(i, 1), (j, 1)]
    mask = np.zeros(A.shape[0], bool)
    mask[planes.ravel()] = True
    a = A.tocoo()
    sel = mask[a.row] | mask[a.col]
    groups = {}
    for i, j, x in zip(a.row[sel], a.col[sel], a.data[sel]):
        for u, s in lookup.get(i, [(i, 1)]):
            for v, t in lookup.get(j, [(j, 1)]):
                if u <= v:
                    groups.setdefault((u, v), []).append(s * t * x)
    rows = []
    cols = []
    values = []
    for (i, j), xs in groups.items():
        z = math.fsum(xs) * (0.5 if mask[i] and mask[j] else c)
        if z != 0:
            rows.append(i)
            cols.append(j)
            values.append(z)
            if i != j:
                rows.append(j)
                cols.append(i)
                values.append(z)
    T = sp.csr_matrix(
        (
            np.r_[a.data[~sel], values],
            (np.r_[a.row[~sel], rows], np.r_[a.col[~sel], cols]),
        ),
        shape=A.shape,
    )
    assert (
        T.nnz == len(values) + sum(~sel) and (T != T.T).nnz == 0 and np.all(T.data != 0)
    )
    return T


def members(n, scalar):
    R = read(fixed / f"{n}-R.i32", "<i4").reshape(-1, 2)
    C = read(fixed / f"{n}-chains.i32", "<i4").reshape(-1, 2 * n // 3 + 1)
    return (R[: len(R) // 2], C[: len(C) // 2]) if scalar else (R, C)


def vectors(n, scalar, N):
    R, C = members(n, scalar)
    v = np.zeros((N, 12))
    for k, (g, key) in enumerate([(R, "pair"), (R, "pair"), (C, "chain")]):
        signs = read(fixed / f"{n}-{key}.i8", "i1").reshape(4, -1)[:, : len(g)]
        v[g, 4 * k : 4 * k + 4] = signs.T[:, None, :] * (
            c if k < 2 else 1 / math.sqrt(g.shape[1])
        )
    v[R[:, 0], 4:8] *= -1
    return v


def make(n, d, scalar):
    tag = f"{n}-{d}"
    root = Path(tag + ("-K" if scalar else "-A"))
    f = base / (tag + "-smooth")
    m = (2 * n - 1) ** 2
    A = original(f)
    vel = 2 * m
    if scalar:
        A = A[:m, :m]
        vel = m
    N = A.shape[0]
    dump(root, A)
    R, _C = members(n, scalar)
    stats = {}
    with np.load(f / "map.npz") as z:
        ids, nodes, cells = (z[k] for k in ["ids", "nodes", "cells"])

    def pairs(edges):
        Z, size = components(edges, N)
        return Z[:, size == 2].tocsc().indices.reshape(-1, 2)

    start = clock()
    alg = algebraic_edges(A)[0]
    P = pairs(alg)
    stats["matrix"] = clock() - start
    if d > 1:
        start = clock()
        e = geometry_edges(cells, nodes, 1 / n, d)
        geom = ids[e] if scalar else np.vstack((ids[e], ids[e + len(nodes)]))
        Q = pairs(geom)
        stats["geometry"] = clock() - start
        assert np.array_equal(Q, R) and np.array_equal(P, R)
    else:
        assert not len(alg)
    v = vectors(n, scalar, N)
    q = A @ v
    mag = norm(q, axis=0)
    mag.tofile(root / "magnitudes")
    q /= mag
    q.T.tofile(root / "probes")
    bs = []
    xs = []
    for k, l in enumerate(loads):
        g = base / (tag + "-" + l)
        assert all(
            sha(f / h) == sha(g / h)
            for h in ["val.f64", "ptr.i64", "col.i32", "field.u8"]
        )
        b = read(g / "rhs.f64")
        if scalar:
            if k:
                x = read(g / "exact.f64")[:m]
                b = A @ x
            else:
                b = b[:m]
                lu = splu(A.tocsc())
                x = lu.solve(b)
                x += lu.solve(b - A @ x)
                assert norm(b - A @ x) < 1e-6 * norm(b)
        else:
            x = np.load(base / "analysis/final" / (g.name + ".first.npy")).astype(float)
        b.tofile(root / f"b{k}")
        x.tofile(root / f"x{k}")
        bs.append(b)
        xs.append(x)
    refs = np.column_stack(xs)
    X = np.column_stack([v, q, refs, *bs])
    null = np.r_[np.zeros(vel), np.ones(N - vel)]
    for arm in "BR" if scalar else "BRS":
        planes = {
            "B": np.empty((0, 2), np.int32),
            "R": R,
            "S": read(fixed / f"{n}-S.i32", "<i4").reshape(-1, 2),
        }[arm]
        start = clock()
        T = canonical(A, planes)
        tm = clock() - start
        path = root / arm
        dump(path, T)
        planes.tofile(path / "planes")
        read(f / "field.u8", "u1")[:N].tofile(path / "field.u8")
        for j, b in enumerate(bs):
            y = rotate(b, planes)
            y.tofile(path / ("rhs.f64" if not j else f"rhs{j}"))
            if not scalar:
                assert abs(null @ y) <= 1e-12 * norm(null) * norm(y)
        z = rotate(X, planes)
        xx = rotate(z, planes, False)
        diff = T @ z - rotate(A @ xx, planes)
        bound = abs(T) @ abs(z) + rotate(abs(A) @ abs(xx), planes, absolute=True)

        def rel(y, w):
            assert np.all(y <= 1e-12 * w)
            return float(np.max(y / np.maximum(w, 1e-300)))

        checks = [
            rel(norm(xx - X, axis=0), norm(X, axis=0)),
            rel(norm(diff, axis=0), norm(bound, axis=0)),
        ]
        if not scalar:
            checks.append(rel(norm(diff[vel:], axis=0), norm(bound[vel:], axis=0)))
            for U in (T, T.T):
                checks.append(rel(norm(U @ null), norm(U.data) * norm(null)))

        def quadratic(M, y):
            return (y * (M @ y)).sum(axis=0)

        K = A[:vel, :vel]
        L = T[:vel, :vel]
        u, w = xx[:vel], z[:vel]
        checks.append(
            rel(
                abs(quadratic(K, u) - quadratic(L, w)),
                quadratic(abs(K), abs(u)) + quadratic(abs(L), abs(w)),
            )
        )
        err = xx[:, 24:27] - refs
        assert not np.any(err[vel:])
        drift = np.sqrt(abs(quadratic(K, err[:vel]) / quadratic(K, refs[:vel])))
        assert max(drift) <= 1e-6
        stats[arm] = {
            "transform": tm,
            "nnz": T.nnz,
            "checks": checks,
            "field": float(max(drift)),
        }
        print(root, arm, stats[arm], flush=True)
    (root / "input.json").write_text(json.dumps(stats))


if __name__ == "__main__":
    for case in sys.argv[1:]:
        n, d, t = case.split("-")
        make(int(n), int(d), t == "K")
