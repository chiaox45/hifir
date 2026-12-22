# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Direct restricted pressure actions. No modification to a HIF solve."""

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import coo_matrix, csgraph, diags
from scipy.sparse.linalg import splu

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, "research/stokes")
import assemble

base = Path("phase-v")


def geom(n, d):
    ops = assemble.operators(n, d)
    _nodes, _edges, cells, fixed, area, K, B, M, _ = ops
    A, b, field, ids, _ = assemble.system(ops, "smooth", pin=None)
    p = base / f"{n}-{d}-smooth"
    for name, a, dtype in [
        ("ptr.i64", A.indptr, "<i8"),
        ("col.i32", A.indices, "<i4"),
        ("val.f64", A.data, "<f8"),
        ("rhs.f64", b, "<f8"),
        ("field.u8", field, "u1"),
    ]:
        assert a.astype(dtype).tobytes() == (p / name).read_bytes(), name
    free = np.flatnonzero(~fixed)
    m = len(free)
    K = K[free][:, free]
    assert (K != A[:m, :m]).nnz == 0 and (K != A[m : 2 * m, m : 2 * m]).nnz == 0
    B = A[2 * m :, : 2 * m]
    dm = M.diagonal()
    jac = B.multiply(B) @ (1 / np.tile(K.diagonal(), 2)) / dm
    return K, B, dm, jac, cells, ids, area


def groups(n, d, cells, ids, area):
    grid, _scale, *_ = assemble.mesh(n, d)
    tri = grid[cells[:, :3]]
    lengths = ((tri - np.roll(tri, -1, axis=1)) ** 2).sum(axis=2)
    thin = np.flatnonzero(lengths.min(axis=1) == n * n)
    assert np.array_equal(
        thin, np.flatnonzero(np.isclose(area, 1 / (2 * n * n * d), rtol=1e-10, atol=0))
    )
    k = lengths[thin].argmin(axis=1)
    c = cells[thin]
    rr = np.arange(len(c))
    e = c[rr, 3 + k]
    # Leading kernel equates the three short-edge values, and separately the two other midpoints.
    left = ids[np.r_[c[rr, k], e, c[rr, 3 + (k + 1) % 3]]]
    right = ids[np.r_[e, c[rr, (k + 1) % 3], c[rr, 3 + (k + 2) % 3]]]
    assert min(left.min(), right.min()) >= 0
    g = coo_matrix((np.ones(len(left)), (left, right)), shape=((2 * n - 1) ** 2,) * 2)
    _, labels = csgraph.connected_components(g, directed=False)
    size = np.bincount(labels)
    pairs = np.array([np.flatnonzero(labels == j) for j in np.flatnonzero(size == 2)])
    assert len(pairs) == 4 * n // 3 and (size == 2 * n // 3 + 1).sum() == 2 * n // 3 + 2
    return pairs, labels


def approx(F, K, pairs):
    diag = K.diagonal()
    scaled = F.multiply(1 / np.tile(diag, 2)).tocsr()
    point = (scaled @ F.T).toarray()
    pair = point.copy()
    x, y = pairs.T
    for offset in (0, len(diag)):
        x0, y0 = x + offset, y + offset
        cross = np.asarray(K[x, y]).ravel()
        det = diag[x] * diag[y] - cross**2
        assert det.min() > 0
        X, Y = F[:, x0].toarray(), F[:, y0].toarray()
        pair += (X * (diag[y] / det - 1 / diag[x]) - Y * (cross / det)) @ X.T + (
            Y * (diag[x] / det - 1 / diag[y]) - X * (cross / det)
        ) @ Y.T
    return point, pair


def exact(K, B, dm, q):
    m = len(K.indptr) - 1
    LU = splu(K.tocsc(), permc_spec="COLAMD")
    F = (diags(1 / np.sqrt(dm[q])) @ B[q]).tocsr()
    h = np.zeros((len(q), len(q)))
    errors = []
    for offset in (0, m):
        Z = F[:, offset : offset + m]
        for j in range(0, len(q), 12):
            rhs = Z[j : j + 12].T.toarray(order="F")
            sol = LU.solve(rhs)
            residual = rhs - K @ sol
            sol += LU.solve(residual)
            errors.extend(
                norm(rhs - K @ sol, axis=0) / np.maximum(norm(rhs, axis=0), 1e-300)
            )
            h[:, j : j + 12] += Z @ sol
    assert max(errors) < 1e-7 and norm(h - h.T) / norm(h) < 1e-8
    return F, h, np.array(errors)


def stats(H, Z, per):
    D = Z - H
    out = {
        "diag_median": np.median(abs(D.diagonal() / H.diagonal())),
        "fro": norm(D) / norm(H),
    }
    for sign, label in [(1, "same"), (-1, "alternating")]:
        z = np.tile(sign ** np.arange(per), 4)
        out[label] = [z @ Z @ z / (z @ H @ z), norm(D @ z) / norm(H @ z)]
        j = np.arange(len(H) - 1)
        j = j[(j + 1) % per != 0]
        out[label + "_neighbors"] = np.median(
            norm(D[:, j] + sign * D[:, j + 1], axis=0)
            / norm(H[:, j] + sign * H[:, j + 1], axis=0)
        )
    return out


def evaluate(n):
    low = geom(n, 1000)
    high = geom(n, 10000)
    ratio = high[3] / low[3]
    q = np.flatnonzero(ratio < 0.90)
    per = n // 3 - 1
    want = np.array(
        [
            j * (n + 1) + i
            for i in (n // 6, n // 3, 2 * n // 3, 5 * n // 6)
            for j in range(
                (n // 6 if i < n // 2 else n // 2) + 1,
                (n // 2 if i < n // 2 else 5 * n // 6),
            )
        ]
    )
    assert np.array_equal(np.sort(want), q)
    print(
        n,
        "Q",
        len(q),
        hashlib.sha256(q.astype("<i8").tobytes()).hexdigest(),
        flush=True,
    )
    q = want
    # One lattice column outside each strip. Same logical heights, no site selection by result.
    outside = q + np.repeat([-1, 1, -1, 1], per)
    assert not np.intersect1d(q, outside).size
    allq = np.r_[q, outside]
    saved = {"q": q, "outside": outside, "ratio": ratio}
    report = {}
    for d, (K, B, dm, jac, cells, ids, area) in [(1000, low), (10000, high)]:
        pairs, labels = groups(n, d, cells, ids, area)
        F, H, errs = exact(K, B, dm, allq)
        point, pair = approx(F[: len(q)], K, pairs)
        np.testing.assert_allclose(point.diagonal(), jac[q], rtol=1e-12)
        h = H[: len(q), : len(q)]
        report[d] = {
            "pairs": len(pairs),
            "chains": int((np.bincount(labels) > 2).sum()),
            "max_rel_res": max(errs),
            "sym": norm(H - H.T) / norm(H),
            "point": stats(h, point, per),
            "pair": stats(h, pair, per),
        }
        saved.update(
            {
                f"{s}{d}": x
                for s, x in {
                    "H": H,
                    "jac": jac,
                    "point": point,
                    "pair": pair,
                    "pairs": pairs,
                    "labels": labels,
                    "errors": errs,
                }.items()
            }
        )
        print(n, d, report[d], flush=True)
    direct = saved["H10000"].diagonal() / saved["H1000"].diagonal()
    for name, vec in [
        ("jac_Q", ratio[q]),
        ("direct_Q", direct[: len(q)]),
        ("direct_outside", direct[len(q) :]),
    ]:
        report[name] = [vec.min(), np.median(vec), vec.max(), int((vec < 0.90).sum())]
        print(name, report[name], flush=True)
    np.savez_compressed(f"geometry{n}.npz", **saved)
    Path(f"geometry{n}.json").write_text(json.dumps(report, indent=2, allow_nan=False))


for size in map(int, sys.argv[1:]):
    evaluate(size)
