# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Select disjoint exchanges from the first preprocessing snapshot only."""

import sys
import time
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stokes"))
from assemble import mesh


def require(ok, message):
    if not ok:
        raise ValueError(message)


def equal(a, b):
    np.testing.assert_array_equal(a, b)


def digest(ids):
    return sha256(np.asarray([len(ids), *ids], dtype="<u8").tobytes()).hexdigest()


def original(case):
    return csr_matrix(
        tuple(
            np.fromfile(case / name, dtype)
            for name, dtype in [
                ("val.f64", "<f8"),
                ("col.i32", "<i4"),
                ("ptr.i64", "<i8"),
            ]
        )
    )


def geometry(case, n, d):
    """Cross-check cell-to-DOF and DOF-to-cell gathers on the integer grid."""
    xy, scale, *_ = mesh(n, d)
    with np.load(case / "map.npz") as table:
        nodes, edges, cells, fixed, ids, pin = (
            table[k] for k in ("nodes", "edges", "cells", "fixed", "ids", "pin")
        )
    nv, nt = len(xy), len(nodes)
    equal(nodes[:nv], xy / scale)
    corners = cells[:, :3]
    pairs = np.sort(np.stack((corners, np.roll(corners, -1, axis=1)), axis=-1), axis=-1)
    equal(np.unique(pairs.reshape(-1, 2), axis=0), edges)
    require((cells[:, 3:] >= nv).all(), "non-edge")
    equal(edges[cells[:, 3:] - nv], pairs)
    equal(nodes[nv:], nodes[edges].mean(axis=1))
    equal(fixed, np.any((nodes == 0) | (nodes == 1), axis=1))
    if pin == -1:
        active = ~fixed[:nv]
        fields = np.full(nv, 5)
        support = corners
    else:
        require(0 <= pin < nv, "pin")
        active = np.r_[~fixed, ~fixed, np.arange(nv) != pin]
        fields = np.repeat(np.arange(5), [nv, nt - nv, nv, nt - nv, nv])
        support = np.c_[cells, cells + nt, corners + 2 * nt]
    equal(ids[~active], -1)
    equal(ids[active], np.arange(active.sum()))
    equal(fields[active], np.fromfile(case / "field.u8", "u1"))

    faces = []
    incident = [[] for _ in nodes]
    direct = [Fraction(0)] * int(active.sum())
    for j, (i0, i1, i2) in enumerate(corners):
        (x, y), (u, v) = ((xy[i] - xy[i0]).tolist() for i in (i1, i2))
        det = x * v - y * u
        require(det > 0, "orientation")
        score = Fraction(
            x * x + y * y + u * u + v * v + (x - u) ** 2 + (y - v) ** 2, 4 * det
        )
        faces.append(score)
        for node in cells[j]:
            incident[node].append(j)
        for idx in ids[support[j]]:
            if idx >= 0:
                direct[idx] = max(direct[idx], score)
    gathered = [max(faces[j] for j in star) for star in incident]
    dense = gathered[:nv] if pin == -1 else gathered * 2 + gathered[:nv]
    require([dense[i] for i in np.flatnonzero(active)] == direct, "support mismatch")
    return direct


def scaled(a, p, q, s, t):
    """Gather after scaling with the same multiplication order as the kernel."""
    c = a.copy()
    c.data *= np.repeat(s, np.diff(c.indptr))
    c.data *= t[c.indices]
    require(np.isfinite(c.data).all(), "scaled coefficient")
    c = c[p][:, q]
    c.sort_indices()
    return c


def coupling(c):
    diag = abs(c.diagonal())
    a = abs(c)
    a.setdiag(0)
    a.sort_indices()

    def sums(x):
        # Sequential accumulation in increasing inner index, including suffix.
        x.sort_indices()
        return np.array(
            [np.add.accumulate(x.data[i:j])[-1] for i, j in zip(x.indptr, x.indptr[1:])]
        )

    with np.errstate(over="raise", invalid="raise"):
        product = sums(a) * sums(a.tocsc())
        return np.divide(product, diag, out=np.full(len(diag), np.inf), where=diag != 0)


def choose(m, arm, score=None):
    h, k = m // 2, m // 64
    require(4 <= arm <= 9 and k > 0, "arm or empty dose")
    seed = 24611 + (arm - 6 if 6 <= arm <= 8 else 0)
    blind = np.random.default_rng(seed).permutation(h).tolist()
    stats = {}
    if score is not None:

        def difference(i):
            x, y = score[i], score[i + h]
            return 0 if x == y else x - y

        delta = [difference(i) for i in range(h)]
        blind.sort(key=delta.__getitem__, reverse=True)
        cutoff = delta[blind[k - 1]]
        stats = {
            "positive": sum(int(x > 0) for x in delta),
            "zero": delta.count(0),
            "negative": sum(int(x < 0) for x in delta),
            "ties": delta.count(cutoff),
            "cutoff": str(cutoff),
        }
    return sorted(blind[:k]), stats


def plans(case, n, d, pre, m, out, arms=range(4, 10)):
    p, q = (np.fromfile(pre / ("a1" + axis), "<i4") for axis in "pq")
    s, t = (np.fromfile(pre / ("a1" + axis), "<f8") for axis in "st")
    header = f"{len(p)} {m}\n" + "".join(f"{r} {c}\n" for r, c in zip(p, q))
    results = {}
    for arm in arms:
        start = time.process_time()
        score = None
        if arm == 4:
            a = abs(original(case))
            score = np.maximum(
                a.max(axis=1).toarray().ravel()[p], a.max(axis=0).toarray().ravel()[q]
            )
        elif arm == 5:
            score = coupling(scaled(original(case), p, q, s, t))
        elif arm == 9:
            value = geometry(case, n, d)
            score = [max(value[r], value[c]) for r, c in zip(p, q)]
        selected, stats = choose(m, arm, score)
        (out / f"plan{arm}").write_text(header + " ".join(map(str, selected)) + "\n")
        stats.update(
            selected=selected, hash=digest(selected), cpu=time.process_time() - start
        )
        results[arm] = stats
    return results
