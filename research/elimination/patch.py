# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Diagnostic rank-k Woodbury correction from each partition's first Schur."""

import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import splu

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order"))
from choices import equal, original, require, scaled
from verify import lines, sparse

groups = ("site", "band", "ordinary", "random")


def coefficients(w, ids, d):
    """Return W(I+D W[ids,:])^{-1} D and solve diagnostics."""
    small = np.eye(len(ids)) + d @ w[ids]
    t = np.linalg.solve(small, d)
    eta = norm(small @ t - d) / max(
        norm(small) * norm(t) + norm(d), np.finfo(float).tiny
    )
    require(eta <= 1e-10, "invalid Woodbury solve")
    return w @ t, {"condition": np.linalg.cond(small), "backward": eta}


def columns(root, n):
    return np.fromfile(root / "action.f64", "<f8").reshape(-1, n).T


def prepare(case, root, mask, reverse):
    a = original(case)
    n = a.shape[0]
    attempts = lines(root, "attempt")
    require(
        len(attempts) > 1 and attempts[0][2] == "0" and attempts[1][0] == "2",
        "need committed first Schur",
    )
    m = int(attempts[0][-1])
    p, q = [np.fromfile(root / ("l1" + key), "<i4") for key in "pq"]
    s, t = [np.fromfile(root / ("l1" + key), "<f8") for key in "st"]
    pressure = np.flatnonzero(np.fromfile(case / "field.u8", "u1") == 4)
    equal(pressure, np.arange(pressure[0], n))
    for order in (p, q):
        require(np.all(order[:m] < pressure[0]), "lost pressure")
    c = scaled(a, p, q, s, t)
    h = c[:m, :m]
    lu = splu(h.tocsc(), permc_spec="MMD_AT_PLUS_A")
    schur = sparse(root, "a2", (n - m, n - m), csr_matrix)
    e = c[m:, :m]
    samples = np.fromfile(root / "sample.i32", "<i4")
    ids = np.stack([mask[g] + pressure[0] - 1 for g in groups])
    equal(ids.ravel(), samples)
    require(
        len(np.unique(samples)) == samples.size
        and ids.min() >= pressure[0]
        and ids.max() < n,
        "invalid pressure masks",
    )
    W = columns(root, n)
    equal(W.shape, (n, len(samples)))
    result = {}
    for g, ix, w in zip(groups, ids, np.split(W, len(groups), axis=1)):
        rows = np.argsort(p)[ix] - m
        cols = np.argsort(q)[ix] - m
        exact = []
        residuals = []
        for block in np.array_split(cols, (len(cols) + 15) // 16):
            rhs = c[:m, m + block].toarray()
            x = lu.solve(rhs)
            for _ in range(2):
                x += lu.solve((rhs - h @ x.astype(np.longdouble)).astype(float))
            rel = norm(rhs - h @ x, axis=0) / np.maximum(
                norm(rhs, axis=0), np.finfo(float).tiny
            )
            require(np.all(rel <= 1e-8), "inaccurate leading solve")
            residuals.extend(rel)
            exact.append(c[m:, m + block].toarray() - e @ x)
        scale = np.outer(s[p[m:]], t[ix])
        ref = np.column_stack(exact) / scale
        delta = ref - schur[:, cols].toarray() / scale
        d = delta[rows].copy()
        sign = -1 if reverse else 1
        z, stats = coefficients(w, ix, sign * d)
        folder = root / g
        folder.mkdir()
        ids[0].astype("<i4").tofile(folder / "sample.i32")
        ix.astype("<i4").tofile(folder / "patch.i32")
        z.T.astype("<f8").tofile(folder / "Z.f64")
        np.save(folder / "D.npy", d)
        after = delta.copy()
        after[rows] -= sign * d
        result[g] = dict(
            **stats,
            sign=sign,
            k=len(ix),
            max_residual=max(residuals),
            reference=norm(ref),
            before=norm(delta),
            after=norm(after),
            block=norm(d),
            block_after=norm(after[rows]),
            normalized_before=norm(delta) / norm(ref),
            normalized_after=norm(after) / norm(ref),
        )
    return result


if __name__ == "__main__":
    require(sys.argv[4] in ("repair", "reverse"), "direction")
    print(
        json.dumps(
            prepare(
                Path(sys.argv[1]),
                Path(sys.argv[2]),
                np.load(sys.argv[3]),
                sys.argv[4] == "reverse",
            ),
            indent=2,
            allow_nan=False,
        )
    )
