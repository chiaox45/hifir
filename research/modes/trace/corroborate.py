# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Different block assembly and factor ordering on selected saved columns and sign loads."""

import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import splu

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, "research/order")
sys.path.insert(0, "research/stokes")
import assemble
from choices import original

for n in [72, 150]:
    a = np.load(f"geometry{n}.npz")
    q = a["q"]
    p = len(q)
    avg = np.ones(p)
    alt = np.tile((-1.0) ** np.arange(p // 4), 4)
    probes = np.column_stack([avg, alt, np.eye(p)[:, [0, p // 3, p - 1]]])
    m = (2 * n - 1) ** 2
    for d in [1000, 10000]:
        A = original(Path("phase-v") / f"{n}-{d}-smooth")
        K = A[:m, :m]
        M = assemble.operators(n, d)[7].diagonal()
        D = diags(M[q] ** -0.5)
        F = D @ A[2 * m + q, : 2 * m]
        pairs = a[f"pairs{d}"]
        i, j = pairs.T
        v = np.asarray(K[i, j]).ravel()
        W = coo_matrix((v, (i, j)), shape=K.shape)
        pair = diags(K.diagonal()) + W + W.T
        for mat, tag in ((pair, "pair"), (K, "H")):
            ref = a[f"{tag}{d}"][:p, :p]
            lu = splu(mat.tocsc(), permc_spec="MMD_AT_PLUS_A")
            y = np.zeros_like(probes)
            for k in (0, m):
                g = F[:, k : k + m]
                b = g.T @ probes
                x = lu.solve(b)
                x += lu.solve((b - mat @ x.astype(np.longdouble)).astype(float))
                y += g @ x
            dif = norm(y - ref @ probes, axis=0) / norm(y, axis=0)
            print(n, d, tag, dif.tolist(), flush=True)
            assert max(dif) < 1e-8
        labels = a[f"labels{d}"]
        sizes = np.bincount(labels)
        mids = np.flatnonzero(sizes > 2)
        nv = (n - 1) ** 2
        print(
            "chains edge-only/vertex",
            sum(np.all(np.flatnonzero(labels == k) >= nv) for k in mids),
            len(set(labels[:nv]) & set(mids)),
        )
        H = a[f"H{d}"][:p, :p]
        for tag in ("pair", "point"):
            g = a[f"{tag}{d}"]
            diag = np.median(np.abs(np.diag(g) / np.diag(H) - 1))
            fro = np.sqrt(np.sum((H - g) ** 2) / np.sum(H**2))
            row = json.loads(Path(f"geometry{n}.json").read_text())[str(d)][tag]
            np.testing.assert_allclose(
                [diag, fro], [row["diag_median"], row["fro"]], rtol=1e-11
            )
