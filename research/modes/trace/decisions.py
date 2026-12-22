# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Independent tests of gate values, numeric threshold and space truncation."""

import sys
from pathlib import Path

import numpy as np

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, "research/order")
from choices import original, scaled
from scipy.sparse import csr_matrix
from verify import lines, sparse


def decisions(w, a):
    lower = int(np.ceil(0.85 * a.nnz / a.shape[0]))
    row = np.maximum(lower, np.diff(a.indptr))
    col = np.maximum(lower, np.bincount(a.indices, minlength=len(row)))
    growth = np.array(lines(w, "growth"), dtype=float)
    events = np.array(lines(w, "event"), dtype=int)
    for attempt in lines(w, "attempt"):
        i, _, _, n, t, _, m, *_ = map(int, attempt)
        if i > 1:
            a = sparse(w, f"a{i}", (n, n), csr_matrix)

        def read(name, dt="<i4"):
            return np.fromfile(w / name, dt)

        p, q = [read(f"l{i}" + k) for k in "pq"]
        rp, rq = [read(f"a{i}r" + k) for k in "pq"]
        s, u = [read(f"l{i}" + k, "<f8") for k in "st"]
        d = scaled(a, rp, rq, s, u).diagonal()[:t].copy()
        z = np.memmap(w / f"trace{i}diag", mode="r", dtype="i4,i4,f8,f8")
        dest = z["f1"]
        # Find last update of each uncompressed candidate.
        last = np.full(t, -1)
        np.maximum.at(last, dest, np.arange(len(z)))
        used = last >= 0
        d[used] = z["f3"][last[used]]
        code = events[events[:, 0] == i - 1, -1]
        g = growth[growth[:, 0] == i - 1]
        lim = 3 if i == 1 else 2
        assert np.all(g[:, 4] == lim)
        with np.errstate(divide="ignore"):
            assert np.array_equal(np.abs(1 / d) > lim, code == 1)
        assert np.array_equal(d[code == 0], read(f"l{i}d", "<f8")[:m])
        tau = 1e-4 * (1 if i == 1 else 0.1)
        alpha = 20 if i == 2 else 10
        slots = np.memmap(w / f"trace{i}slots", mode="r", dtype="i4,i4,i4,i4,f8")
        for b, budget in enumerate([col[q[:m]], row[p[:m]]]):
            k = np.abs(g[code == 0, 2 + b])
            with np.errstate(divide="ignore"):
                cut = tau / (k * lim)
            counts = np.zeros((2, m), dtype=int)
            worst = np.zeros(m)
            best = np.full(m, np.inf)
            for start in range(0, len(slots), 500000):
                z = slots[start : start + 500000]
                r = z[z["f2"] == b]
                piv, stage, v = r["f0"], r["f3"], np.abs(r["f4"])
                assert np.array_equal(v <= cut[piv], stage == 0)
                for j, fn, y in [(1, np.maximum, worst), (2, np.minimum, best)]:
                    mask = stage == j
                    counts[j - 1] += np.bincount(piv[mask], minlength=m)
                    fn.at(y, piv[mask], v[mask])
            assert np.all(worst <= best)
            assert np.array_equal(
                counts[1], np.minimum(counts.sum(axis=0), alpha * budget)
            )
        row, col = row[p[m:]], col[q[m:]]
        print(w, i, t, len(slots), "ok", flush=True)


for N in map(int, sys.argv[1:]):
    root = Path(f"n{N}")
    for name in ("scalar", "stokes"):
        case = (
            root / "scalar" if name == "scalar" else Path(f"phase-v/{N}-10000-smooth")
        )
        for order in ("stock", "auto"):
            decisions(root / (name + "-" + order), original(case))
