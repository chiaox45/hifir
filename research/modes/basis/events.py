# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""First direct interactions with frozen pair-sum, difference and chain fields."""

import json
import sys
from pathlib import Path

import numpy as np
from basis import read, rotate, vectors
from scipy.sparse import csc_matrix, csr_matrix

sys.path.insert(0, "research/order")
from verify import lines, sparse


def events(w):
    root = w.parent
    n, _d, t = root.name.split("-")
    N = (root / "b0").stat().st_size // 8
    V = rotate(
        vectors(int(n), t == "K", N),
        read(root / w.name[0] / "planes", "<i4").reshape(-1, 2),
    )
    active = V[:, ::4] != 0
    V = V[:, ::4]
    rows = cols = np.arange(N)

    def stream():
        with (w / "log").open() as f:
            yield from parse(f)

    def parse(f):
        for l in f:
            if l.startswith("growth "):
                g = l.split()[1:]
            if l.startswith("event "):
                e = list(map(int, l.split()[1:]))
                assert e[:2] == list(map(int, g[:2]))
                yield e, list(map(float, g[2:]))

    reader = stream()
    record = []
    for level, pivot, retry, n, eligible, actual, m, diag, inv, commit in [
        map(int, r) for r in lines(w, "attempt")
    ]:
        assert not pivot and not retry and m == commit and eligible == actual

        def arr(key, level=level):
            return read(w / f"l{level}{key}", "<i4")

        p, q = arr("p"), arr("q")
        rq = read(w / f"a{level}rq", "<i4")
        occ = [{} for _ in range(3)]
        counts = [0, 0, 0]
        for i in range(eligible):
            (a, pos, r, c, _fr, _fc, code), g = next(reader)
            assert a == level - 1 and i == pos
            counts[code] += 1
            if code != 1:
                assert (max(abs(g[0]), abs(g[1])) > g[2]) == (code == 2)
            if active[c].any():
                for f in np.flatnonzero(active[c]):
                    occ[f].setdefault(
                        ["accept", "diagonal", "inverse"][code], [pos, r, c, *g]
                    )
        assert counts == [m, diag, inv]
        slots = np.memmap(w / f"trace{level}slots", mode="r", dtype="i4,i4,i4,i4,f8")
        # Direct right support only. Save actual coefficient and both original-coordinate labels.
        for k in range(0, len(slots), 250000):
            if all(all(key in r for key in ["L0", "U0", "L1", "U1"]) for r in occ):
                break
            z = slots[k : k + 250000]
            j = z["f0"]
            i = z["f1"]
            side = z["f2"]
            stage = z["f3"]
            cid = cols[np.where(side, i, q[j])]
            for f, r in enumerate(occ):
                for b, label in enumerate("LU"):
                    for s in (0, 1):
                        key = label + str(s)
                        if key in r:
                            continue
                        hit = np.flatnonzero(
                            (side == b) & (stage == s) & active[cid, f] & (z["f4"] != 0)
                        )
                        if len(hit):
                            h = hit[0]
                            r[key] = [
                                j[h],
                                rows[p[j[h]] if b else i[h]],
                                cid[h],
                                float(z["f4"][h]),
                            ]
        dz = np.memmap(w / f"trace{level}diag", mode="r", dtype="i4,i4,f8,f8")
        for k in range(0, len(dz), 250000):
            if all("update" in r for r in occ):
                break
            z = dz[k : k + 250000]
            cid = cols[rq[z["f1"]]]
            for f, r in enumerate(occ):
                if "update" in r:
                    continue
                h = np.flatnonzero(active[cid, f] & (z["f2"] != z["f3"]))
                if len(h):
                    j = h[0]
                    r["update"] = [
                        z["f0"][j],
                        cid[j],
                        float(z["f2"][j]),
                        float(z["f3"][j]),
                    ]
        for label in "LU":

            def block(stage, label=label, level=level, n=n, m=m):
                return sparse(
                    w,
                    f"c{level}{stage}{label}",
                    (n - m, m) if label == "L" else (m, n - m),
                    csr_matrix if label == "L" else csc_matrix,
                )

            delta = (block("pre") - block("post")).tocoo()
            for f, r in enumerate(occ):
                lo = label == "L"
                dest = cols[q[delta.col + (0 if lo else m)]]
                piv = delta.col if lo else delta.row
                h = np.flatnonzero(active[dest, f])
                if len(h):
                    j = h[piv[h].argmin()]
                    r[label + "tail"] = [
                        piv[j],
                        rows[p[delta.row[j] + (m if lo else 0)]],
                        dest[j],
                        float(delta.data[j]),
                    ]
        record.append({"level": level, "counts": counts, "first": occ})
        rows = rows[p[m:]]
        cols = cols[q[m:]]
    assert next(reader, None) is None
    (w / "first.json").write_text(json.dumps(record, default=int))
    print(w, [list(r) for r in record[0]["first"]], flush=True)


for arg in sys.argv[1:]:
    events(Path(arg))
