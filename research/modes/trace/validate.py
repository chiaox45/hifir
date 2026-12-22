# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Replay stock factor construction from slot records, without applying G."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import csc_matrix, csr_matrix, vstack

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, "research/order")
from choices import original, scaled
from verify import sha, sparse, sparse_equal, verify

base = Path("phase-v")
N = int(sys.argv[1])
root = Path(f"n{N}")
manifest = {
    r.split()[1]: r.split()[0]
    for r in (base / "analysis/RESULTS").read_text().splitlines()
}


def digest(path):
    d = hashlib.sha256()
    with (path / "log").open("rb") as f:
        for line in f:
            if line.startswith((b"event ", b"pre ", b"attempt ", b"terminal ")):
                d.update(line)
    return d.hexdigest()


def growth(path):
    with (path / "log").open() as f:
        g = None
        for line in f:
            if line.startswith("growth "):
                assert g is None
                g = line.split()[1:]
            elif line.startswith("event "):
                e = line.split()[1:]
                assert g[:2] == e[:2]
                x, y, t = map(float, g[2:])
                assert ((max(abs(x), abs(y)) > t) == (e[-1] == "2")) and (
                    e[-1] != "1" or x == y == 0
                )
                g = None
        assert g is None


def replay(w, a, attempt):
    i = attempt["level"]
    n, m = a.shape[0], attempt["committed"]
    assert not attempt["retry"] and not attempt["pivot"] and 0 < m < n

    def read(k, dtype="<i4"):
        return np.fromfile(w / f"l{i}{k}", dtype)

    p, q = read("p"), read("q")
    c = scaled(a, p, q, read("s", "<f8"), read("t", "<f8"))[m:, m:]
    d = read("d", "<f8")[:m]
    r = {
        k: attempt[k]
        for k in ("level", "branch", "n", "m", "committed", "diagonal", "inverse")
    }
    slots = np.memmap(w / f"trace{i}slots", mode="r", dtype="i4,i4,i4,i4,f8")
    j, k, side, state, v = (slots[x] for x in slots.dtype.names)
    assert np.all(
        (j >= 0)
        & (j < m)
        & (k >= 0)
        & (k < n)
        & (side >= 0)
        & (side <= 1)
        & (state >= 0)
        & (state <= 2)
        & np.isfinite(v)
    )
    post = []
    for b, label in enumerate("LU"):
        inv = read("iq" if b else "ip")
        for z, name in enumerate(("numeric", "space", "kept")):
            mask = (side == b) & (state == z)
            r[label + name] = int(mask.sum())
            r[label + name + "NZ"] = np.count_nonzero(v[mask])
        mat = csr_matrix((v[mask], (inv[k[mask]], j[mask])), shape=(n, m))
        assert mat.nnz == mask.sum()
        square = sparse(w, f"l{i}" + label, (m, m), csc_matrix)

        def tail(stage, b=b, label=label):
            return sparse(
                w,
                f"c{i}" + stage + label,
                (m, n - m) if b else (n - m, m),
                csc_matrix if b else csr_matrix,
            )

        pre, after = tail("pre"), tail("post")
        assert (after.multiply(pre - after)).nnz == 0
        stack = vstack((square.T, pre.T)) if b else vstack((square, pre))
        sparse_equal(mat, stack)
        r[label + "tailNZ"] = (pre - after).nnz
        post.append(after)
    diag = np.memmap(w / f"trace{i}diag", mode="r", dtype="i4,i4,f8,f8")
    piv, dest, before, after = (diag[x] for x in diag.dtype.names)
    r["candidates"] = len(diag)
    r["changed"] = int(np.count_nonzero(before != after))
    # Incoming IDs are mapped separately for the two axes of each pivot.
    assert dest.max() < attempt["m"] and dest.min() >= 0
    parts = []
    for b, axis in enumerate("pq"):
        initial = np.fromfile(w / f"a{i}r{axis}", "<i4")
        idx = np.argsort(initial)
        mask = (side == b) & (idx[k] < attempt["m"])
        mask &= idx[k] > idx[(q if b else p)[j]]
        parts.append(csr_matrix((v[mask], (j[mask], idx[k[mask]])), shape=(m, n)))
    update = parts[0].multiply(parts[1]).multiply(d[:, None]).tocsr()
    delta = csr_matrix((before - after, (piv, dest)), shape=(m, n))
    assert delta.nnz == len(diag)
    r["diagRel"] = norm((update - delta).data) / max(
        norm(before) + norm(update.data), 1e-300
    )
    assert r["diagRel"] < 1e-12, r
    s = sparse(w, f"c{i}S", c.shape, csr_matrix)
    up = post[0].multiply(d) @ post[1].tocsr()
    r["closure"] = norm((c - up - s).data) / max(norm(c.data) + norm(up.data), 1e-300)
    assert r["closure"] <= 1e-10, r
    if (w / f"l{i}backup").exists():
        assert np.array_equal(
            read("backup", "<f8").reshape(c.shape, order="F"), s.toarray()
        )
    else:
        sparse_equal(s, sparse(w, f"a{i + 1}", c.shape, csr_matrix))
    print(w, i, r["changed"], r["diagRel"], r["closure"], flush=True)
    return s, r


results = []
for name in ("scalar", "stokes"):
    case = root / "scalar" if name == "scalar" else base / f"{N}-10000-smooth"
    for order in ("stock", "auto"):
        w = root / (name + "-" + order)
        a = original(case)
        data = verify(case, w, np.arange(a.shape[0]), 1 if order == "stock" else 3)
        growth(w)
        data["events"] = digest(w)
        if name == "stokes":
            ref = base / (case.name + "." + order + ".BC")
            expected = {
                Path(k).name: h
                for k, h in manifest.items()
                if k.startswith(ref.name + "/")
                and (
                    Path(k).name in ("rows", "cols")
                    or Path(k).name[0] in "al"
                    and Path(k).name[1].isdigit()
                )
            }
            assert expected and data["events"] == digest(ref)
            for key, h in expected.items():
                assert sha(w / key) == h, key
            data["matchedFiles"] = len(expected)
        elif order == "auto":
            assert digest(root / "scalar-stock") == data["events"]
            for f in w.glob("l[0-9]*"):
                assert sha(root / "scalar-stock" / f.name) == sha(f)
        for attempt in data["attempts"]:
            a, r = replay(w, a, attempt)
            results.append(dict(N=N, case=name, order=order, **r))
        (w / "checked.json").write_text(json.dumps(data, indent=2, default=int))
with (root / "checks.csv").open("w") as f:
    writer = csv.DictWriter(f, results[0])
    writer.writeheader()
    writer.writerows(results)
