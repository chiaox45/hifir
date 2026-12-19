# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconstruct both axes of the committed hierarchy independently of the observer."""

import hashlib

import numpy as np
from choices import digest, equal, original, require, scaled
from fields import summarize
from scipy.sparse import csc_matrix, csr_matrix


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def lines(root, key):
    with (root / "log").open() as stream:
        return [line.split()[1:] for line in stream if line.startswith(key + " ")]


def parity(off, trace, legacy=False):
    for key in ("estimate", "true"):
        require(lines(off, key) and lines(off, key) == lines(trace, key), key)
    for key in ("solve", "factor"):
        require(lines(off, key)[0][:-1] == lines(trace, key)[0][:-1], key)
    require(sha(off / "solution.f64") == sha(trace / "solution.f64"), "solution bytes")
    if legacy:
        return
    for key in ("stored", "capacity"):
        require(lines(off, key) == lines(trace, key), key)

    def factors(path):
        return {p.name: sha(p) for p in sorted(path.glob("l[0-9]*"))}

    values = factors(off)
    require(values and values == factors(trace), "factor bytes")
    return values


def sparse_equal(a, b):
    a, b = a.tocsr(), b.tocsr()
    a.sort_indices()
    b.sort_indices()
    equal(a.shape, b.shape)
    for k in ("indptr", "indices", "data"):
        equal(getattr(a, k), getattr(b, k))


def sparse(path, key, shape, kind):
    ptr = np.fromfile(path / (key + "ptr"), "<i8")
    ind = np.fromfile(path / (key + "ind"), "<i4")
    data = np.fromfile(path / (key + "val"), "<f8")
    return kind((data, ind, ptr), shape=shape)


def exchanged(n, m, selected):
    order = np.arange(n)
    if selected is not None:
        h = m // 2
        i = np.asarray(selected, dtype=int)
        require(
            len(np.unique(i)) == len(i) == m // 64 and np.all((0 <= i) & (i < h)),
            "dose",
        )
        order[i], order[i + h] = order[i + h], order[i]
    return order


def verify(case, path, pi, arm, selected=None):
    fields = summarize(case, path / "log")
    records = lines(path, "attempt")
    stores = lines(path, "stored")
    starts = lines(path, "pre")
    require(len(records) == len(starts), "missing pre")
    result = []
    history = []
    maps = [pi.copy(), pi.copy()]
    events = iter(lines(path, "event"))
    count = 0
    before_retry = None
    for pre, record in zip(starts, records):
        j, level, sym, branch, n, m0, m = pre
        level, sym, n, m0, m = map(int, (level, sym, n, m0, m))
        lev, pivot, retry, incoming, eligible, actual, accepted, diag, inv, commit = (
            map(int, record)
        )
        equal([lev, incoming, eligible, actual], [level, n, m, m])
        require(n == len(maps[0]) == m0 and level == len(history) + 1, "level")
        expected = "RCM" if arm == 3 and sym and level == 1 and m < m0 else "AMD"
        require(branch == (expected if m else "skip"), "dispatch")
        key = "a" + j

        def read(name, dtype="<i4"):
            return np.fromfile(path / (key + name), dtype)  # noqa: B023 - prefix switches to the committed factor

        raw = original(case) if level == 1 else sparse(path, key, (n, n), csr_matrix)
        s, t = read("s", "<f8"), read("t", "<f8")
        order = np.arange(n)
        if m:
            order[:m] = read("order", "<i8")
        equal(np.sort(order[:m]), np.arange(m))
        delta = exchanged(n, m, selected if level == 1 else None)
        hashes = {}
        for axis, ids in zip("pq", maps):
            match, initial, edited = read("m" + axis), read(axis), read("r" + axis)
            equal(np.sort(match), np.arange(n))
            equal(match[order], initial)
            equal(initial[delta], edited)
            hashes[axis] = [digest(ids[x]) for x in (match, initial, edited)]
        if before_retry is not None:
            require(hashes == before_retry, "retry changed pairs")
        before_retry = hashes if retry else None
        row = {
            "level": level,
            "symmetric": sym,
            "branch": branch,
            "n": n,
            "m0": m0,
            "m": m,
            "hashes": hashes,
            "retry": retry,
            "committed": commit,
            "pivot": pivot,
            "accepted": accepted,
            "diagonal": diag,
            "inverse": inv,
        }
        result.append(row)
        observed = np.asarray(
            [list(map(int, next(events))) for _ in range(m)], dtype=int
        ).reshape(m, 7)
        equal(observed[:, 0], int(j) - 1)
        equal(observed[:, 1], np.arange(m))
        for a, axis in enumerate("pq"):
            equal(
                np.sort(pi[observed[:, 2 + a]]), np.sort(maps[a][read("r" + axis)[:m]])
            )
        if retry:
            require(commit == 0, "discarded commitment")
            continue
        key = "l" + str(level)
        equal(list(map(int, stores[level - 1][:3])), [level, n, commit])
        perms = [read(x) for x in "pq"]
        saved = []
        for a, (axis, ids, perm) in enumerate(zip("pq", maps, perms)):
            equal(np.sort(perm), np.arange(n))
            equal(read("i" + axis)[perm], np.arange(n))
            values = ids[perm]
            if commit:
                equal(values[:commit], pi[observed[observed[:, 6] == 0, 2 + a]])
            else:
                equal(perm, np.arange(n))
            saved.append((values[:commit], np.argsort(perm)))
            maps[a] = values[commit:]
            hashes[axis].extend([digest(values), digest(maps[a])])
            if level == 1 and selected is not None:
                pos = np.argsort(perm)[
                    np.fromfile(path / ("a1" + axis), "<i4")[selected]
                ]
                row[axis + "_displacement"] = (pos - selected).tolist()
        history.append(saved)
        if commit:
            equal(read("s", "<f8"), s)
            equal(read("t", "<f8"), t)
            c = scaled(raw, *perms, s, t)
            for block, part in (("E", c[commit:, :commit]), ("F", c[:commit, commit:])):
                if part.shape[0] and part.shape[1]:
                    sparse_equal(
                        sparse(path, key + block, part.shape, csc_matrix), part
                    )
        count += commit
        for block in "LUEF":
            ptr = read(block + "ptr", "<i8")
            if len(ptr):
                count += int(ptr[-1] - ptr[0])
    require(before_retry is None and len(stores) == len(history), "incomplete attempts")
    for ids, axis in zip(maps, ("rows", "cols")):
        equal(ids, pi[np.fromfile(path / axis, "<u8")])
    k = len(maps[0])
    if k:
        backend = read("pivot") - 1
        equal(np.sort(backend), np.arange(k))
        equal(maps[1][backend][np.argsort(backend)], maps[1])
        result[-1]["qr_columns"] = digest(maps[1][backend])
        require(
            (path / (key + "backup")).stat().st_size
            == (path / (key + "dense")).stat().st_size
            == 8 * k * k,
            "dense pair",
        )
        count += k * k
    for saved in history[::-1]:
        maps = [np.r_[front, tail][inv] for (front, inv), tail in zip(saved, maps)]
    equal(maps, [pi, pi])
    size, slots, rank = map(int, lines(path, "capacity")[0])
    require(slots == count == int(lines(path, "factor")[0][1]), "slot tally")
    require(rank == len(pi) - k + fields["terminal"][2], "rank")
    return {
        "attempts": result,
        "fields": fields,
        "bytes": size,
        "slots": slots,
        "rank": rank,
        "dense_pair": 16 * k * k,
    }
