# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check maps, accepted leading blocks and signed sparse fronts independently."""

import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix

research = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(research / "order"), str(research / "stokes")]
from verify import equal, lines, parity, require, sparse, sparse_equal, verify

dtype = np.dtype(
    [
        ("attempt", "<i4"),
        ("step", "<i4"),
        ("id", "<i4"),
        ("tag", "<i4"),
        ("value", "<f8"),
    ]
)


def verify_fronts(case, root, reference, auto):
    parity(reference, root)
    for key in ("event", "attempt", "pre", "terminal"):
        equal(lines(root, key), lines(reference, key))
    fields = np.fromfile(case / "field.u8", "u1")
    ids = np.arange(len(fields))
    verify(case, root, ids, 3 if auto else 1)
    records = np.asarray(lines(root, "attempt"), dtype=int)
    events = np.asarray(lines(root, "event"), dtype=int)
    bounds = np.asarray(lines(root, "bounds"), dtype=float)
    equal(len(events), len(bounds))
    equal(fields[events[:, 2:4]], events[:, 4:6])
    require(np.isfinite(bounds).all(), "invalid bounds")
    fronts = np.memmap(root / "fronts.bin", mode="r", dtype=dtype)
    require(
        np.all((fronts["attempt"] >= 0) & (fronts["attempt"] < len(records)))
        and np.all((fronts["tag"] >= 0) & (fronts["tag"] < 6))
        and np.isfinite(fronts["value"]).all(),
        "invalid front records",
    )
    maps = [ids, ids]
    for j, (level, pivot, retry, n, _, m, k, diag, inv, commit) in enumerate(records):
        mask = events[:, 0] == j
        decision = events[mask, 6]
        step, limit, lower, upper = bounds[mask].T
        equal(step, np.cumsum(decision == 0) - (decision == 0))
        equal(np.bincount(decision, minlength=3), [k, diag, inv])
        equal(np.maximum(abs(lower), abs(upper)) > limit, decision == 2)
        stage = fronts[fronts["attempt"] == j]
        require(np.all((stage["step"] >= 0) & (stage["step"] < k)), "invalid step")
        if retry:
            continue
        require(commit == k and k > 0, "requires nonempty leading block")
        for axis, (perm, block) in enumerate(zip("pq", "LU")):
            order = maps[axis][np.fromfile(root / f"l{level}{perm}", "<i4")]
            loc = np.full(len(ids), -1)
            loc[order] = np.arange(n)
            f = stage[stage["tag"] // 3 == axis]
            target = loc[f["id"]]
            require(np.all(target > f["step"]), "destination already eliminated")
            packed = f["step"].astype("i8") * n + target
            require(len(np.unique(packed)) == len(f), "repeated destination")
            keep = (target < k) & (f["tag"] % 3 == 2)
            coordinates = (target[keep], f["step"][keep])
            matrix = csc_matrix(
                (f["value"][keep], coordinates if axis == 0 else coordinates[::-1]),
                shape=(k, k),
            )
            sparse_equal(matrix, sparse(root, f"l{level}{block}", (k, k), csc_matrix))
            maps[axis] = order[k:]
        print(
            level,
            pivot,
            n,
            m,
            k,
            len(stage),
            np.bincount(stage["tag"], minlength=6).tolist(),
        )


if __name__ == "__main__":
    case, root, reference = map(Path, sys.argv[1:4])
    require(sys.argv[4] in ("auto", "stock"), "order")
    verify_fronts(case, root, reference, sys.argv[4] == "auto")
