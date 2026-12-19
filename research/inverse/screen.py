# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Read previous stock evidence, emit a preflight decision, never launch a solver."""

import argparse
import json
from pathlib import Path

from check import read, require
from fixtures import GIB, free_bytes

MIB = 1 << 20


def screen(dim, width, paths, detail):
    ladder = {2: (64, 128, 224, 448), 3: (16, 32, 50, 100)}[dim]
    require(width in ladder[1:], "unsupported stage")
    prior = ladder[ladder.index(width) - 1]
    n, n0 = width**dim, prior**dim
    shapes = {"regular", "irregular", "thin"}
    seeds = set(range(13901, 13904)) if n0 == 4096 else {13904}
    missing = {(seed, shape) for seed in seeds for shape in shapes}
    rss = slots = continuing = 0
    for path in paths:
        h, attempts, _, result = read(path, "stock")
        require(h["dim"] == dim and h["width"] == prior, "wrong preceding width")
        missing.remove((h["seed"], h["shape"]))
        require(result["rss"] > 0 and result["fill"] > 0, "missing measurements")
        rss = max(rss, result["rss"])
        slots = max(slots, result["fill"])
        commits = [a for a in attempts if not a["retry"]]
        require(commits and not attempts[-1]["retry"] and
                sum(a["committed"] for a in commits) + result["s"] == n0,
                "incomplete case")
        if n0 == 4096:
            require(len(commits) == 1 and result["fill"] >= result["s"]**2,
                    "terminal square must cover Schur")
            continue
        with path.with_suffix(".ledger").open() as stream:
            rows = [r for r in map(json.loads, stream) if r.get("event") == "commit"]
        require([r["committed"] for r in rows] == [a["committed"] for a in commits],
                "missing commitment records")
        for a, row in zip(commits, rows):
            require(row["attempt"] == a["attempt"] and
                    row["remaining"] == a["incoming"] - a["committed"], "size")
            slots = max(slots, row["slots"])
        continuing = max([continuing] + [r["slots"] for r in rows[:-1]])
    require(not missing, "incomplete control set")
    target = width == ladder[-1]
    cap = (12 if target else 3) * GIB
    dense = (512 if target else 64) * MIB
    trace = 64 * MIB if detail else 0
    z = n * 3**dim

    def project(value):
        return (value * n + n0 - 1) // n0

    component = (2 * (12*z + 8*(n + 1)) + 352*n + 64*project(slots) +
                 dense + (256+512)*MIB + trace)
    address_slots = max(z, project(continuing))
    free = free_bytes()
    return dict(dim=dim, width=width, n=n, n0=n0, rss=rss, slots=slots, cap=cap,
                dense=dense, detail=trace, component=component,
                double_rss=project(2*rss), headroom=free,
                ordinary_slots_bytes=144*address_slots, pivot_slots_bytes=424*address_slots,
                pass_screen=(free > cap + 8*GIB and max(component, project(2*rss),
                             144*address_slots + 512*MIB + trace) < cap))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int, choices=(2, 3))
    parser.add_argument("width", type=int)
    parser.add_argument("prior_stock", nargs="+", type=Path)
    parser.add_argument("--detail", action="store_true")
    args = parser.parse_args()
    report = screen(args.dimension, args.width, args.prior_stock, args.detail)
    print(json.dumps(report))
    raise SystemExit(0 if report["pass_screen"] else 75)
