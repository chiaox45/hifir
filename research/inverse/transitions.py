# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Join two bounded ID exports after validating them against saved stock."""

import json
import sys
from collections import Counter
from itertools import product

from check import require


def load(path, reference, shape):
    with open(path, encoding="utf8") as f:
        header, *events, attempt, result = map(json.loads, f)
    with open(reference, encoding="utf8") as f:
        base, counts, solve = map(json.loads, f)
    require(header["shape"] == shape and header["mode"] == "ids", "wrong export")
    require(base["mode"] == "stock", "wrong reference")
    for actual, expected, exclude in (
        (header, base, {"assembly", "mode"}),
        (attempt, counts, {"seconds", "schur"}),
        (result, solve, {"setup", "qr", "rss", "solve", "total"}),
    ):
        for key in expected.keys() - exclude:
            require(actual[key] == expected[key], f"{path} differs on {key}")
    n = header["n"]
    require(
        n
        == header["width"] ** header["dim"]
        == len(events)
        == attempt["eligible"]
        == attempt["incoming"],
        "incomplete eligibility",
    )
    require(
        attempt["attempt"] == 0
        and attempt["level"] == 1
        and not any(attempt[k] for k in ("pivot", "retry", "swaps", "planned")),
        "unexpected path",
    )
    require(result["flag"] == 0 and 0 <= result["residual"] <= 1e-8, "solve failed")
    counts = Counter()
    for i, event in enumerate(events):
        require(event["position"] == i and event["step"] == counts["A"], "bad order")
        counts[event["decision"]] += 1
    require(
        counts
        == Counter(A=attempt["accepted"], D=attempt["diagonal"], I=attempt["inverse"])
        and attempt["committed"] == counts["A"],
        "decision margins",
    )
    axes = {}
    for axis in ("row", "col"):
        ids = {e[axis]: e for e in events}
        require(ids.keys() == set(range(n)), "missing or duplicate ID")
        require(
            sum(e[axis + "_marked"] for e in events) == header["marked"], "mask size"
        )
        axes[axis] = ids
    for key in ("_marked", "_shifted"):
        require(
            all(
                axes["row"][i]["row" + key] == axes["col"][i]["col" + key]
                for i in range(n)
            ),
            "inconsistent physical masks",
        )
    return header, axes, attempt["committed"]


def summarize(axis, initial, final, header, net):
    n, width = header["n"], header["width"]
    moved = {i for i, e in final.items() if e[axis + "_shifted"]}
    centres = {
        i
        for i in range(n)
        if i % width < width - 1
        and all(i // width**k % width % 6 == 1 for k in range(header["dim"]))
    }
    marked = {i for i, e in final.items() if e[axis + "_marked"]}
    require(moved == centres and moved <= marked, "shifted ID map")
    require(not any(e[axis + "_shifted"] for e in initial.values()), "control shifted")
    partners = {i + 1 for i in moved}
    require(partners <= marked, "missing incident endpoint")
    diagonal = {i for i, e in final.items() if e["decision"] == "D"}
    groups = {
        (g, m): Counter() for g in ("shifted", "incident", "clean") for m in (0, 1)
    }
    for i, a in initial.items():
        b = final[i]
        mismatch = int(a["row"] != a["col"] or b["row"] != b["col"])
        group = "shifted" if i in moved else "incident" if i in marked else "clean"
        groups[group, mismatch][a["decision"] + b["decision"]] += 1
    total = sum(groups.values(), Counter())
    require(
        sum(total.values()) == n
        and total["IA"] + total["DA"] - total["AI"] - total["AD"] == net,
        "net progress",
    )
    return {
        "axis": axis,
        "eligible": n,
        "net": net,
        "unequal": sum(c.total() for (_, m), c in groups.items() if m),
        "diagonal_shifted": len(diagonal & moved),
        "diagonal_partner": len(diagonal & partners),
        "diagonal_xor_shifted": len(diagonal ^ moved),
        "shifted_first": {
            s: sum(ids[i]["position"] < ids[i + 1]["position"] for i in moved)
            for s, ids in (("irregular", initial), ("thin", final))
        },
        "transitions": [
            dict(
                group=g,
                mismatch=m,
                **{x + y: c[x + y] for x, y in product("ADI", repeat=2)},
            )
            for (g, m), c in groups.items()
        ],
    }


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit("transitions.py irregular.ids thin.ids irregular.stock thin.stock")
    a, before, left = load(sys.argv[1], sys.argv[3], "irregular")
    b, after, right = load(sys.argv[2], sys.argv[4], "thin")
    for k in ("n", "width", "dim", "seed", "matrix_MiB"):
        require(a[k] == b[k], "unpaired " + k)
    print(
        json.dumps(
            {
                "dim": b["dim"],
                "seed": b["seed"],
                "axes": [
                    summarize(axis, before[axis], after[axis], b, right - left)
                    for axis in ("row", "col")
                ],
            }
        )
    )
