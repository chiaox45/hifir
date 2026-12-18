# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconstruct within-attempt contrasts from an exported prefix trace."""

import json
import math
import sys
from collections import defaultdict
from fractions import Fraction


def require(ok, what):
    if not ok:
        raise ValueError(what)


def read(path, mode):
    attempts, groups = [], defaultdict(dict)
    with open(path, encoding="utf-8") as rows:
        header = json.loads(next(rows))
        require(header["mode"] == mode, "wrong mode")
        if header["shape"] == "pivot-star":
            require((header["dim"], header["width"], header["n"]) == (0, 0, 881),
                    "growth fixture")
        elif header["shape"] == "retry-blocks":
            require((header["dim"], header["width"], header["n"]) == (0, 0, 211),
                    "retry fixture")
        else:
            require(header["n"] == header["width"] ** header["dim"], "dimension")
        result = None
        for line in rows:
            row = json.loads(line)
            require(result is None, "extra records")
            if "attempt" in row:
                require(row["attempt"] == len(attempts), "attempt sequence")
                require(row["eligible"] == row["accepted"] + row["diagonal"]
                        + row["inverse"], "candidate accounting")
                attempts.append(row)
            elif "key" in row:
                key = tuple(row["key"])
                group = row["rejected"]
                require(mode == "trace" and 0 <= key[0] < len(attempts), "attempt")
                require(group in (0, 1) and group not in groups[key], "duplicate")
                require(row["count"] > 0 and 0 <= row["marked"] <= row["count"],
                        "mark count")
                groups[key][group] = row["count"], row["marked"]
                for side in (row["lower"], row["upper"]):
                    s = side["sum"]
                    expected = max((1 - s, -1 - s), key=abs)
                    require(math.isclose(side["estimate"], expected, rel_tol=1e-12),
                            "signed recurrence")
                    require(math.isclose(side["entry"] * side["previous"],
                                         side["product"], rel_tol=1e-12), "term")
                    if side["count"]:
                        require(side["step"] < row["step"], "source timing")
                upper = abs(row["upper"]["estimate"]) > abs(row["lower"]["estimate"])
                side = row["upper" if upper else "lower"]
                require(side["count"] and key[1] == upper, "selected side")
                require(group == (abs(side["estimate"]) > row["limit"]), "decision")
                m = attempts[key[0]]["eligible"]
                stages = (row["position"], row["step"], side["step"])
                require(key[2:5] == tuple(10 * j // m for j in stages), "stage")
            else:
                result = row
        require(attempts and result and result["flag"] == 0 and
                0 <= result["residual"] <= 1e-8, "incomplete or failed solve")
    return header, attempts, groups, result


def contrast(attempt, groups):
    if not attempt.get("detail_complete", True):
        require(not groups and attempt["matched"] is None and
                attempt["difference"] is None and attempt["omitted_total"] > 0,
                "partial match reported")
        return dict(attempt=attempt["attempt"], matched=None, difference=None,
                    detail_complete=False, omitted_total=attempt["omitted_total"])
    support = positive = negative = shared = 0
    expected = Fraction()
    observed = 0
    totals = [attempt["empty"], 0]
    for key, cells in groups.items():
        if key[0] != attempt["attempt"]:
            continue
        for k, (count, _) in cells.items():
            totals[k] += count
        if len(cells) < 2:
            continue
        shared += 1
        a, am = cells[0]
        r, rm = cells[1]
        positive += rm * a > am * r
        negative += rm * a < am * r
        support += r
        observed += rm
        expected += Fraction(am * r, a)
    require(totals == [attempt["accepted"], attempt["inverse"]], "missing groups")
    require(support == attempt["matched"], "support")
    value = float((observed - expected) / support) if support else None
    require(math.isclose(value, attempt["difference"], abs_tol=1e-12)
            if support else attempt["difference"] is None, "contrast")
    return dict(attempt=attempt["attempt"], matched=support,
                unmatched=totals[1]-support, shared=shared, positive=positive,
                negative=negative, difference=value)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: check.py trace.jsonl stock.jsonl")
    header, attempts, groups, result = read(sys.argv[1], "trace")
    base, reference, _, stock = read(sys.argv[2], "stock")
    for key in base.keys() - {"mode", "assembly"}:
        require(base[key] == header[key], key)
    require(len(reference) == len(attempts), "attempt count")
    for key in ("fill", "s", "rank", "calls", "it", "flag", "residual"):
        require(stock[key] == result[key], key)
    for row, ctrl in zip(attempts, reference):
        for key in ctrl.keys() - {"seconds", "schur"}:
            require(row[key] == ctrl[key], key)
    for row in attempts:
        print(json.dumps(contrast(row, groups), allow_nan=False))
