###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconcile the paired small-grid ledger before comparing solve costs."""

import hashlib
import json
import sys
from collections import defaultdict
from itertools import product
from math import isclose, isfinite
from statistics import median

import numpy as np
from pilot import SIDE, loads

ARMS = ("stock", "blind", "ones", "wrong", "absolute", "signed")
FAMILIES = ("patch", "mixture", "dense")
SETTINGS = ((0.0001, 10.0), (0.01, 10.0), (0.01, 1.0))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_solve(solve, diag):
    curve = solve["curve"]
    require(
        solve["restart"] == 8 and 1 <= len(curve) == solve["calls"] <= 60, "solve calls"
    )
    require(all(isfinite(x) and x >= 0 for x in curve), "residual")
    require(
        (solve["flag"] == "converged" and curve[-1] <= 1e-10)
        or (solve["flag"] == "limit" and len(curve) == 60 and curve[-1] > 1e-10),
        "invalid stop or failed solve",
    )
    require(all(x > 1e-10 for x in curve[:-1]), "late stop")
    scaled = diag["double_G"]
    require(
        diag["scale_check"] and len(diag["steps"]) == len(scaled["steps"]),
        "scale control",
    )
    for trace in (diag, scaled):
        steps = trace["steps"]
        require(
            len(trace["defects"]) == 3 and min(3, len(curve)) <= len(steps) <= 3,
            "short diagnostic",
        )
        require(trace["calls"] == 3 + len(steps), "probe calls")
        for k, step in enumerate(steps):
            rho = step["rho"]
            require(0 <= rho <= trace["defects"][k] + 1e-10, "IR bound")
            if k < len(curve):
                require(abs(rho - curve[k]) <= 1e-10, "projected vs solved residual")
    for left, right in zip(diag["steps"], scaled["steps"], strict=True):
        require(
            abs(left["rho"] - right["rho"]) <= 1e-10
            and max(right["delta_z"], right["delta_w"]) <= 1e-8,
            "scaled space",
        )
    return solve["calls"] + diag["calls"] + scaled["calls"]


def check_arm(row, n, stock_l):
    levels = row["level"]
    (factor,) = row["factor"]
    sparse = 0
    for level in levels:
        require(level["n"] == n and 0 <= level["m"] <= n, "level size")
        n -= level["m"]
        sparse += sum(level[key] for key in ("m", "L", "U", "E", "F"))
    require(n == factor["terminal"] and 16 * n * n <= 64 * 2**20, "terminal budget")
    require(sparse + n * n == factor["nnz"], "factor storage")
    require(
        sum(x["L"] for x in levels) == stock_l + row["L_added"] - row["L_removed"],
        "L storage",
    )
    attempts = row["attempt"]
    require(
        [a["committed"] for a in attempts if not a["retry"]]
        == [x["m"] for x in levels],
        "commit history",
    )
    expected = (
        []
        if row["name"] == "stock"
        else [i for i, a in enumerate(attempts) if not a["pivot"]]
    )
    require([p["attempt"] for p in row["pass"]] == expected, "pass coverage")
    for p in row["pass"]:
        require(
            0
            <= p["numeric"]
            <= p["swaps"]
            <= p["conflicts"]
            <= p["kept"]
            <= p["candidates"],
            "exchange count",
        )
        require(0 <= p["net_l1"] <= p["absolute_l1"] * (1 + 1e-10), "cancellation")
        samples = [x for x in row["exchange"] if x["attempt"] == p["attempt"]]
        require(len(samples) == min(32, p["swaps"]), "sample count")
        for x in samples:
            require(
                x["gain"] > 0 and abs(x["in_value"]) >= 0.5 * abs(x["out_value"]),
                "exchange rule",
            )
        for key, flag in (("block_in", "in_in_block"), ("block_out", "out_in_block")):
            hits = sum(x[flag] for x in samples)
            require(
                hits <= p[key] <= hits + p["swaps"] - len(samples), "sample survival"
            )
            if not attempts[int(p["attempt"])]["committed"]:
                require(p[key] == 0, "discarded exchange")
    solves = row["solves"]
    require(len(solves) == 4, "solve count")
    calls = sum(
        check_solve(s, d) for s, d in zip(solves, row["diagnostics"], strict=True)
    )
    require(calls == row["applications"], "applications")
    first = row["solve_order"][0]
    single = row["setup_s"] + solves[first]["seconds"]
    batch = row["setup_s"] + sum(s["seconds"] for s in solves)
    total = batch + row["diagnostics_s"] + row["comparison_s"]
    for key, expected_s in (
        ("single_s", single),
        ("four_s", batch),
        ("all_in_s", total),
    ):
        require(
            0 < expected_s < float("inf")
            and isclose(row[key], expected_s, rel_tol=1e-12),
            key,
        )


def check_pair(arms, index, n, hashes, other):
    require(len(arms) == len(ARMS) and set(arms) == set(ARMS), "arm coverage")
    base = sum(x["L"] for x in arms["stock"]["level"])
    known = index if index < 2 else 0
    probes = hashes[:2] if index == 2 else [hashes[index]]
    wrong = other[:2] if index == 2 else [hashes[1 - index]]
    random = np.random.default_rng(13903)
    blind = random.choice([-1.0, 1.0], (len(probes), n)) / np.sqrt(n)
    ones = np.ones_like(blind) / np.sqrt(n)
    if index == 2:
        ones[1, 1::2] *= -1
    for name, row in arms.items():
        require(row["solve_order"] == [known, 1 - known, 2, 3], "solve order")
        check_arm(row, n, base)
        actual = row["probe_sha256"]
        if name == "stock":
            require(
                not actual and row["L_added"] == row["L_removed"] == 0, "changed stock"
            )
        elif name in ("signed", "absolute", "wrong"):
            require(
                actual == (wrong if name == "wrong" else probes),
                "wrong setup direction",
            )
        else:
            expected = blind if name == "blind" else ones
            require(
                actual == [hashlib.sha256(x).hexdigest() for x in expected],
                "blind probes",
            )


def check_twins(left, right):
    """The opposite twin's wrong guard must reconstruct the signed factor."""
    for a, b in ((left["signed"], right["wrong"]), (left["wrong"], right["signed"])):
        for key in (
            "probe_sha256",
            "level",
            "pass",
            "exchange",
            "L_added",
            "L_removed",
        ):
            require(a[key] == b[key], "twin replay " + key)
        for s, t in zip(a["solves"], b["solves"], strict=True):
            require(s["curve"] == t["curve"], "twin solve replay")


def report(stream):
    hashes = defaultdict(list)
    for meta, b in loads(13901):
        if meta["pair"] < 2:
            hashes[meta["family"]].append(hashlib.sha256(b).hexdigest())
    rng = np.random.default_rng(13904)
    costs = defaultdict(list)
    failures = defaultdict(int)
    calls = 0
    for rep, setting, family, index in product(range(3), SETTINGS, FAMILIES, range(3)):
        rec = json.loads(next(stream))
        key = (rep, setting, family, index)
        require(
            (rec["rep"], tuple(rec["tau_alpha"]), rec["family"], rec["setup"]) == key,
            "missing block",
        )
        require(rec["n"] == SIDE**2 and rec["nnz"] == 5 * SIDE**2 - 4 * SIDE, "grid")
        require(rec["sha256"] == hashes[family], "RHS hashes")
        require(
            [x["name"] for x in rec["arms"]] == list(rng.permutation(ARMS)), "arm order"
        )
        arms = {x["name"]: x for x in rec["arms"]}
        other = FAMILIES[(FAMILIES.index(family) + 1) % 3]
        try:
            check_pair(arms, index, rec["n"], hashes[family], hashes[other])
        except ValueError as err:
            raise ValueError(f"{key} {err}") from err
        if index == 0:
            first = arms
        elif index == 1:
            check_twins(first, arms)
        calls += sum(row["applications"] for row in arms.values())
        # Finish auditing the entire stream when a regular limit is reached.
        # A failed setting never contributes ratios or returns success.
        failures[setting] += sum(
            s["flag"] == "limit" for row in arms.values() for s in row["solves"]
        )
        metric = "single_s" if index < 2 else "four_s"
        for name in ARMS[:-1]:
            ratio = arms["signed"][metric] / arms[name][metric]
            costs[setting, metric, name].append(ratio)
    seconds = json.loads(next(stream))["calibration_seconds"]
    require(
        0 < seconds <= 900 and not stream.read().strip(), "incomplete or extra records"
    )
    print("applications", calls, "calibration seconds", seconds)
    for setting, count in failures.items():
        print("setting", setting, "solve limits", count)
    for key, ratios in costs.items():
        if failures[key[0]]:
            continue
        print(
            *key,
            "signed/reference min median max",
            min(ratios),
            median(ratios),
            max(ratios),
        )

    if sum(failures.values()):
        raise SystemExit(
            f"{sum(failures.values())} failed solves at the application limit"
        )


def smoke(path):
    """Check a small native build and require rejection of corrupted records."""
    from copy import deepcopy

    from guard import block, bridge
    from scipy.sparse import csr_matrix

    lib = bridge(path)
    a = np.eye(4)
    a[2, 1], a[3, :2] = 0.11, 0.09
    family = [np.array([1.0, x, y, 10.0]) for y in (0.0, 2.0) for x in (1.0, -1.0)]
    hashes = [hashlib.sha256(b).hexdigest() for b in family]
    rng = np.random.default_rng(4)
    pairs = []
    for index in range(3):
        rows = block(lib, csr_matrix(a), (0.01, 10.0), family, family[::-1], index, rng)
        arms = {row["name"]: row for row in rows}
        check_pair(arms, index, 4, hashes, hashes[::-1])
        pairs.append(arms)
    check_twins(*pairs[:2])
    for field, bad in (
        ("applications", 0),
        ("single_s", 0),
        ("probe_sha256", hashes[2:]),
        ("L_added", 100),
    ):
        altered = deepcopy(pairs[0])
        altered["signed"][field] = bad
        try:
            check_pair(altered, 0, 4, hashes, hashes[::-1])
        except ValueError:
            continue
        raise AssertionError(field)
    # Reject a premature limit flag.
    diag = pairs[0]["signed"]["diagnostics"][0]
    solve = deepcopy(pairs[0]["signed"]["solves"][0])
    solve["flag"] = "limit"
    try:
        check_solve(solve, diag)
    except ValueError:
        pass
    else:
        raise AssertionError("premature limit")
    print("guard ledger check passed")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        report(sys.stdin)
    elif len(sys.argv) == 3 and sys.argv[1] == "--check":
        smoke(sys.argv[2])
    else:
        raise SystemExit("check_guard.py [--check path/to/guard.so]")
