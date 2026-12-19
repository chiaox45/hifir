###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Offline paired accounting. Never treat exchange events as independent matrices."""

import argparse
import json
from pathlib import Path

import numpy as np
from replay import STEPS, parity, probes, require, sample, scores, sha, stream

RULES = ("force", "retain", "actual", "wrong", "absolute", "ones", "blind", "magnitude")
CONTROLS = ("retain", "wrong", "absolute", "ones", "blind", "magnitude")


def read(path):
    info, default, off, trace, scan, *changes = map(
        json.loads, (path / "records.jsonl").read_text().splitlines()
    )
    targets = [r["target"] for r in [default, off, trace, scan, *changes]]
    require(int((path / "complete").read_text()) == len(targets), "partial run")
    require(parity(off) == parity(trace) == parity(scan), "parity")
    require(
        targets == [-3, -2, -1, 0, *sample(info["seed"], len(scan["pool"]))], "sample"
    )
    with np.load(path / "input.npz") as saved:
        d = probes(info["seed"], info["n"])
        require(np.array_equal(saved["d"], d), "probe recipe")
        require(
            info["hashes"]
            == list(
                map(
                    sha,
                    [
                        saved["ptr"],
                        saved["idx"],
                        saved["val"],
                        saved["field"],
                        *d,
                        *saved["extra"],
                    ],
                )
            ),
            "input identity",
        )
    require(scan["sample"] == targets[4:], "unexpected target sequence")
    for row in (default, off, trace, scan, *changes):
        require(
            len(row["solutions"]) == (3 if info["side"] is None else 2), "missing solve"
        )
        for sol in row["solutions"]:
            require(
                0 < sol["calls"] <= 96
                and sol["flag"] in {"ok", "limit", "breakdown", "nonfinite"},
                "invalid outcome",
            )
            if sol["flag"] != "nonfinite":
                require(
                    sol["calls"] == len(sol["curve"])
                    and (sol["curve"][-1] <= 1e-10) == (sol["flag"] == "ok"),
                    "solve ledger",
                )
            if sol["flag"] == "limit":
                require(sol["calls"] == 96, "premature limit")
    for row in changes:
        event = scan["pool"][row["target"] - 1]
        require(
            row["event"] == event and row["scores"] == scores(event),
            "prediction inputs",
        )
    return info, scan, changes


def charge(s):
    return s["calls"] if s["flag"] == "ok" else 97


def opportunities(scan, changes):
    """Both random loads. The separate physical load never enters prediction."""
    for row in changes:
        for j, pred in enumerate(row["scores"]):
            a, b = scan["solutions"][j], row["solutions"][j]
            delta = {}
            for k in STEPS:
                if min(len(a["curve"]), len(b["curve"])) >= k:
                    delta[k] = a["curve"][k - 1] ** 2 - b["curve"][k - 1] ** 2
                    z = b["diag"][str(k)]
                    require(
                        abs(delta[k] - z["delta"]) < 1e-14
                        and abs(delta[k] - delta[1] - z["lead_change"]) < 1e-14,
                        "delta",
                    )
            yield {
                "delta": delta,
                "savings": charge(a) - charge(b),
                "stock_failed": a["flag"] != "ok",
                "failed": b["flag"] != "ok",
                "scores": pred,
                "take": dict(
                    force=True, retain=False, **{r: x > 0 for r, x in pred.items()}
                ),
                "nnz": row["data"]["factor"][0]["nnz"],
            }


def average(values):
    return float(np.mean(values)) if values else None


def summarize(scan, changes):
    items = list(opportunities(scan, changes))
    stock = scan["data"]["factor"][0]["nnz"]
    common = [x for x in items if 4 in x["delta"]]
    rules = {}
    for name in RULES:

        def take(x, name=name):
            return x["take"][name]

        swaps = [x for x in items if take(x)]
        meaningful = [x for x in common if abs(x["delta"][4]) > 1e-10]
        rules[name] = {
            "swaps": len(swaps),
            "ties": sum(x["scores"].get(name) == 0 for x in items),
            "delta4": average([x["delta"][4] * take(x) for x in common]),
            "calls_saved": average([x["savings"] * take(x) for x in items]),
            "failures": sum(
                x["failed"] if take(x) else x["stock_failed"] for x in items
            ),
            "added_failures": sum(x["failed"] and not x["stock_failed"] for x in swaps),
            "nnz": average([x["nnz"] if take(x) else stock for x in items]),
            "positive_selected": sum(take(x) and x["delta"][4] > 0 for x in common),
            "negative_selected": sum(take(x) and x["delta"][4] < 0 for x in common),
            "correct": sum(take(x) == (x["delta"][4] > 0) for x in meaningful),
            "meaningful": len(meaningful),
        }
    steps = {}
    for k in STEPS:
        available = [x["delta"] for x in items if k in x["delta"]]
        steps[k] = {
            "paired": len(available),
            "missing": len(items) - len(available),
            "delta": average([d[k] for d in available]),
            "lead_change": average([d[k] - d[1] for d in available]),
        }
    disagreements = {
        a + "/" + b: sum(x["take"][a] != x["take"][b] for x in items)
        for i, a in enumerate(RULES)
        for b in RULES[i + 1 :]
    }
    levels = sum(a["committed"] > 0 for a in scan["data"]["attempt"])
    return {
        "events": len(changes),
        "levels": levels,
        "opportunities": len(items),
        "steps": steps,
        "rules": rules,
        "disagreements": disagreements,
        "coverage": bool(
            levels >= 2 and len(changes) == 8 and len(common) >= 0.8 * len(items)
        ),
    }


def panel(rows, seed):
    """Resample whole matrices, then minimize over controls within each draw."""
    if (
        len(rows) != 8
        or not all(r["coverage"] for r in rows)
        or sum(r["disagreements"]["actual/wrong"] > 0 for r in rows) < 6
    ):
        return {"status": "insufficient coverage"}
    matrix = np.array(
        [
            [
                [r["rules"]["actual"][key] - r["rules"][c][key] for c in CONTROLS]
                for key in ("delta4", "calls_saved")
            ]
            for r in rows
        ]
    )
    gap = matrix.mean(axis=0).min(axis=1)
    draws = stream(seed).choice(8, (10000, 8), replace=True)
    lower = np.percentile(matrix[draws].mean(axis=1).min(axis=2), 5, axis=0)
    loo = [
        np.delete(matrix, i, axis=0).mean(axis=0).min(axis=1).tolist() for i in range(8)
    ]
    storage = sum(r["rules"]["actual"]["nnz"] for r in rows) / sum(
        r["rules"]["retain"]["nnz"] for r in rows
    )
    regressions = sum(r["rules"]["actual"]["added_failures"] for r in rows)
    distinct = all(
        any(
            r["rules"]["actual"]["swaps"] != r["rules"][c]["swaps"]
            or r["disagreements"].get("actual/" + c, 0) > 0
            for r in rows
        )
        for c in CONTROLS
    )
    passed = (
        distinct
        and not regressions
        and storage <= 1.01
        and (gap >= [1e-6, 0.25]).all()
        and (lower > 0).all()
    )
    return {
        "status": "thresholds met" if passed else "retain",
        "distinct": distinct,
        "minimum": gap.tolist(),
        "fifth_percentile": lower.tolist(),
        "leave_one_out": loo,
        "nnz_ratio": storage,
        "added_failures": regressions,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+")
    parser.add_argument("--bootstrap-seed", type=int)
    args = parser.parse_args()
    rows = []
    inputs = set()
    kinds = set()
    for path in args.paths:
        info, scan, changes = read(path)
        identity = tuple(info["hashes"][:3])
        require(identity not in inputs, "duplicate matrix")
        inputs.add(identity)
        kinds.add((info["side"] is None, info.get("mantissa", 52)))
        require(len(kinds) == 1, "panels must be reported separately")
        rows.append(summarize(scan, changes))
        print(json.dumps(dict(case=path.name, **rows[-1]), allow_nan=False))
    if args.bootstrap_seed is not None:
        print(json.dumps(panel(rows, args.bootstrap_seed), allow_nan=False))
