###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconcile recorded work and recompute batch comparisons from pilot JSON."""

import json
import sys
from collections import Counter
from statistics import median

import numpy as np


def report(run):
    """Reject missing observations and mismatched costs before comparing arms."""
    rows = run["test"]
    train = run["train"]
    if len(rows) != 96 or len(train) != 96:
        raise ValueError("incomplete split")
    charged = 0
    calibration = run["fit_s"]
    times = []
    counts = Counter()
    for split, records in (("train", train), ("test", rows)):
        for row in records:
            arms = ("3", "8") if split == "train" else ("3", "8", "aware", "blind")
            durations = []
            work = {}
            for name in arms:
                trials = row["runs"][name]
                if len(trials) != 5:
                    raise ValueError("missing repeat")
                for t in trials:
                    if t["flag"] != "converged" or t["curve"][-1] > 1e-10:
                        raise ValueError("solve failed")
                    if len(t["curve"]) != t["calls"] or min(t["curve"][:-1]) <= 1e-10:
                        raise ValueError("incorrect stopping point")
                    fixed = row["runs"][str(t["restart"])][0]
                    np.testing.assert_allclose(
                        t["curve"], fixed["curve"], rtol=1e-9, atol=1e-13
                    )
                    charged += t["calls"]
                    if split == "train":
                        calibration += t["seconds"]
                durations.append(median(t["seconds"] for t in trials))
                work[name] = trials[0]["calls"]
            if split == "test":
                times.append(durations)
                counts[work["3"], work["8"]] += 1
    diagnostic = sum(len(r["trace"]["curve"]) for r in rows + train)
    if (
        charged != run["solver_calls"]
        or diagnostic != run["diagnostic_calls"]
        or charged + diagnostic + run["warm_calls"] != run["observed_calls"]
    ):
        raise ValueError("application mismatch")
    np.testing.assert_allclose(calibration, run["calibration"], rtol=1e-12)
    total = np.sum(times, axis=0) + run["setup"] + [0, 0, calibration, calibration]
    np.testing.assert_allclose(
        total, [run["summary"][a]["batch"] for a in arms], rtol=1e-12
    )
    print(
        "drop",
        run["params"][0],
        "charged",
        charged,
        "diagnostic",
        diagnostic,
        "pairs of counts",
        counts,
    )
    print("batch seconds", dict(zip(arms, total.tolist())))
    print("sum of faster fixed medians", np.min(np.array(times)[:, :2], axis=1).sum())
    for k, p in [(3, 2), (6, 3)]:
        key = f"step{k}"
        score = run["scores"][key]
        if score["status"] == "short":
            print(key, "short diagnostic")
            continue
        error = []
        for row in rows:
            curve = np.log10(np.maximum(row["trace"]["curve"], 1e-12))
            error.append(
                [
                    abs(curve[k - 1] - curve[p - 1] - row[f"{key}_pred_{w}"])
                    for w in (2, 4)
                ]
            )
        np.testing.assert_allclose(
            np.mean(error, axis=0), [score["mae1"], score["mae2"]], rtol=1e-12
        )
        print(key, score)


if __name__ == "__main__":
    for run in json.load(sys.stdin)["runs"]:
        report(run)
