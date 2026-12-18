###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Single-threaded fixed-factor load experiment. See README.md."""

import hashlib
import json
import resource
import sys
from statistics import median
from time import perf_counter

import numpy as np
from projection import controls, factor, gmres
from scipy.sparse import diags, kronsum

SIDE = 48
PAIRS = 16
FLOOR = 1e-12


def loads(seed):
    """Keep sign twins together. Mixture components lie in opposite halves."""
    rng = np.random.default_rng(seed)
    for family in ("patch", "mixture", "dense"):
        for pair in range(PAIRS):
            data = np.zeros((SIDE, SIDE))
            if family == "dense":
                data[:] = abs(rng.normal(size=data.shape))
            else:
                rows = (
                    [rng.integers(SIDE - 4)]
                    if family == "patch"
                    else [rng.integers(16), rng.integers(28, SIDE - 4)]
                )
                for i in rows:
                    j = rng.integers(SIDE - 4)
                    data[i : i + 5, j : j + 5] = rng.uniform(0.25, 1, (5, 5))
            b = data.ravel() / np.linalg.norm(data)
            twin = b * rng.choice([-1.0, 1.0], size=b.size)
            if not np.array_equal(abs(twin), b) or abs(b @ twin) >= 1 - 1e-12:
                raise AssertionError("degenerate pair")
            for sign, rhs in enumerate((b, twin)):
                yield (
                    {
                        "family": family,
                        "pair": pair,
                        "sign": sign,
                        "sha256": hashlib.sha256(rhs).hexdigest(),
                    },
                    rhs,
                )


def features(curve):
    """Use just the first two computed relative residuals."""
    a, b = np.log10(np.maximum(curve[:2], FLOOR))
    d = b - a
    return np.array([a, a * a, d, d * d])


def fit(x, y):
    """Standardized ridge with an unpenalized intercept."""
    mean, sd = x.mean(0), x.std(0)
    sd[sd == 0] = 1
    u = (x - mean) / sd
    intercept = y.mean()
    slope = np.linalg.solve(u.T @ u + np.eye(x.shape[1]), u.T @ (y - intercept))

    def predict(v):
        return intercept + ((v - mean) / sd) @ slope

    return predict, float(intercept)


def timed(a, g, b, arms, rng):
    """Time full solves including decisions. Keep the application ledger."""
    results = {name: [] for name in arms}
    for rep in range(5):
        for order, name in enumerate(rng.permutation(list(arms))):
            restart, choose = arms[name]
            start_calls = g.calls
            start = perf_counter()
            out = gmres(a, g, b, restart, choose)
            elapsed = perf_counter() - start
            calls = g.calls - start_calls
            if calls != len(out["curve"]):
                raise AssertionError("uncharged application")
            results[name].append(
                dict(rep=rep, order=order, seconds=elapsed, calls=calls, **out)
            )
    return results


def seconds(row, arm):
    return median(run["seconds"] for run in row["runs"][arm])


def calibrate(train):
    """Fit on timed prefix records, separate from six-step diagnostics."""
    if any(len(r["runs"]["3"][0]["curve"]) < 2 for r in train):
        raise RuntimeError("training prefix unavailable")
    x = np.array([features(r["runs"]["3"][0]["curve"]) for r in train])
    y = np.array([seconds(r, "3") - seconds(r, "8") for r in train])
    predict, intercept = fit(x, y)

    def policy(blind):
        def choose(curve):
            score = predict(features(curve))
            return 3 if (intercept if blind else score) < 0 else 8

        return choose

    return policy(False), policy(True), intercept


def forecast(train, test):
    """Stratified pair bootstrap conditional on fitted predictors."""
    if any(len(r["trace"]["curve"]) < 2 for r in train + test):
        return {k: {"status": "short"} for k in ("step3", "step6")}
    x = np.array([features(r["trace"]["curve"]) for r in train + test])
    n = len(train)
    rng = np.random.default_rng(13804)
    draws = (
        rng.integers(PAIRS, size=(2000, 3, PAIRS)) + np.arange(3)[None, :, None] * PAIRS
    )
    scores = {}
    for k, previous in [(3, 2), (6, 3)]:
        name = f"step{k}"
        curves = [r["trace"]["curve"] for r in train + test]
        if any(
            len(c) < k or r["trace"]["flag"] == "breakdown" and len(c) == k
            for c, r in zip(curves, train + test)
        ):
            scores[name] = {"status": "short"}
            continue
        y = np.array(
            [
                np.log10(max(c[k - 1], FLOOR) / max(c[previous - 1], FLOOR))
                for c in curves
            ]
        )
        floor = sum(c[k - 1] <= FLOOR for c in curves[n:])
        errors = []
        for width in (2, 4):
            model, _ = fit(x[:n, :width], y[:n])
            prediction = model(x[n:, :width])
            errors.append(abs(y[n:] - prediction))
            for row, value in zip(test, prediction):
                row[f"{name}_pred_{width}"] = float(value)
        first, second = errors
        diff = (first - second).reshape(-1, 2).mean(1)
        ci = np.quantile(diff[draws].mean((1, 2)), [0.025, 0.975])
        gain = 1 - second.mean() / first.mean() if first.mean() else 0.0
        status = (
            "inconclusive"
            if floor > len(test) * 0.1
            else ("pass" if gain >= 0.1 and ci[0] > 0 else "miss")
        )
        scores[name] = {
            "status": status,
            "floor": floor,
            "mae1": first.mean(),
            "mae2": second.mean(),
            "gain": gain,
            "delta_ci": ci.tolist(),
        }
    return scores


def experiment(path, a, drop):
    """Share one factor between all loads, policies and diagnostics."""
    start = perf_counter()
    with factor(path, a, drop) as (g, stats, params):
        setup = perf_counter() - start
        fixed = {"3": (3, None), "8": (8, None)}
        rng = np.random.default_rng(13803)
        warm = np.ones(a.shape[0])
        for m in (3, 8):
            gmres(a, g, warm, m)
        warm_calls = g.calls
        train, test = [], []
        for meta, b in loads(13801):
            train.append(dict(**meta, runs=timed(a, g, b, fixed, rng)))
        start = perf_counter()
        aware, blind, intercept = calibrate(train)
        fit_s = perf_counter() - start
        calibration = fit_s + sum(
            run["seconds"]
            for row in train
            for runs in row["runs"].values()
            for run in runs
        )
        arms = dict(fixed, aware=(8, aware), blind=(8, blind))
        for meta, b in loads(13802):
            test.append(dict(**meta, runs=timed(a, g, b, arms, rng)))
        if len({r["sha256"] for r in train + test}) != len(train + test):
            raise AssertionError("duplicate load")
        summary = {}
        for arm in arms:
            runs = [run for row in test for run in row["runs"][arm]]
            steady = sum(seconds(row, arm) for row in test)
            summary[arm] = {
                "steady": steady,
                "batch": setup + steady + (calibration if arm not in fixed else 0),
                "failures": sum(run["flag"] != "converged" for run in runs),
                "short": sum(run["restart"] == 3 for run in runs),
                "calls": sum(run["calls"] for run in runs),
                "worst": max(run["curve"][-1] for run in runs),
            }
        solver_calls = sum(
            run["calls"]
            for row in train + test
            for runs in row["runs"].values()
            for run in runs
        )
        if warm_calls + solver_calls != g.calls:
            raise AssertionError("solver ledger")
        diagnostic_calls = 0
        for seed, rows in [(13801, train), (13802, test)]:
            for (meta, b), row in zip(loads(seed), rows, strict=True):
                if row["sha256"] != meta["sha256"]:
                    raise AssertionError("load changed")
                trace = gmres(a, g, b, 3, diagnostic=True)
                diagnostic_calls += len(trace["curve"])
                row["trace"] = trace
                c = trace["curve"]
                row["gain2"] = c[0] ** 2 - c[1] ** 2 if len(c) >= 2 else None
                timed_curve = row["runs"]["3"][0]["curve"]
                np.testing.assert_allclose(
                    c[: len(timed_curve)], timed_curve[: len(c)], rtol=1e-8, atol=1e-13
                )
        if warm_calls + solver_calls + diagnostic_calls != g.calls:
            raise AssertionError("diagnostic ledger")
        scores = forecast(train, test)
        return {
            "stats": stats,
            "params": params,
            "setup": setup,
            "calibration": calibration,
            "fit_s": fit_s,
            "intercept": intercept,
            "warm_calls": warm_calls,
            "solver_calls": solver_calls,
            "diagnostic_calls": diagnostic_calls,
            "observed_calls": g.calls,
            "summary": summary,
            "scores": scores,
            "train": train,
            "test": test,
        }


if __name__ == "__main__":
    limit = resource.getrlimit(resource.RLIMIT_AS)[0]
    if limit < 0 or limit > 2**31 or 8 * SIDE**4 > 48 * 2**20:
        sys.exit("Set the address-space limit and check the dense input bound")
    checks = controls()
    line = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(SIDE, SIDE))
    matrix = kronsum(line, line, format="csr")
    matrix.sort_indices()
    runs = [experiment(sys.argv[1], matrix, tau) for tau in (None, 0.01)]
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    json.dump(
        {"controls": checks, "runs": runs, "peak_kib": peak},
        sys.stdout,
        allow_nan=False,
    )
