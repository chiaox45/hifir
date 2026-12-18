# This file is part of the HIFIR library.
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Run the Linux CPU grid in independent processes and summarize paired times."""

import csv
import itertools
import json
import os
import random
import resource
import statistics
import subprocess
import sys

ARMS = ["stock", "first", "geo", "uniform", "degree"]


def cases():
    """Generate paired blocks with repeatable within-block order."""
    rng = random.Random(823)
    for method, shape in itertools.product(["p1", "fd", "patch"], ["strip", "corner"]):
        yield "relabel", 16, method, shape, 0, "geo"
    for d in (32, 64, 96):
        for method, shape in itertools.product(["p1", "fd", "patch"],
                                               ["regular", "strip", "corner"]):
            if shape == "regular" and method == "patch":
                continue
            for block in range(5):
                arms = ARMS.copy()
                rng.shuffle(arms)
                for arm in arms:
                    yield "base", d, method, shape, 300 + block, arm
    for method, shape in itertools.product(["p1", "fd"], ["strip", "corner"]):
        for arm in ARMS:
            yield "deep", 96, method, shape, 300, arm


def check(r):
    """Reconcile attempts and dimensions against the saved terminal sets."""
    level, n = 1, r["n"]
    for a in r["attempts"]:
        assert (a["level"], a["n"]) == (level, n)
        assert a["planned"] == (0 if level > 1 and r["arm"] == "first" else len(r["rows"]))
        assert n >= a["pre"] >= a["eligible"]
        assert a["accepted"] + a["diagonal"] + a["inverse"] == a["eligible"]
        if a["retry"]:
            assert not a["committed"]
        else:
            level += 1
            n -= a["committed"]
    assert n == r["s"] and r["levels"] == level - 1 + r["qrcp"]
    assert 16 * n * n <= 64 << 20
    for side in ("rows", "cols"):
        terminal = set(r["terminal_" + side])
        assert len(terminal) == n
        if r["arm"] != "first" or level == 2:
            assert terminal.issuperset(r[side])


def run(binary):
    """One GiB address-space limit, with a separate matrix cap in the driver."""
    resource.setrlimit(resource.RLIMIT_AS, (1 << 30, 1 << 30))
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    for mode, d, method, shape, seed, arm in cases():
        cmd = [binary, str(d), method, shape, arm, str(seed), mode]
        p = subprocess.run(cmd, text=True, capture_output=True, check=False)
        key = dict(mode=mode, d=d, method=method, shape=shape, seed=seed,
                   arm=arm, exit=p.returncode)
        if p.returncode:
            print(json.dumps(dict(key, error=p.stderr, stdout=p.stdout)), flush=True)
            raise SystemExit(cmd)
        row = dict(key, **json.loads(p.stdout))
        print(json.dumps(row, separators=(",", ":")), flush=True)
        check(row)


def success(r):
    return r["flag"] == 0 and r["it"] <= 300 and (
        r["residual"] is not None and r["residual"] <= 1e-8)


def summarize(path):
    """Report within-block ratios per case without pooling grids or masks."""
    groups = {}
    with open(path) as f:
        for spec in cases():
            r = json.loads(next(f))
            fields = ("mode", "d", "method", "shape", "seed", "arm")
            assert tuple(r[k] for k in fields) == spec
            check(r)
            if r["mode"] == "base":
                groups.setdefault(spec[:4], {}).setdefault(r["seed"], {})[r["arm"]] = r
        assert not f.read()
    writer = csv.writer(sys.stdout)
    writer.writerow(["d", "method", "shape", "held", "arm", "successes",
                     "median_s", "median_total_ms", "median_geo_over_arm",
                     "wins", "losses", "median_reuse_ratio"])
    for (_, d, method, shape), blocks in groups.items():
        for arm in ARMS:
            pairs = [(b["geo"], b[arm]) for b in blocks.values()]
            for g, a in pairs:
                if arm != "stock":
                    assert len(g["rows"]) == len(a["rows"])
            ratios = [g["total"] / a["total"] for g, a in pairs]
            reuse = [(g["total"] + 7*g["solve"]) / (a["total"] + 7*a["solve"])
                     for g, a in pairs]
            writer.writerow([d, method, shape, len(pairs[0][0]["rows"]), arm,
                             sum(success(a) for _, a in pairs),
                             statistics.median(a["s"] for _, a in pairs),
                             statistics.median(a["total"] for _, a in pairs)*1000,
                             statistics.median(ratios), sum(x <= .9 for x in ratios),
                             sum(x >= 1.1 for x in ratios), statistics.median(reuse)])


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in {"run", "summary"}:
        raise SystemExit("run.py run BINARY | run.py summary JSONL")
    (run if sys.argv[1] == "run" else summarize)(sys.argv[2])
