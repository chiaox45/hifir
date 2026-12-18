# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Run only tiny synthetic and nodal fixtures, with an external study lock."""

import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

from check import contrast, read, require

GIB = 1 << 30
CAP = 2 * GIB
PAGE = os.sysconf("SC_PAGE_SIZE")


def free_bytes():
    """Minimum headroom over the host and all cgroup v2 ancestors."""
    host = Path("/proc/meminfo").read_text().split("MemAvailable:")[1]
    available = int(host.split()[0]) * 1024
    root = Path("/sys/fs/cgroup")
    group = Path("/proc/self/cgroup").read_text().strip()
    require(group.startswith("0::/"), "cgroup v2 required")
    path = root / group[4:]
    while path != root:
        limit = (path / "memory.max").read_text().strip()
        if limit != "max":
            used = int((path / "memory.current").read_text())
            available = min(available, int(limit) - used)
        path = path.parent
    return available


def limits():
    resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))


def execute(name, binary, mode, case="", code=0):
    args = [binary, "2", "8", "35", "thin", mode, "8"]
    if case:
        args.append(case)
    require(free_bytes() > CAP + 8 * GIB, "insufficient prelaunch headroom")
    start = time.monotonic()
    with open(name + ".jsonl", "xb") as out, open(name + ".ledger", "xb") as err:
        with subprocess.Popen(args, stdout=out, stderr=err, preexec_fn=limits) as child:
            try:
                while child.poll() is None:
                    require(time.monotonic() - start < 30, "timeout")
                    require(free_bytes() > 8 * GIB, "memory pressure")
                    try:
                        child.wait(timeout=0.1)
                    except subprocess.TimeoutExpired:
                        pass
            finally:
                if child.poll() is None:
                    child.kill()
                    child.wait()
    print(json.dumps(dict(name=name, args=args, code=child.returncode,
                          cap=CAP, elapsed=time.monotonic() - start)), flush=True)
    require(child.returncode == code, name)
    ledger = list(map(json.loads, Path(name + ".ledger").read_text().splitlines()))
    for record in ledger:
        if "phase" not in record:
            continue
        if record["verdict"] == "overflow":
            require(record["increment"] == 2**64 - 1, "overflow sentinel")
            continue
        total = 0
        for _, copies, length, width, rounded in record["arrays"]:
            require(rounded == (length * width + PAGE - 1) // PAGE * PAGE, "round")
            total += copies * rounded
        require(total == record["increment"], "sum")
        demand = total + record["vm"] + record["slack"]
        if record["verdict"] == "allow":
            require(demand < record["cap"] <= CAP, "address")
            require(demand + 8 * GIB < record["headroom"], "headroom")
        if record["phase"] == "entry":
            raw = sum(c * n * w for key, c, n, w, _ in record["arrays"]
                      if key in {"counterpart", "LU", "node", "links"})
            require(raw == record["z"] * (412 if record["pivot"] else 132), "LU")
    return ledger


def select(ledger, event):
    return [r for r in ledger if r.get("event") == event]


def parity(base, plain, guarded):
    synthetic = base == "auto"
    case = "auto" if synthetic else ""
    fields = ("fill", "s", "rank", "calls", "it", "flag", "residual")
    for label, binary, mode, suffix in (
            ("plain", plain, "stock", case), ("stock", guarded, "stock", case),
            ("full", guarded, "trace", case), ("keys", guarded, "trace", case + "-keys" if case else "keys"),
            ("bytes", guarded, "trace", case + "-bytes" if case else "bytes")):
        name = base + "-" + label
        ledger = execute(name, binary, mode, suffix)
        _, attempts, groups, result = read(name + ".jsonl", mode)
        core = [{k: r[k] for k in ("attempt", "level", "pivot", "retry", "incoming",
                                    "pre", "planned", "eligible", "accepted", "diagonal",
                                    "inverse", "committed", "swaps")} for r in attempts]
        perms = select(ledger, "permutations")
        require(len(perms) == sum(not a["retry"] for a in attempts), "permutations")
        comparison = (core, perms, [result[k] for k in fields])
        if label == "plain":
            reference = comparison
            continue
        require(comparison == reference, "stock parity " + name)
        counts = select(ledger, "counts")
        require(len(counts) == len(core), "count records")
        for a, b in zip(core, counts):
            require(all(a[k] == b[k] for k in ("attempt", "level", "pre", "planned",
                        "eligible", "accepted", "diagonal", "inverse", "swaps")), "live counts")
        commits = select(ledger, "commit")
        require([r["committed"] for r in commits] ==
                [r["committed"] for r in core if not r["retry"]], "progress")
        require(all(r["committed"] is None for r in core if r["retry"]), "discard")
        require(sum(r["committed"] for r in commits) + result["s"] == core[0]["incoming"], "size")
        if synthetic:
            require([(a["level"], a["pivot"], a["retry"]) for a in core] ==
                    [(1, 0, 1), (1, 1, 0), (2, 1, 0)], "inherited pivot")
        if mode == "trace":
            sides = [[r[k] for k in ("both", "ties", "empty", "amplifying_marked", "mismatched", "lower_only", "upper_only")]
                     for r in attempts]
            for row in attempts:
                contrast(row, groups)
            if label == "full":
                full = sides
                require(not select(ledger, "overflow"), "unexpected truncation")
            else:
                require(sides == full, "lost side counts")
                overflow, = select(ledger, "overflow")
                require(overflow["reason"] == label and not groups, "detail limit")
                omitted = sum(r["eligible"] for r in attempts[overflow["attempt"]:])
                require(all(r["omitted_total"] == omitted - overflow["position"]
                            for r in attempts), "omitted events")


def refusal(binary, case, reason):
    ledger = execute("deny-" + case, binary, "stock", case, 75)
    denied = ledger[-1]
    require(denied["verdict"] == reason, "wrong refusal")
    require(len(Path("deny-" + case + ".jsonl").read_text().splitlines()) <= 1,
            "unexpected solve")
    if reason == "address":
        require(denied["phase"] == "entry" and denied["pivot"] == 1, "wrong kernel")
        require(denied["cap"] == denied["vm"] + denied["increment"] + denied["slack"],
                "boundary must refuse equality")
        k = 1 if case == "retry" else 2
        require(denied["attempt"] == k and denied["retry"] == (k == 1), "origin")
        require([r["entered"] for r in ledger if "entered" in r] ==
                ["counterpart", "U", "L"] * k, "entered a denied allocation")
        require(len(select(ledger, "counts")) == k, "missing pre-reset counts")
        require(len(select(ledger, "commit")) == k - 1, "invented commit")
        if k == 2:
            first, = select(ledger, "commit")
            require(first["committed"] == 130 and first["remaining"] == denied["n"] == 81,
                    "wrong inherited input")
        discard, = select(ledger, "discard")
        require(discard["committed"] is None, "invented progress")
    if reason == "dense_limit":
        require(denied["phase"] == "dense" and select(ledger, "commit")[-1]["committed"] == 0,
                "lost actual zero before QR")


if __name__ == "__main__":
    plain, guarded = map(os.path.abspath, sys.argv[1:])
    os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
                      OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for case, reason in (("overflow", "overflow"), ("retry", "address"),
                         ("inherit", "address"), ("dense", "dense_limit")):
        refusal(guarded, case, reason)
    for case in ("thin", "auto"):
        parity(case, plain, guarded)
    print(json.dumps({"status": "PASS"}))
