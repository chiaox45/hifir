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


def execute(name, binary, mode, case="", code=0, boundary=None):
    args = [binary, "2", "8", "35", "thin", mode, "8"]
    if boundary:
        args.extend([case, boundary[0], str(boundary[1])])
    elif case:
        args.append(case)
    host = os.uname().nodename
    require(host == os.environ["EXPECTED_HOST"], "wrong fixture host")
    headroom = free_bytes()
    print(json.dumps(dict(before=name, host=host, utc=time.time(), headroom=headroom,
                          cpus=sorted(os.sched_getaffinity(0)))), flush=True)
    require(headroom > CAP + 8 * GIB, "insufficient prelaunch headroom")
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
        if record["old_capacity"]:
            _, _, size, width, _ = record["arrays"][0]
            require(record["overlap_bytes"] == (record["old_capacity"] + size) * width,
                    "old plus replacement")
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
    synthetic = base in ("auto", "star")
    case = base if synthetic else ""
    fields = ("fill", "s", "rank", "calls", "it", "flag", "residual")
    for label, binary, mode, suffix in (
            ("plain", plain, "stock", case), ("stock", guarded, "stock", case),
            ("full", guarded, "trace", case), ("keys", guarded, "trace", case + "-keys" if case else "keys"),
            ("bytes", guarded, "trace", case + "-bytes" if case else "bytes")):
        if base == "star" and label not in ("plain", "stock"):
            continue
        name = base + "-" + label
        ledger = execute(name, binary, mode, suffix)
        _, attempts, groups, result = read(name + ".jsonl", mode)
        core = [{k: r[k] for k in ("attempt", "level", "pivot", "retry", "incoming",
                                    "pre", "planned", "eligible", "accepted", "diagonal",
                                    "inverse", "committed", "swaps")} for r in attempts]
        perms = select(ledger, "permutations")
        require(len(perms) == sum(not a["retry"] for a in attempts), "permutations")
        solution, = select(ledger, "solution")
        require(len(solution["x"]) == core[0]["incoming"] and
                [len(p["pivots"]) for p in perms] ==
                [a["committed"] for a in core if not a["retry"]], "solution and pivots")
        comparison = (core, perms, solution, [result[k] for k in fields])
        if label == "plain":
            reference = comparison
            continue
        require(comparison == reference, "stock parity " + name)
        check_allocations(ledger, base)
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
        require([r["entered"] for r in ledger if r.get("entered") in ("counterpart", "U", "L")] ==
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


def check_allocations(log, family):
    phases = [r for r in log if "phase" in r]

    def by_phase(name):
        return [r for r in phases if r["phase"] == name]

    commits = select(log, "commit")
    require(len(by_phase("maps")) == len(commits), "map checks")
    for row, commit in zip(by_phase("maps"), commits):
        require(row["arrays"][0][:4] == ["survivors", 2, commit["remaining"], 8]
                and row["attempt"] == commit["attempt"], "replacement IDs")
    for r in by_phase("schur"):
        c, = [c for c in commits if c["attempt"] == r["attempt"]]
        require(r["arrays"][-1][:4] == ["accumulator", 1, c["remaining"], 16],
                "promoted accumulator")
    for phase in ("dense", "extract", "backup"):
        row, = [r for r in by_phase(phase) if r["attempt"] == commits[-1]["attempt"]]
        arrays = {label: (c, n, w) for label, c, n, w, _ in row["arrays"]}
        require(arrays["backup"] == (1, commits[-1]["remaining"]**2, 8) and
                arrays["lapack"] == (1, 256*2**20, 1), "pending QR")
    work, = by_phase("geqp3")
    require(work["increment"] >= 256*2**20, "workspace floor")
    if family == "star":
        for side in "UL":
            # The discarded ordinary attempt may also run out of reserved slots.
            # Reconstruct the capacity chain separately for each new factor.
            capacities = {}
            for row in by_phase("grow_" + side):
                attempt = row["attempt"]
                old = capacities.get(attempt, row["z"] * 5)
                new = row["arrays"][0][2]
                require(row[side + "_capacity"] == row["old_capacity"] == old < new
                        and row["arrays"][0][3] == 8, "growth capacity")
                capacities[attempt] = new
            split, = by_phase("split")
            require(split["pivot"] and split["attempt"] == 1 and 1 in capacities and
                    split[side + "_capacity"] == capacities[1], "pivot growth")


def boundary(binary, case, phase, attempt):
    """Inject equality before the guarded operation, keeping RLIMIT_AS fixed."""
    name = f"deny-{case}-{phase}-{attempt}"
    rows = execute(name, binary, "stock", case, 75, (phase, attempt))
    r = rows[-1]
    require((r["phase"], r["attempt"], r["verdict"]) == (phase, attempt, "address"),
            "wrong boundary")
    require(r["vm"] + r["slack"] + r["increment"] == r["cap"] < CAP, "equality")
    require(not any(x.get("entered") == phase and x["attempt"] == attempt
                    for x in rows), "entered denied operation")
    require(len(Path(name + ".jsonl").read_text().splitlines()) == 1, "unexpected solve")
    costs = {}
    for key, count, _, _, rounded in r["arrays"]:
        costs[key] = costs.get(key, 0) + count * rounded
    if phase == "schur":
        require(costs["numeric"] == 8192 and costs["accumulator"] == 4096 and
                r["increment"] == 12288, "Schur counterexample")
    elif phase == "maps":
        require(costs["survivors"] == 2*PAGE and
                all(c["attempt"] < attempt for c in select(rows, "commit")), "early commit")
        if attempt == 2:
            require(not any(x.get("phase") == "schur" and x["attempt"] == 2
                            for x in rows), "expected reset without Schur")
    elif phase in ("dense", "extract", "backup"):
        require(costs["lapack"] == 256*2**20 and costs["backup"] > 0, "backup")
        if phase != "backup":
            dense = sum(costs.get(k, 0) for k in ("dense", "backup", "lapack", "qr_vectors"))
            extraction = sum(costs[k] for k in ("E", "F", "offsets"))
            require(max(dense, extraction) < r["increment"] == dense + extraction,
                    "separate forecasts must fit")
    else:
        require(phase in ("grow_U", "grow_L") and r["pivot"] and
                r["old_capacity"] == 5 * r["z"] < r["arrays"][0][2], "sparse replacement")


if __name__ == "__main__":
    plain, guarded = map(os.path.abspath, sys.argv[1:])
    os.environ.update(OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
                      OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for case, reason in (("overflow", "overflow"), ("retry", "address"),
                         ("inherit", "address"), ("dense", "dense_limit")):
        refusal(guarded, case, reason)
    for case in ("thin", "auto", "star"):
        parity(case, plain, guarded)
    for case, schur, terminal in (("thin", 0, 0), ("auto", 1, 2)):
        for phase in ("schur", "maps"):
            boundary(guarded, case, phase, schur)
        for phase in ("dense", "extract", "backup"):
            boundary(guarded, case, phase, terminal)
    boundary(guarded, "auto", "maps", 2)
    for phase in ("grow_U", "grow_L"):
        boundary(guarded, "star", phase, 1)
    print(json.dumps({"status": "PASS"}))
