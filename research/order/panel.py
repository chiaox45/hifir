# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Prepare and audit one nine-arm, smooth square development panel."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stokes"))
import reference
from choices import equal, original, plans, require
from verify import lines, parity, sha, sparse_equal, verify


def prepare(case, n, d, work):
    trace = work / "1.trace"
    m = int(lines(trace, "pre")[0][-1])
    values = plans(case, n, d, trace, m, work)
    if d == 1:
        equal(values[6]["selected"], values[9]["selected"])
    return values


def relabel(case, ordered):
    a = original(case)
    pi = np.random.default_rng(14603).permutation(a.shape[0])
    inv = np.argsort(pi)
    sparse_equal(a, original(ordered)[inv][:, inv])
    for name, dt in (("rhs.f64", "<f8"), ("field.u8", "u1")):
        equal(np.fromfile(case / name, dt), np.fromfile(ordered / name, dt)[inv])
    with np.load(case / "map.npz") as c, np.load(ordered / "map.npz") as other:
        ids = other["ids"].copy()
        ids[ids >= 0] = pi[ids[ids >= 0]]
        equal(c["ids"], ids)
        for key in c.files:
            if key != "ids":
                equal(c[key], other[key])
    return pi


def evaluate(case, n, d, work, arm):
    order = case.with_name(case.name + "-order")
    current = order if arm == 2 else case
    off = work / f"{arm}.off"
    trace = work / f"{arm}.trace"
    pi = relabel(case, order) if arm == 2 else np.arange(original(case).shape[0])
    hashes = parity(off, trace)
    if arm in (1, 2):
        parity(current.with_name(current.name + ".off"), off, legacy=True)
    selected = None
    if arm >= 4:
        selected = json.loads((work / "plans.json").read_text())[str(arm)]["selected"]
    audit = verify(current, trace, pi, arm, selected)
    x = np.fromfile(off / "solution.f64", "<f8")
    canonical = work / f"{arm}.canonical"
    x[np.argsort(pi)].tofile(canonical)
    args = argparse.Namespace(
        n=n,
        denominator=d,
        out=case,
        solution=canonical,
        load="smooth",
        su2=None,
        poisson=False,
        pin=0,
        order=None,
        seed=19,
    )
    report = reference.run(args)
    for key in ("reference", "alternate"):
        r = report[key]
        require(r["rho"] <= 1e-9 and r["rho_extended"] <= 1e-10, "reference")
    require(
        report["reference"]["omitted"]
        <= 1e-9 * np.linalg.norm(np.fromfile(case / "rhs.f64", "<f8")),
        "omitted",
    )
    require(max(report["gauge"].values()) <= 1e-6, "gauge")
    steps, calls, rho = lines(off, "true")[-1]
    success = lines(off, "solve")[0][0] == "1"
    require(
        success == (float(rho) <= 1e-9) and (success or int(steps) == 300), "solve exit"
    )
    passed = bool(success and report["trial"]["rho"] <= 1e-9)
    accurate = bool(max(report["vs_reference"].values()) <= 1e-3)
    row = dict(
        arm=arm,
        steps=int(steps),
        calls=int(calls),
        solver=float(rho),
        passed=passed,
        accurate=accurate,
        solution=sha(canonical),
        report=report,
        factors=hashes,
        **audit,
    )
    base = row if arm == 1 else json.loads((work / "1.json").read_text())
    row["within"] = all(100 * row[k] <= 105 * base[k] for k in ("bytes", "slots"))
    if arm >= 4:
        for axis in "pq":
            equal(
                row["attempts"][0]["hashes"][axis][:2],
                base["attempts"][0]["hashes"][axis][:2],
            )
    if arm == 9 and d == 1:
        parity(work / "6.off", off)
        equal(lines(work / "6.trace", "pre"), lines(trace, "pre"))
        require(
            row["attempts"] == json.loads((work / "6.json").read_text())["attempts"],
            "unity",
        )
    return row


def decision(roots):
    table = []
    passed = True
    for d, path in zip((1, 1000, 10000), roots, strict=True):
        plans_by_arm = json.loads((path / "plans.json").read_text())
        mesh = set(plans_by_arm["9"]["selected"])
        earlier = {}
        for arm in range(1, 10):
            row = json.loads((path / f"{arm}.json").read_text())
            order = tuple(
                tuple(a["hashes"][axis][2] for axis in "pq") for a in row["attempts"]
            )
            same = earlier.setdefault(order, arm)
            overlap = (
                None
                if arm < 4
                else len(mesh.intersection(plans_by_arm[str(arm)]["selected"]))
            )
            table.append(
                dict(
                    d=d,
                    arm=arm,
                    order_group=same,
                    overlap=overlap,
                    csr=row["report"]["trial"]["rho"],
                    **row["report"]["vs_reference"],
                    **{
                        k: row[k]
                        for k in (
                            "steps",
                            "calls",
                            "passed",
                            "accurate",
                            "within",
                            "slots",
                            "bytes",
                            "rank",
                        )
                    },
                )
            )
            if d == 10000 and arm in (4, 5, 6):
                passed &= overlap != len(mesh)
            if arm == 9:
                passed &= row["within"] and row["passed"] and row["accurate"]
    return {"development_gate": passed, "table": table}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--case", type=Path)
    parser.add_argument("--n", type=int)
    parser.add_argument("--d", type=int)
    parser.add_argument("--arm", type=int, choices=range(1, 10))
    args = parser.parse_args()
    if args.case is None:
        result = decision([args.root / str(d) for d in (1, 1000, 10000)])
    elif args.arm:
        result = evaluate(args.case, args.n, args.d, args.root, args.arm)
    else:
        result = prepare(args.case, args.n, args.d, args.root)
    print(json.dumps(result, allow_nan=False))
