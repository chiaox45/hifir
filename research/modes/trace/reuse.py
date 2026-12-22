# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconstruct archived full-pressure B only, using stored cycle endpoints."""

import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

sys.path.insert(0, "research/order")
sys.path.insert(0, "research/stokes")
import assemble

root = Path("phase-v")
ref = root / "analysis/final"


def records(key):
    return list(csv.DictReader((ref / "tables" / (key + ".csv")).open()))


def key(r):
    return int(r["N"]), int(r["d"]), str(r["load"]), r["order"]


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def matches(r):
    return (
        r["arm"] == "B" and int(r["N"]) in (72, 150) and int(r["d"]) in (1, 1000, 10000)
    )


trajectories = {
    key(r): r
    for r in map(json.loads, (ref / "tables/trajectory.jsonl").open())
    if matches(r)
}
cycles = records("cycles")
matrix = {key(r): r for r in records("matrix") if matches(r)}
manifest = {
    row.split()[1]: row.split()[0]
    for row in (root / "analysis/RESULTS").read_text().splitlines()
}
rows = []
for n in (72, 150):
    for d in (1, 1000, 10000):
        ops = assemble.operators(n, d)
        M = ops[7]
        weights = np.asarray(M.sum(axis=0)).ravel().astype(np.longdouble)
        cut = 2 * (2 * n - 1) ** 2

        def center(v, cut=cut, weights=weights):
            t = v.astype(np.longdouble)
            t[cut:] -= weights @ t[cut:] / weights.sum()
            return t

        def fields(v, Kv, cut=cut, M=M):
            return np.array([v[:cut] @ (Kv @ v[:cut]), v[cut:] @ (M @ v[cut:])])

        factors = {}
        for load in ("smooth", "14601", "14602"):
            name = f"{n}-{d}-{load}"
            path = root / name
            A, b, tags, _, _ = assemble.system(
                ops,
                "smooth" if load == "smooth" else "discrete",
                pin=None,
                seed=19 if load == "smooth" else int(load),
            )
            for fn, vs in [
                ("ptr.i64", A.indptr.astype("<i8")),
                ("col.i32", A.indices.astype("<i4")),
                ("val.f64", A.data),
                ("field.u8", tags),
                ("rhs.f64", b),
            ]:
                assert vs.tobytes() == (path / fn).read_bytes(), (name, fn)
            Kv = A[:cut, :cut]
            target = center(np.load(ref / (name + ".first.npy")))
            for order, suffix in [("AMD", "stock"), ("AUTO", "auto")]:
                k = (n, d, load, order)
                r = matrix[k]
                folder = root / (name + "." + suffix + ".BC")
                hashes = {
                    f.name: manifest[str(f.relative_to(root))]
                    for f in folder.glob("l[0-9]*")
                }
                assert hashes and factors.setdefault(order, hashes) == hashes
                est = []
                true = []
                branch = []
                with (folder / "log").open() as log:
                    for line in log:
                        if line.startswith("solve "):
                            break
                        if line.startswith("estimate "):
                            est.append(float(line.split()[2]))
                        if line.startswith("true "):
                            true.append(line.split()[1:])
                        if line.startswith("pre "):
                            branch.append(line.split()[4])
                assert "/".join(branch) == r["branch"]
                assert est == trajectories[k]["estimate"] and len(est) == int(
                    r["steps"]
                )
                records_b = [a for a in cycles if matches(a) and key(a) == k]
                for (step, calls, driver), s in zip(true, records_b, strict=True):
                    assert (
                        step == s["step"]
                        and calls == s["calls"]
                        and float(driver) == float(s["driver"])
                    )
                    cp = folder / ("base" + step + ".f64")
                    x = np.fromfile(cp, "<f8")
                    rho = norm(b - A @ x) / norm(b)
                    u, p = np.sqrt(fields(center(x) - target, Kv) / fields(target, Kv))
                    np.testing.assert_allclose(
                        [rho, u, p],
                        [float(s[a]) for a in ("rho", "u", "p")],
                        rtol=1e-11,
                        atol=1e-16,
                    )
                assert sha(cp) == r["solution_sha256"] == sha(folder / "solution.f64")
                assert (rho <= 1e-9 and u <= 1e-3 and p <= 1e-3) == (
                    r["joint"] == "True"
                )
                rows.append(
                    {
                        **{
                            a: r[a]
                            for a in [
                                "N",
                                "d",
                                "load",
                                "order",
                                "branch",
                                "steps",
                                "calls",
                                "full",
                                "u",
                                "p",
                                "joint",
                                "slots",
                                "bytes",
                                "solution_sha256",
                            ]
                        },
                        "checkpoints": len(true),
                        "case": name,
                        "folder": folder.name,
                        "ref": name + ".first.npy",
                        "factor_digest": hashlib.sha256(
                            json.dumps(hashes, sort_keys=True).encode()
                        ).hexdigest(),
                    }
                )
        print(n, d, len(rows), flush=True)
assert len(rows) == len(matrix) == len(trajectories) == 36
with open("reuse.csv", "w") as f:
    w = csv.DictWriter(f, rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(
    "totals",
    len(rows),
    sum(int(r["steps"]) for r in rows),
    sum(r["checkpoints"] for r in rows),
    sum(r["joint"] == "True" for r in rows),
)
