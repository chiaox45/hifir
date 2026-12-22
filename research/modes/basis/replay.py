# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Independent primary rescore from saved CSR, iterates and factor actions."""

import json
import sys
from pathlib import Path
from statistics import median

import numpy as np
from scipy.sparse import csr_matrix

if not __debug__:
    raise RuntimeError("Python assertions required")
d = Path(sys.argv[1])
root = d / "150-10000-A"


def vec(f, dtype="<f8"):
    return np.fromfile(f, dtype)


def length(x):
    return float(np.sqrt((x.astype(np.longdouble) ** 2).sum()))


stock = Path("phase-v/150-10000-smooth")
A = csr_matrix(
    tuple(
        vec(stock / a, t)
        for a, t in [("val.f64", "<f8"), ("col.i32", "<i4"), ("ptr.i64", "<i8")]
    )
)
b = vec(stock / "rhs.f64")
pairs = vec(d / "fixed/150-R.i32", "<i4").reshape(-1, 2)
qs = []
for sign in vec(d / "fixed/150-pair.i8", "i1").reshape(4, -1):
    v = np.zeros_like(b)
    v[pairs] = sign[:, None] * float.fromhex("0x1.6a09e667f3bcdp-1")
    q = A @ v
    qs.append(q / np.linalg.norm(q))
assert np.allclose(qs, vec(root / "probes").reshape(12, -1)[:4], atol=1e-14, rtol=1e-12)
results = {}
for a in ("B", "R", "S", "Rc", "Sc"):
    w = root / (
        "B-stock-cal"
        if a == "B"
        else a[0] + "-stock-" + ("nat" if len(a) == 1 else "common")
    )
    if not (w / "complete").exists():
        continue
    x = vec(
        stock.parent / (stock.name + ".stock.BC") / "base30.f64"
        if a == "B"
        else w / f"{a[0]}0-30.x"
    )
    rho = np.linalg.norm(b - A @ x) / np.linalg.norm(b)
    tau = []
    for j, q in enumerate(qs):
        y = (A @ vec(w / f"{a[0]}{j}.g")).astype(np.longdouble)
        tau.append(length(q - y * ((y @ q) / (y @ y))) if y @ y else 1.0)
    slots = 0
    for line in (w / "log").open():
        if line.startswith("stored "):
            i, n, m, _ = map(int, line.split()[1:])
            slots += m + sum(len(vec(w / f"l{i}{z}val")) for z in "LUEF")
    slots += (n - m) ** 2
    results[a] = {
        "rho": rho,
        "ext": length(b - A @ x.astype(np.longdouble)) / length(b),
        "turn": median(tau),
        "tau": tau,
        "slots": slots,
    }
if all(k in results for k in "BRS"):
    b, r, s = (results[k] for k in "BRS")
    target = 0.8 * min(b["rho"], s["rho"])
    results["verdict"] = {
        "hurdle": target,
        "history": bool(r["rho"] <= target),
        "margin": r["rho"] - target,
        "turnGap": r["turn"] - s["turn"],
        "slotRatio": max(r["slots"], s["slots"]) / min(r["slots"], s["slots"]),
    }
print(json.dumps(results, indent=2))
