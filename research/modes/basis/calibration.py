# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
import hashlib
import json
from pathlib import Path

import numpy as np
from basis import base, original, read, sha
from numpy.linalg import norm

root = Path("150-10000-A")
stock = base / "150-10000-smooth.stock.BC"
A = original(root)
b = read(root / "b0")
q = read(root / "probes").reshape(12, -1)


def digest(p):
    h = hashlib.sha256()
    with (p / "log").open("rb") as f:
        for l in f:
            if l.startswith((b"event ", b"attempt ", b"terminal ", b"pre ")):
                h.update(l)
    return h.hexdigest()


checks = {}
for mode in ["cal", "calid"]:
    path = root / ("B-stock-" + mode)
    assert (path / "complete").exists()
    assert digest(stock) == digest(path)
    keys = [
        f.name
        for f in stock.iterdir()
        if f.name[0] in "al" and f.name[1].isdigit() or f.name in ("rows", "cols")
    ]
    assert all(sha(path / f) == sha(stock / f) for f in keys)
    assert sha(stock / "base30.f64") == sha(path / "B0-30.x")
    for arm in "BRS":
        x = read(path / f"{arm}0-30.x")
        rho = norm(b - A @ x) / norm(b)
        tau = []
        for j, z in enumerate(q[:4]):
            y = A @ read(path / f"{arm}{j}.g")
            tau.append(norm(z - y * ((z @ y) / (y @ y))) if y @ y else 1.0)
        if mode == "cal" and arm == "B":
            ref = np.array(tau)
        dr = abs(rho - 0.8512888796690363)
        dt = max(abs(ref - tau))
        checks[mode + arm] = {
            "rho": rho,
            "tau": tau,
            "deltaR": dr,
            "deltaT": dt,
            "ok": bool(dr <= 1e-7 and dt <= 1e-8),
            "files": len(keys),
        }
print(checks)
Path("calibration.json").write_text(json.dumps(checks, indent=2))
