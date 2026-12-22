# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Pin numerical variability from development before exposing the scalar case."""

import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from panel import eps, errors, save, square

root = Path(sys.argv[1])
raw = {}
for f in sorted(root.glob("*-scalar/meta.json")):
    n = int(f.parent.name.split("-")[0])
    _, K, _, _, _, _ = square(n, "warp" in f.parent.name)
    meta = json.loads(f.read_text())
    b = np.fromfile(f.parent / "case/rhs.f64", "<f8")
    data = np.load(f.parent / "data.npz")
    target = data["target"]
    # Direct G applied to normalized b. The exact first GMRES update is the solution.
    gb = data["direct"][:, -1]
    tb = K @ gb
    x = gb * ((b @ tb) / (tb @ tb))
    for order in ("stock", "auto"):
        m = json.loads((f.parent / (order + ".json")).read_text())
        assert m["repeat_delta"] == 0
        raw[f.parent.name + order] = {
            "rho": [
                m["repeat_delta"],
                m["scale_delta"],
                meta["reference"],
                norm(b - K @ x) / norm(b),
            ],
            "energy": [
                m["repeat_delta"],
                m["scale_field"],
                errors(K, None, x, target)["h1"]["rel"],
            ],
            "action": [
                m["repeat_delta"],
                m["scale_defect"],
                *meta["floor"],
                *[
                    meta["scalar"][k]["AX"]
                    for k in ["smooth", "random", "osc", "oracle"]
                ],
            ],
            "steps": [0],
        }
assert len(raw) == 8
limits = {
    k: max(100 * eps if k != "steps" else 0, 10 * max(max(v[k]) for v in raw.values()))
    for k in ("rho", "energy", "action", "steps")
}
print(limits)
save(Path(sys.argv[2]), {"limits": limits, "observations": raw})
