# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Reconstruct the scalar decision directly from CSR, actions and saved iterates."""

import json
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import spsolve


def score(path):
    case = path / "case"
    out = path / "stock"

    def vec(key, base=out):
        return np.fromfile(base / key, dtype="<f8").astype(np.longdouble)

    b = vec("rhs.f64", case)
    A = csr_matrix(
        (
            vec("val.f64", case),
            np.fromfile(case / "col.i32", "<i4"),
            np.fromfile(case / "ptr.i64", "<i8"),
        )
    )

    # Different sparse ordering and extended-precision residual correction.
    def solve(f):
        return spsolve(
            A.astype(float), f.astype(float), permc_spec="MMD_AT_PLUS_A"
        ).astype(np.longdouble)

    ref = solve(b)
    ref += solve(b - A @ ref)
    u, a, s, x, y = vec("arms.f64", case).reshape(5, -1)
    assert norm(A @ x - u) < 1e-12 and norm(A @ y - a) < 1e-12

    def energy(v):
        return np.sqrt(v @ (A @ v))

    result = {}
    effects = {}
    for arm in "BRSC":
        tb = A @ vec(arm + "b")
        if arm != "B":
            left = vec(arm + "left")
            right = {"R": u, "S": s, "C": a}[arm]
            effects[arm] = (A @ left) * (right @ b) / norm(b)
            assert norm(tb / norm(b) - A @ vec("Bb") / norm(b) - effects[arm]) < 5e-13
        r1 = norm(b - tb * ((tb @ b) / (tb @ tb))) / norm(b)
        saved = []
        for j in range(1, len(list(out.glob(arm + "-*.f64"))) + 1):
            z = vec(f"{arm}-{j}.f64")
            saved.append(
                [float(norm(b - A @ z) / norm(b)), float(energy(z - ref) / energy(ref))]
            )
        assert abs(r1 - saved[0][0]) < 5e-13
        assert saved[-1][0] <= 1e-9 and saved[-1][1] <= 1e-3
        result[arm] = {"turn": float(r1), "history": saved}
    r = effects["R"]
    c = effects["C"]
    result.update(
        excitation=float(abs(u @ b) / norm(b)),
        action_cos=float((r @ c) / (norm(r) * norm(c))),
        rel_action_diff=float(norm(r - c) / norm(r)),
        ref_rho=float(norm(b - A @ ref) / norm(b)),
        gains={j: 1 - result["R"]["turn"] / result[j]["turn"] for j in "BSC"},
    )
    return result


if __name__ == "__main__":
    print(json.dumps(score(Path(sys.argv[1])), indent=2))
