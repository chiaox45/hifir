# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check the geometry, direct quotient reference and synthetic scaling control."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from control import direct, errors, export, history, matched
from numpy.linalg import norm
from scipy import sparse
from spaces import angles, images, smallest


def geometry(n, stagger):
    ops, K, M, A, b, tags = matched(n, stagger)
    nodes, _, cells, fixed, area, _, _, Mp, _ = ops
    xy = nodes[cells[:, :3]]
    l2 = np.sum((xy - np.roll(xy, -1, axis=1)) ** 2, axis=2)
    quality = (l2.sum(axis=1) / (8 * area)).max()
    assert quality < 1.05 and len(b) == 2 * (2 * n - 1) ** 2 + (n + 1) ** 2
    x, y = nodes[~fixed].T
    v = np.sin(np.pi * x) * np.sin(np.pi * y)
    rayleigh = v @ (K @ v) / (v @ (M @ v))
    assert abs(rayleigh / (2 * np.pi**2) - 1) < 0.002
    p = (tags == 4).astype(float)
    assert norm(A @ p) < 1e-13 and norm(A.T @ p) < 1e-13 and p @ b == 0
    if n == 6:
        with np.testing.assert_raises(ValueError):
            images(A, p[:, None], 1e-12)
        for mat, gauge in ((K, None), (A, p)):
            vals, vecs, error = smallest(mat, 5, gauge)
            exact = np.sort(np.linalg.svdvals(mat.toarray()))
            if gauge is not None:
                assert exact[0] < 1e-13 and exact[1] > 1e-10
                exact = exact[1:]
            np.testing.assert_allclose(abs(vals), exact[:5], rtol=1e-9)
            assert max(error) < 1e-8
            Q, _ = images(mat, vecs, 1e-12)
            assert max(angles(Q, vecs)) < 1e-6
            with np.testing.assert_raises(ValueError):
                images(mat, np.column_stack((vecs, vecs[:, 0])), 1e-12)
    primary = direct(A, b, 2 * len(x))
    other = direct(A, b, len(b) - 1)
    for metric in errors(K, Mp, other, primary).values():
        assert metric["rel"] < 1e-10
    rho = max(norm(A @ z - b) / norm(b) for z in (primary, other))
    delta = primary - other
    delta[p > 0] -= (Mp @ delta[p > 0]).sum() / Mp.sum()
    assert rho < 1e-11 and norm(delta) < 1e-9
    return {
        "n": n,
        "stagger": stagger,
        "quality": quality,
        "rayleigh": rayleigh,
        "rho": rho,
        "centered_difference": norm(delta),
    }


def calibration(probe, root):
    """Seeded sparse synthetic graph. No PDE factors or outcomes."""
    rng = np.random.default_rng(184)
    n = 512
    L = sparse.random(n, n, density=0.008, rng=rng, format="csr")
    A = (L + L.T + sparse.eye(n, format="csr") * 6).tocsr()
    b = rng.standard_normal(n)
    images = np.vstack([b, rng.standard_normal(n)])
    case = root / "input"
    export(case, A, b, np.full(n, 5), images)
    log = root / "log"
    with log.open("w") as out, (root / "audit").open("w") as err:
        subprocess.run(
            [probe, case, "trace", "stock"],
            cwd=root,
            stdout=out,
            stderr=err,
            check=True,
        )

    def read(name):
        return np.fromfile(root / (name + ".f64"), "<f8")

    ag = read("ag0")
    for j in range(2):
        np.testing.assert_allclose(read(f"ag{j}"), A @ read(f"g{j}"), atol=1e-14)
    traces = []
    for c in (1.0, 2.0, 1.3):
        k = len(list(root.glob(f"{c:f}-*.f64")))
        steps = [read(f"{c:f}-{j}") for j in range(1, k + 1)]
        traces.append([norm(b - A @ z) / norm(b) for z in steps])
        if c == 1:
            np.testing.assert_array_equal(steps[-1], read("solution"))
            z0 = read("g0") * ((ag @ b) / (ag @ ag))
            np.testing.assert_allclose(z0, steps[0], atol=1e-13)
    assert len(traces[0]) > 1
    raw = history(root, A, b, sparse.eye(n), None, np.ones(n))
    np.testing.assert_array_equal([r["rho"] for r in raw], traces[0])
    np.testing.assert_allclose(traces, np.tile(traces[0], (3, 1)), atol=1e-13, rtol=0.0)
    return {
        "steps": len(traces[0]),
        "rho": traces,
        "drift": np.max(np.abs(np.diff(traces, axis=0))),
        "defect": [norm(b - c * ag) / norm(b) for c in (1.0, 2.0, 1.3)],
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path(sys.argv[2]).resolve()
    root.mkdir()
    for n in (6, 12, 24):
        for flag in (False, True):
            print(json.dumps(geometry(n, flag)), flush=True)
    print(json.dumps(calibration(Path(sys.argv[1]).resolve(), root)))
