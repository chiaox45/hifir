# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Small matched P2 and full-pressure controls for the isolated order replay."""

import sys
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "stokes"))
import assemble


def matched(n, stagger=False, source=None):
    """Optionally alternate strip widths 5h/4 and 3h/4, preserving topology."""
    grid, scale, nodes, edges, cells, fixed = (
        assemble.mesh(n, 1) if source is None else source
    )
    if stagger:
        grid = grid * 4
        grid[:, 0] += n * ((grid[:, 0] // (4 * n)) % 2)
        scale *= 4
        xy = grid / scale
        nodes = np.vstack((xy, xy[edges].mean(axis=1)))
    ops = assemble.operators(n, 1, (grid, scale, nodes, edges, cells, fixed))
    A, b, tags, ids, _ = assemble.system(ops, "smooth", pin=None)
    K = ops[5][~fixed][:, ~fixed]
    m = K.shape[0]
    for i in (0, m):
        if (K != A[i : i + m, i : i + m]).nnz or not np.array_equal(
            ids[i // m * len(nodes) : (i // m + 1) * len(nodes)][~fixed],
            i + np.arange(m),
        ):
            raise ValueError("velocity restriction")
    # Integral of P2 nodal shape products in the order 0,1,2,01,12,20.
    stencil = np.array(
        [
            [6, -1, -1, 0, -4, 0],
            [-1, 6, -1, 0, 0, -4],
            [-1, -1, 6, -4, 0, 0],
            [0, 0, -4, 32, 16, 16],
            [-4, 0, 0, 16, 32, 16],
            [0, -4, 0, 16, 16, 32],
        ]
    )
    mass = assemble.scatter(
        cells, cells, ops[4][:, None, None] * stencil / 180, ops[5].shape
    )
    return ops, K, mass[~fixed][:, ~fixed], A, b, tags


def direct(A, rhs, omit=None):
    """Lift a direct solve, omitting one pressure only in the reference."""
    keep = (
        np.arange(A.shape[0]) != omit if omit is not None else np.ones(A.shape[0], bool)
    )
    lu = splu(A[keep][:, keep].tocsc())
    x = np.zeros_like(rhs)
    x[keep] = lu.solve(rhs[keep])
    for _ in range(2):
        r = rhs - A @ x.astype(np.longdouble)
        x[keep] += lu.solve(r[keep].astype(float))
    return x


def export(path, A, b, tags, images, history=True):
    """Use rows of images.f64 for input residuals, one vector per row."""
    A = sparse.csr_matrix(A, copy=True)
    A.sort_indices()
    if (
        images.ndim != 2
        or images.shape[1] != A.shape[0]
        or not np.isfinite(images).all()
    ):
        raise ValueError("probe layout")
    path.mkdir()
    for name, values, dtype in [
        ("ptr.i64", A.indptr, "<i8"),
        ("col.i32", A.indices, "<i4"),
        ("val.f64", A.data, "<f8"),
        ("rhs.f64", b, "<f8"),
        ("field.u8", tags, "u1"),
        ("images.f64", images, "<f8"),
    ]:
        values.astype(dtype).tofile(path / name)
    if history:
        (path / "history").touch()


def errors(K, Mp, x, target):
    """Relative physical errors, with absolute errors when the target is zero."""
    m = K.shape[0]
    components = 1 if Mp is None else 2

    def energy(v):
        u = v[: components * m].reshape(components, m)
        return np.sqrt(np.sum(u.T * (K @ u.T)))

    def pressure(v):
        p = v[2 * m :]
        q = p - (Mp @ p).sum() / Mp.sum()
        return np.sqrt(q @ (Mp @ q))

    def measure(metric):
        scale = metric(target)
        residual = metric(x - target)
        return {"abs": residual, "rel": residual / scale if scale > 0 else None}

    result = {"h1": measure(energy)}
    if Mp is not None:
        result["pressure"] = measure(pressure)
    return result


def history(path, A, b, K, Mp, target, c=1.0):
    """Recompute true residual and fields from the saved diagnostic iterates."""
    rows = []
    for j in range(1, 1 + len(list(path.glob(f"{c:f}-*.f64")))):
        x = np.fromfile(path / f"{c:f}-{j}.f64", "<f8")
        if not np.isfinite(x).all() or x.shape != b.shape:
            raise ValueError("bad iterate")
        if c == 1.0 and (path / f"base{j}.f64").exists():
            np.testing.assert_array_equal(x, np.fromfile(path / f"base{j}.f64", "<f8"))
        rho = np.linalg.norm(b - A @ x) / np.linalg.norm(b)
        rows.append({"step": j, "rho": rho, **errors(K, Mp, x, target)})
    if not rows:
        raise ValueError("missing trajectory")
    if c == 1.0:
        np.testing.assert_array_equal(x, np.fromfile(path / "solution.f64", "<f8"))
    return rows
