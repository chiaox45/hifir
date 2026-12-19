# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check polynomial patch in element order with degree-two midpoint quadrature."""

import numpy as np


def element_patch(nodes, cells, fixed, dtype):
    """Recompute geometry from physical coordinates and avoid assembled matrices."""
    x, y = nodes.astype(dtype).T
    a, b, c = cells[:, :3].T
    dx, dy = x[b] - x[a], y[b] - y[a]
    ex, ey = x[c] - x[a], y[c] - y[a]
    det = dx * ey - dy * ex
    grad = (
        np.stack(
            (
                np.column_stack((dy - ey, ex - dx)),
                np.column_stack((ey, -ex)),
                np.column_stack((-dy, dx)),
            ),
            axis=1,
        )
        / det[:, None, None]
    )
    velocity = np.column_stack((x * x, -2 * x * y))[cells]
    # A constant translation drops out of every gradient.
    velocity -= velocity[:, :1, :].copy()
    momentum = np.zeros_like(nodes, dtype=dtype)
    divergence = np.zeros(len(nodes), dtype=dtype)
    for j in range(3):
        lam = np.full(3, 0.5, dtype=dtype)
        lam[j] = 0
        shape = np.r_[lam * (2 * lam - 1), 4 * lam * np.roll(lam, -1)]
        derivative = np.concatenate(
            (
                grad * (4 * lam - 1)[None, :, None],
                4
                * (
                    grad * np.roll(lam, -1)[None, :, None]
                    + np.roll(grad, -1, axis=1) * lam[None, :, None]
                ),
            ),
            axis=1,
        )
        jac = velocity.transpose(0, 2, 1) @ derivative
        p = ((x[cells[:, :3]] + y[cells[:, :3]]) @ lam) - 1
        stress = jac - p[:, None, None] * np.eye(2, dtype=dtype)
        local = derivative @ stress.transpose(0, 2, 1) - shape[:, None] * [-1, 1]
        np.add.at(momentum, cells, local * (det / 6)[:, None, None])
        div = jac[:, 0, 0] + jac[:, 1, 1]
        np.add.at(divergence, cells[:, :3], (div * det / 6)[:, None] * lam)
    return [float(abs(momentum[~fixed]).max()), float(abs(divergence).max())]
