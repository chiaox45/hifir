# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check the correction against a direct dense inverse with ordered coordinates."""

import numpy as np
from patch import coefficients

rng = np.random.default_rng(280)
ids = np.array([8, 1, 6])
m = 10 * np.eye(12) + rng.normal(size=(12, 12))
g = np.linalg.inv(m)
d = rng.normal(size=(3, 3))
for direction in (1, 0, -1):
    z, _ = coefficients(g[:, ids], ids, direction * d)
    changed = m.copy()
    changed[np.ix_(ids, ids)] += direction * d
    np.testing.assert_allclose(
        g - z @ g[ids], np.linalg.inv(changed), rtol=1e-12, atol=1e-15
    )

# A change with arbitrary output rows only selects the input coordinates.
v = rng.normal(size=(12, 3))
w = g @ v
z, _ = coefficients(w, ids, np.eye(len(ids)))
changed = m.copy()
changed[:, ids] += v
np.testing.assert_allclose(
    g - z @ g[ids], np.linalg.inv(changed), rtol=1e-12, atol=1e-15
)
