# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Read the specified SU2 QuickStart triangulation without distributing data."""

import hashlib
from io import StringIO

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def read(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != (
        "9094b51c2628d3bb4c865d774b2308dbb59a213ad19c007cfcd7d57e7aaeebeb"
    ):
        raise ValueError("unexpected SU2 mesh")
    stream = StringIO(raw.decode("ascii"))

    def read_key(name):
        key, value = stream.readline().split("=")
        if key.strip() != name:
            raise ValueError(name)
        return value.strip()

    def rows(count, columns, dtype=int):
        return np.array([stream.readline().split() for _ in range(count)], dtype=dtype).reshape(
            count, columns
        )

    if read_key("NDIME") != "2":
        raise ValueError("dimension")
    t = rows(int(read_key("NELEM")), 5)
    p = rows(int(read_key("NPOIN")), 3, float)
    if not (np.all(t[:, 0] == 5) and np.array_equal(p[:, 2], np.arange(len(p)))):
        raise ValueError("connectivity")
    tags = {}
    for _ in range(int(read_key("NMARK"))):
        key = read_key("MARKER_TAG")
        e = rows(int(read_key("MARKER_ELEMS")), 3)
        if not np.all(e[:, 0] == 3):
            raise ValueError("boundary")
        tags[key] = e[:, 1:]
    return p[:, :2], t[:, 1:4], tags


def topology(xy, tri, tags):
    pair = np.sort(np.stack((tri, np.roll(tri, -1, axis=1)), axis=2), axis=2)
    edges, ids, count = np.unique(
        pair.reshape(-1, 2), axis=0, return_inverse=True, return_counts=True
    )
    boundary = np.sort(np.vstack(list(tags.values())), axis=1)
    graph = csr_matrix((np.ones(len(edges)), tuple(edges.T)), shape=(len(xy), len(xy)))
    if (
        count.max() > 2
        or len(xy) - len(edges) + len(tri) != 0
        or not np.array_equal(edges[count == 1], np.unique(boundary, axis=0))
        or len(boundary) != np.sum(count == 1)
        or connected_components(graph, directed=False, return_labels=False) != 1
    ):
        raise ValueError("invalid annulus")
    cells = np.column_stack((tri, len(xy) + ids.reshape(-1, 3)))
    nodes = np.vstack((xy, xy[edges].mean(axis=1)))
    fixed = np.zeros(len(nodes), bool)
    fixed[boundary.ravel()] = True
    fixed[len(xy) :] = count == 1
    return nodes, edges, cells, fixed


def det(xy, tri):
    a, b, c = xy[tri].transpose(1, 0, 2)
    return (b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (b[:, 1] - a[:, 1]) * (c[:, 0] - a[:, 0])


def distort(xy, tri, fixed, d):
    """Move disjoint interior stars toward their first area-zero crossing."""
    if d not in (1, 10, 10000):
        raise ValueError("unsupported distortion")
    area = det(xy, tri)
    if area.min() <= 0:
        raise ValueError("orientation")
    if d == 1:
        return xy
    stars = [[] for _ in xy]
    for j, t in enumerate(tri):
        for i in t:
            stars[i].append(j)
    taken = fixed.copy()
    moved = xy.copy()
    for i in range(len(xy)):
        if taken[i]:
            continue
        js = stars[i]
        ring = tri[js]
        taken[ring] = True
        # A unit x translation changes twice-area by the opposite y difference.
        slope = (xy[ring[:, [1, 2, 0]], 1] - xy[ring[:, [2, 0, 1]], 1])[ring == i]
        step = 1 / np.max(-slope / area[js])
        moved[i, 0] += (1 - 1 / d) * step
    if np.min(det(moved, tri) / area) < 0.999 / d:
        raise ValueError("invalid distortion")
    return moved


def airfoil(path, refine, d):
    xy, tri, tags = read(path)
    nodes, edges, cells, fixed = topology(xy, tri, tags)
    if refine:
        a, b, c, ab, bc, ca = cells.T
        tri = np.vstack(
            [np.column_stack(t) for t in [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]]
        )
        mid = {tuple(pair): len(xy) + i for i, pair in enumerate(edges)}
        for name, boundary in tags.items():
            tags[name] = np.array(
                [
                    pair
                    for a, b in boundary
                    for m in [mid[tuple(sorted((a, b)))]]
                    for pair in [(a, m), (m, b)]
                ]
            )
        xy = nodes
        nodes, edges, cells, fixed = topology(xy, tri, tags)
    xy = distort(xy, tri, fixed, d)
    nodes = np.vstack((xy, xy[edges].mean(axis=1)))
    return (xy, 1, nodes, edges, cells, fixed), tags
