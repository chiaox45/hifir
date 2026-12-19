# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Checked Schur actions in ordered, scaled coordinates and original units."""

import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.sparse import csc_matrix, csr_matrix, eye, tril, triu
from scipy.sparse.linalg import splu, spsolve_triangular

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order"))
from choices import equal, require, scaled
from verify import lines, sparse, sparse_equal


def ratio(x, y):
    return norm(x) / max(norm(y), 1e-300)


def check_columns(err, ref, name, tol=1e-8):
    worst = np.max(norm(err, axis=0) / np.maximum(norm(ref, axis=0), 1e-300))
    require(worst <= tol, (name, worst))
    return float(worst)


class Solve:
    """Reusable sparse factorization with a per-column residual gate."""

    def __init__(self, a):
        self.a = a
        self.lu = splu(a.tocsc())
        self.worst = 0.0

    def __call__(self, b):
        x = self.lu.solve(b)
        r = b - self.a @ x
        if np.any(norm(r, axis=0) > 1e-11 * norm(b, axis=0)):
            x += self.lu.solve(r)
            r = b - self.a @ x
        self.worst = max(self.worst, check_columns(r, b, "solve"))
        return x


def axes(path, level, prior, m):
    """Gather both axes and accumulate the incoming-indexed scalings."""
    for key, scale, (ids, weights) in zip("pq", "st", prior):
        prefix = "l" + str(level)
        perm = np.fromfile(path / (prefix + key), "<i4")
        factor = np.fromfile(path / (prefix + scale), "<f8")
        equal(np.sort(perm), np.arange(len(ids)))
        require(np.all(np.isfinite(factor) & (factor != 0)), "scale")
        yield perm, factor, (ids[perm[m:]], (weights * factor)[perm[m:]])


def triangular(a, lower):
    part = (tril if lower else triu)(a, k=-1 if lower else 1)
    require((a - part).nnz == 0, "wrong triangular orientation")
    unit = (a + eye(a.shape[0])).tocsc()
    return lambda b: spsolve_triangular(unit, b, lower=lower, unit_diagonal=True)


class Level:
    """One committed, nonempty, nonpivoting real Crout step."""

    def __init__(self, path, level, a, m, prior):
        n = a.shape[0]
        require(0 < m < n, "unsupported empty partition")
        k, c = "l" + str(level), "c" + str(level)
        (p, s, row), (q, t, col) = axes(path, level, prior, m)
        self.next = (row, col)
        self.rows, self.rs = row
        self.cols, self.cs = col
        z = scaled(a, p, q, s, t)
        self.h = Solve(z[:m, :m])
        self.e, self.f, self.c = z[m:, :m], z[:m, m:], z[m:, m:]
        for name, mat in zip("EF", (self.e, self.f)):
            sparse_equal(sparse(path, k + name, mat.shape, csc_matrix), mat)
        self.l, self.u = [
            triangular(sparse(path, k + name, (m, m), csc_matrix), name == "L")
            for name in "LU"
        ]
        self.d = np.fromfile(path / (k + "d"), "<f8")[:m, None]
        require(np.isfinite(self.d).all() and np.all(self.d != 0), "diagonal")
        self.before, self.after = [
            (
                sparse(path, c + stage + "L", self.e.shape, csr_matrix),
                sparse(path, c + stage + "U", self.f.shape, csc_matrix),
            )
            for stage in ("pre", "post")
        ]
        self.drops = []
        for pre, post in zip(self.before, self.after):
            require((post.multiply(pre - post)).nnz == 0, "tail modification")
            self.drops.append([pre.nnz, post.nnz, (pre - post).nnz])
        self.s = sparse(path, c + "S", self.c.shape, csr_matrix)
        # Full sparse matrix check, independent of action probes.
        left, right = self.after
        update = left.multiply(self.d.ravel()) @ right.tocsr()
        self.closure = norm((self.c - update - self.s).data) / max(
            norm(self.c.data) + norm(update.data), 1e-300
        )
        require(self.closure <= 1e-10, ("construction", self.closure))

    def exact(self, x):
        y = x / self.cs[:, None]
        return (self.c @ y - self.e @ self.h(self.f @ y)) / self.rs[:, None]

    def actual(self, x):
        return (self.s @ (x / self.cs[:, None])) / self.rs[:, None]

    def components(self, x):
        """Computed minus exact. Include both interactions in signed sums."""
        y = x / self.cs[:, None]
        f = self.f @ y
        leading = self.e @ self.h(f)

        # Ideal tails for the incomplete LDU are E U^-1 D^-1 and D^-1 L^-1 F.
        def ideal_left(v):
            return self.e @ self.u(v / self.d)

        left, right = self.before
        last_left, last_right = self.after
        j = self.l(f)
        delta_j = self.d * (right @ y) - j
        change_j = self.d * ((last_right - right) @ y)
        change_l = last_left - left
        incomplete = ideal_left(j)
        v = {
            "leading": leading - incomplete,
            "coupling_L": incomplete - left @ j,
            "coupling_U": -ideal_left(delta_j),
            "coupling_cross": ideal_left(delta_j) - left @ delta_j,
            "drop_L": -(change_l @ (j + delta_j)),
            "drop_U": -(left @ change_j),
            "drop_cross": -(change_l @ change_j),
        }
        return {key: val / self.rs[:, None] for key, val in v.items()}


def hierarchy(path, a):
    state = [(np.arange(a.shape[0]), np.ones(a.shape[0])) for _ in range(2)]
    for record in lines(path, "stored"):
        level, n, m = map(int, record[:3])
        equal(a.shape, (n, n))
        step = Level(path, level, a, m, state)
        a, state = step.s, step.next
        backup = path / f"l{level}backup"
        if backup.exists():
            equal(np.fromfile(backup, "<f8").reshape(a.shape, order="F"), a.toarray())
        else:
            incoming = [j for j, lev, *_ in lines(path, "pre") if int(lev) == level + 1]
            require(incoming, "missing next input")
            for j in incoming:
                sparse_equal(a, sparse(path, "a" + j, a.shape, csr_matrix))
        yield step
        del step


class Pressure:
    """Condense remaining velocities without assuming matching axes."""

    def __init__(self, a, nu, step):
        self.step = step

        def indices(ids):
            pressure = np.flatnonzero(ids >= nu)
            ordered = pressure[np.argsort(ids[pressure])]
            equal(ids[ordered], np.arange(nu, a.shape[0]))
            return np.flatnonzero(ids < nu), ordered

        self.vr, self.pr = indices(step.rows)
        self.vc, self.pc = indices(step.cols)
        self.k = Solve(a[:nu, :nu])
        self.b = a[nu:, :nu]
        equal((self.b.T - a[:nu, nu:]).nnz, 0)
        equal(a[nu:, nu:].nnz, 0)
        self.velocity = Solve(step.s[self.vr][:, self.vc])
        self.agreement = self.unscaled = 0.0

    def compare(self, p):
        st = self.step
        direct = -(self.b @ self.k(self.b.T @ p))
        x = np.zeros((len(st.cols), p.shape[1]))
        x[self.pc] = p
        first = st.exact(x)
        # Solve S*_vv w = S*_vp p via the trailing block of K^-1.
        rhs = np.zeros((self.k.a.shape[0], p.shape[1]))
        rhs[st.rows[self.vr]] = first[self.vr]
        x[self.vc] = -self.k(rhs)[st.cols[self.vc]]
        two = st.exact(x)
        self.agreement = max(
            self.agreement,
            check_columns(two[self.pr] - direct, direct, "two-stage"),
            check_columns(two[self.vr], first[self.vr], "exact velocity"),
        )
        x[self.vc] = 0.0
        b = st.actual(x)[self.vr] * st.rs[self.vr, None]
        x[self.vc] = -self.velocity(b) * st.cs[self.vc, None]
        actual = st.actual(x)
        self.unscaled = max(
            self.unscaled,
            check_columns(
                actual[self.vr], b / st.rs[self.vr, None], "computed velocity"
            ),
        )
        return direct, actual[self.pr]
