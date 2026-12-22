# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Local signed split and propagated residuals on matching restricted physical probes."""

import json
import sys
from pathlib import Path

import numpy as np
from basis import original, read, rotate, vectors
from numpy.linalg import norm

sys.path.insert(0, "research/schur")
from actions import hierarchy


def relative(delta, terms):
    den = sum(norm(x, axis=0) for x in terms)
    assert np.all((den > 0) | (norm(delta, axis=0) == 0))
    return norm(delta, axis=0) / np.maximum(den, 1.0e-300)


def measure(root, w):
    n, _d, t = root.name.split("-")
    n = int(n)
    arm = w.name[0]
    a = original(root / arm)
    A = original(root)
    N = A.shape[0]
    V = vectors(n, t == "K", N)
    T = read(root / arm / "planes", "<i4").reshape(-1, 2)
    x = rotate(V, T)
    b = rotate(np.column_stack([A @ V, *[read(root / f"b{i}") for i in range(3)]]), T)
    out = w / "signed"
    out.mkdir(exist_ok=True)
    for i, st in enumerate(hierarchy(w, a), 1):
        p = read(w / f"l{i}p", "<i4")
        read(w / f"l{i}q", "<i4")
        s = read(w / f"l{i}s")
        read(w / f"l{i}t")
        m = len(st.d)
        v = x[st.cols]
        y = v / st.cs[:, None]
        f = st.f @ y
        # Compare no-drop block elimination to the same solve after one further correction.
        z = st.h(f)
        z2 = z + st.h.lu.solve(f - st.h.a @ z)
        rs = st.rs[:, None]
        exact = (st.c @ y - st.e @ z2) / rs
        direct = (st.c @ y - st.e @ z) / rs
        actual = st.actual(v)
        err = actual - exact
        parts = st.components(v)
        parts["refinement"] = direct - exact
        left, right = st.after
        tail = st.c @ y / rs
        terms = [tail, (st.e @ z2) / rs, (left @ (st.d * (right @ y))) / rs]
        nd = relative(direct - exact, [tail, (st.e @ z2) / rs, (st.e @ z) / rs])
        rel = relative(err, terms)
        closure = relative(sum(parts.values()) - err, terms)
        # Forward substitution uses the exact scaled application coupling E, not postL.
        g = (s[:, None] * b)[p]
        H = st.h(g[:m])
        H += st.h.lu.solve(g[:m] - st.h.a @ H)
        red = (g[m:] - st.e @ H) / rs
        b = g[m:] - st.e @ st.u(st.l(g[:m]) / st.d)
        load = b / rs - red
        inherited = exact - red[:, :12]
        net = actual - b[:, :12] / rs
        propagation = relative(
            net - (err - load[:, :12] + inherited),
            [actual, b[:, :12] / rs, red[:, :12], exact],
        )
        assert np.max(propagation) < 1e-12 and np.max(closure) < 1e-9
        np.savez(
            out / f"{i}.npz",
            rows=st.rows,
            cols=st.cols,
            rs=st.rs,
            cs=st.cs,
            restricted=v,
            schur=actual,
            exact=exact,
            local=err,
            load=load,
            reduced=b / rs,
            inherited=inherited,
            net=net,
            **parts,
        )
        summary = {
            "level": i,
            "nonzero": np.count_nonzero(v, axis=0),
            "nodrop": nd,
            "relative": rel,
            "detect": rel > np.maximum(1e-12, 10 * nd),
            "closure": max(closure),
            "propagation": max(propagation),
            "backward": st.h.worst,
            "local": norm(err, axis=0),
            "load": norm(load, axis=0),
            "net": norm(net, axis=0),
            "inherited": norm(inherited, axis=0),
        }
        (out / f"{i}.json").write_text(
            json.dumps(summary, default=lambda x: x.tolist(), allow_nan=False)
        )
        print(w, i, len(v), max(rel), max(nd), max(closure), flush=True)
        del st


if __name__ == "__main__":
    for p in sys.argv[1:]:
        w = Path(p)
        assert (w / "complete").exists()
        measure(w.parent, w)
