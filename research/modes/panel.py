# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Regular-grid development and separately invoked scalar comparison."""

import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from control import assemble, direct, errors, export, history, matched
from numpy.linalg import norm
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh, splu
from spaces import angles, smallest

eps = np.finfo(float).eps
clock = time.perf_counter


def square(n, warp):
    # Phase V's tent warp needs multiples of six. No tent for uniform n=32.
    if n % 6 == 0:
        grid, scale, nodes, edges, cells, fixed = assemble.mesh(n, 1)
    else:
        j, i = np.indices((n + 1, n + 1)).reshape(2, -1)
        grid = np.column_stack([i * n, j * n])
        scale = n * n
        sw = np.arange(i.size).reshape(n + 1, n + 1)[:-1, :-1].ravel()
        tri = (
            sw[:, None, None] + np.array([[0, 1, n + 2], [0, n + 2, n + 1]])
        ).reshape(-1, 3)
        pairs = np.stack((tri, np.roll(tri, -1, axis=1)), axis=2).reshape(-1, 2)
        edges, ids = np.unique(np.sort(pairs), axis=0, return_inverse=True)
        cells = np.column_stack((tri, i.size + ids.reshape(-1, 3)))
    if warp:
        grid = grid / scale
        grid[:, 0] += 0.2 * np.sin(2 * np.pi * grid[:, 0]) / (2 * np.pi)
        scale = 1
    xy = grid / scale
    nodes = np.vstack([xy, xy[edges].mean(axis=1)])
    fixed = np.any((nodes == 0) | (nodes == 1), axis=1)
    assert (~fixed).sum() == (2 * n - 1) ** 2
    return matched(n, source=(grid, scale, nodes, edges, cells, fixed))


def eig(A, k, which):
    return eigsh(
        A,
        k=k,
        which=which,
        tol=1e-12,
        v0=np.random.default_rng(184).normal(size=A.shape[0]),
    )


def oracle(kind, A, B, k):
    # Positive singular values on the admissible Euclidean subspace.
    if kind == "scalar":
        low, V, _ = smallest(A, k)
        upper = eig(A, 1, "LA")[0][0]
        err = norm(A @ V - V * low, axis=0)
        return low, V, err, upper, A.shape[0]
    D = B[:-1]
    if kind == "p":
        H = (B @ B.T).tocsr()
        _, V, _ = smallest(H, k, np.ones(B.shape[0]))
        upper = np.sqrt(eig(H, 1, "LA")[0][0])
        V -= V.mean(axis=0)
        V /= norm(V, axis=0)
        low = norm(B.T @ V, axis=0)
        err = norm(H @ V / low - V * low, axis=0)
        return low, V, err, upper, B.shape[0] - 1
    K = A[: B.shape[1], : B.shape[1]]
    H = K @ K
    gram = splu((D @ D.T).tocsc())
    lu = splu(sparse.bmat([[H, D.T], [D, None]], format="csc"))
    m = K.shape[0]

    def project(x):
        return x - D.T @ gram.solve(D @ x)

    def inv(x):
        return lu.solve(np.r_[x, np.zeros(D.shape[0])])[:m]

    def product(x):
        return project(H @ project(x))

    upper = np.sqrt(
        eig(LinearOperator(H.shape, matvec=product, dtype=float), 1, "LA")[0][0]
    )
    vals, V = eig(LinearOperator(H.shape, matvec=inv, dtype=float), k, "LM")
    V = project(V[:, np.argsort(-vals)])
    V /= norm(V, axis=0)
    low = norm(K @ V, axis=0)
    err = norm(project(H @ V) / low - V * low, axis=0)
    assert np.max(norm(B @ V, axis=0)) < 1e-11
    return low, V, err, upper, m - D.shape[0]


def modes(kind, n, ops, A, K, M, meta):
    x, y = ops[0][~ops[3]].T
    Mp = ops[7]
    m = len(x)
    B = A[2 * m :, : 2 * m] if kind != "scalar" else None
    p = 2 if kind == "p" else 1
    T = clock()
    low, V, err, upper, dim = oracle(kind, A, B, p + 5)
    rank_tol = 100 * eps * max(len(x) if kind == "scalar" else A.shape[0], dim) * upper
    assert np.all(low > rank_tol) and max(err / low) < 1e-6
    cutoff = p
    while cutoff < len(low) and low[cutoff] - low[cutoff - 1] <= max(
        1e-6 * low[cutoff], 10 * sum(err[cutoff - 1 : cutoff + 1])
    ):
        cutoff += 1
    assert cutoff < len(low)
    meta[kind] = {
        "sigma": low.tolist(),
        "error": err.tolist(),
        "max": upper,
        "rank_tol": rank_tol,
        "dim": dim,
        "cluster_end": cutoff,
        "oracle_s": clock() - T,
    }
    rng = np.random.default_rng(184)
    mass = (
        M
        if kind == "scalar"
        else Mp
        if kind == "p"
        else sparse.block_diag((M, M)).tocsr()
    )
    for label in ["smooth", "osc", "random", "oracle"]:
        t = clock()
        detail = {}
        freq = 1 if label == "smooth" else n - 1
        if label == "oracle":
            W = V[:, :cutoff].copy()
        elif label == "random":
            W = rng.standard_normal((mass.shape[0], p))
        elif kind == "scalar":
            W = (2 * np.sin(freq * np.pi * x) * np.sin(freq * np.pi * y))[:, None]
        elif kind == "p":
            W = np.cos(np.pi * freq * ops[0][: Mp.shape[0]])
        else:
            f = np.pi * (1 if label == "smooth" else max(2, n // 3))
            W = (
                f
                * np.r_[
                    np.sin(f * x) ** 2 * np.sin(2 * f * y),
                    -np.sin(2 * f * x) * np.sin(f * y) ** 2,
                ]
            )[:, None]
        if kind == "u":
            if label != "oracle":
                w = W[:, 0]
                t0 = clock()
                W = direct(
                    A, np.r_[A[: 2 * m, : 2 * m] @ w, np.zeros(B.shape[0])], 2 * m
                )[: 2 * m, None]
                detail["projection_s"] = clock() - t0
                d = w - W[:, 0]
                H = A[: 2 * m, : 2 * m]
                detail["projection_change"] = np.sqrt((d @ (H @ d)) / (w @ (H @ w)))
            detail["div"] = float(norm(B @ W) / (norm(B.data) * norm(W)))
            assert detail["div"] < 1e-12
        if kind == "p":
            W -= (Mp @ W).sum(axis=0) / Mp.sum()
        W /= np.sqrt(np.sum(W * (mass @ W), axis=0))
        if kind == "p":
            W = np.vstack([np.zeros((2 * m, W.shape[1])), W])
        if kind == "u":
            W = np.vstack([W, np.zeros((B.shape[0], W.shape[1]))])
        Q = np.linalg.qr(W, mode="reduced")[0]
        U, s, R = np.linalg.svd(A @ Q, full_matrices=False)
        tol = 100 * eps * max(Q.shape) * s[0]
        assert min(s) > tol
        X = Q @ R.T / s
        detail.update(seconds=clock() - t, s=s.tolist(), tol=tol, AX=norm(A @ X - U))
        if label == "smooth" and kind == "scalar":
            v = W[:, 0]
            val, vec = eigsh(K, k=1, M=M, sigma=0, v0=rng.normal(size=m))
            # Reset the random control stream independently of the eigencheck.
            rng = np.random.default_rng(184)
            mu = 2 * np.pi**2
            cos = abs(v @ (M @ vec[:, 0]))
            r = K @ v - mu * (M @ v)
            F = splu(M.tocsc())
            detail.update(
                cos=cos,
                rayleigh_error=abs(v @ (K @ v) / mu - 1),
                eigenvalue=val[0],
                weak=np.sqrt((r @ F.solve(r)) / ((K @ v) @ F.solve(K @ v))),
            )
        if label == "smooth":
            target = U
        if label == "oracle" and cutoff == p:
            detail.update(
                angles_deg=angles(target, U).tolist(),
                sin_max=norm(target - U @ (U.T @ target), 2),
            )
        meta[kind][label] = detail
        yield kind + "_" + label, (W, U, X)


def save(path, data):
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False, default=lambda x: x.item())
    )


def run(probe, case, out, order):
    out.mkdir()
    with (out / "log").open("w") as f, (out / "audit").open("w") as g:
        ret = subprocess.run(
            ["/usr/bin/time", "-v", "-o", "time", probe, case, "trace", order],
            check=False,
            cwd=out,
            stdout=f,
            stderr=g,
            timeout=120,
        )
    assert ret.returncode in (0, 1), ret
    lines = (out / "log").read_text().splitlines()

    def get(tag):
        return [l.split()[1:] for l in lines if l.startswith(tag + " ")]

    def digest(files):
        h = hashlib.sha256()
        for f in sorted(files):
            h.update(f.name.encode())
            h.update(f.read_bytes())
        return h.hexdigest()

    return {
        "pre": get("pre"),
        "attempt": get("attempt"),
        "terminal": get("terminal"),
        "factor": get("factor")[0],
        "capacity": get("capacity"),
        "solve": get("solve")[0],
        "apply": get("apply"),
        "arms": get("arm"),
        "timing": get("elapsed"),
        "factors": digest(out.glob("l[0-9]*")),
        "scaling": digest(out.glob("a[0-9]*[st]")),
        "rss_kib": int(
            (out / "time")
            .read_text()
            .split("Maximum resident set size (kbytes):")[1]
            .split()[0]
        ),
    }


def diagnostics(A, b, U, TU, Tb):
    c = U.T @ (b / norm(b))
    a = TU @ c
    d = Tb - a
    cross = 2 * a @ d
    P = U.T @ TU
    return {
        "norm": norm(U - TU, 2),
        "rms": norm(U - TU) / np.sqrt(len(c)),
        "compression": P.tolist(),
        "leak": norm(TU - U @ P, 2),
        "excitation": norm(c),
        "fraction": c @ c,
        "target": norm(a),
        "complement": norm(d),
        "cross": cross,
        "turn": norm(b / norm(b) - Tb * ((b / norm(b)) @ Tb) / (Tb @ Tb)),
    }


def prepare(root, n, warp, scalar, hold, probe):
    out = root / (
        str(n) + ("-warp" if warp else "") + ("-scalar" if scalar else "-stokes")
    )
    out.mkdir()
    ops, K, M, A, b, tags = square(n, warp)
    nodes, _, cells, fixed, area, _, _, Mp, _ = ops
    m = K.shape[0]
    meta = {"min_area": area.min()}
    xy = nodes[cells[:, :3]]
    sides = np.roll(xy, -1, axis=1) - xy
    rev = -np.roll(sides, 1, axis=1)
    meta["min_angle"] = np.rad2deg(
        np.arccos((sides * rev).sum(axis=2) / (norm(sides, axis=2) * norm(rev, axis=2)))
    ).min()
    assert area.min() > 0 and meta["min_angle"] > 30
    omit = None
    if scalar:
        A = K
        tags = np.full(m, 5)
        b = np.bincount(
            cells[:, 3:].ravel(), np.repeat(area / 3, 3), minlength=len(nodes)
        )[~fixed]
        Mp = None
        families = ["scalar"]
    else:
        omit = 2 * m
        z = (tags == 4).astype(float)
        meta["null"] = [norm(H @ z) / norm(A.data) / norm(z) for H in (A, A.T)] + [
            abs(z @ b) / norm(z) / norm(b)
        ]
        assert max(meta["null"]) <= 1e-12
        # K is positive definite. A has just the constant gauge iff B has full row rank after restriction.
        D = A[2 * m + 1 :, : 2 * m]
        vals = eig(D @ D.T, 1, "SA")[0]
        meta["B_restricted_min"] = vals[0]
        assert vals[0] > 100 * eps * max(D.shape) * norm(D.data) ** 2
        families = ["p", "u"]
    target = direct(A, b, omit)
    meta["reference"] = norm(b - A @ target) / norm(b)
    assert meta["reference"] < 1e-10
    if not scalar:
        alt = direct(A, b, len(b) - 1)
        meta["alternate"] = errors(K, Mp, alt, target)
        assert max(v["rel"] for v in meta["alternate"].values()) < 1e-6
    blocks = {}
    for kind in families:
        blocks.update(modes(kind, n, ops, A, K, M, meta))
    meta["discovery_process_peak_kib"] = resource.getrusage(
        resource.RUSAGE_SELF
    ).ru_maxrss
    Uall = np.column_stack([v[1] for v in blocks.values()])
    probes = np.column_stack([Uall, b / norm(b)])
    direct_actions = direct(A, probes, omit)
    floors = norm(A @ direct_actions - probes, axis=0)
    meta["floor"] = floors.tolist()
    assert max(floors) < 1e-9
    np.savez(
        out / "data.npz",
        target=target,
        direct=direct_actions,
        **{k + "_" + s: v for k, group in blocks.items() for s, v in zip("VUX", group)},
    )
    case = out / "case"
    export(case, A, b, tags, probes.T)
    if hold:
        assert scalar and n == 32 and not warp
        _, u, x = blocks["scalar_smooth"]
        _, a, y = blocks["scalar_oracle"]
        assert a.shape == u.shape == (m, 1)
        xx, yy = nodes[~fixed].T
        t0 = clock()
        s = A @ (2 * np.sin(2 * np.pi * xx) * np.sin(np.pi * yy))
        s -= u @ (u.T @ s)
        s /= norm(s)
        meta["sham_s"] = clock() - t0
        idx = np.lexsort((yy, xx))
        perm = np.empty(m, int)
        perm[idx] = idx[::-1]
        assert np.array_equal(nodes[~fixed][perm], 1 - nodes[~fixed])
        meta["symmetry"] = [
            norm((A - A[perm][:, perm]).data),
            norm(b - b[perm]),
            float(s @ b / norm(b)),
            float(norm(u.T @ s)),
        ]
        np.vstack([u.T, a.T, s, x.T, y.T]).tofile(case / "arms.f64")
    save(out / "meta.json", meta)
    for order in ["stock"] if hold else ["stock", "auto"]:
        w = out / order
        report = run(probe, case, w, order)

        def read(key, w=w):
            return np.fromfile(w / key, "<f8")

        true = history(w, A, b, K, Mp, target)
        report["history"] = true
        act = np.column_stack([read(f"ag{i}.f64") for i in range(probes.shape[1])])
        gs = np.column_stack([read(f"g{i}.f64") for i in range(probes.shape[1])])
        assert norm(A @ gs - act) < 1e-10
        saved = {}
        i = 0
        for key, (_, U, _) in blocks.items():
            T = act[:, i : i + U.shape[1]]
            i += U.shape[1]
            q = U.T @ (b / norm(b))
            saved[key + "_defect"] = U - T
            saved[key + "_target"] = T @ q
            saved[key + "_other"] = act[:, -1] - T @ q
            report[key] = diagnostics(A, b, U, T, act[:, -1])
        np.savez(w / "diagnostics.npz", **saved)
        scaled = history(w, A, b, K, Mp, target, 2.0)
        assert len(scaled) == len(true)
        report["scale_delta"] = max(
            abs(v["rho"] - z["rho"]) for v, z in zip(scaled, true)
        )
        report["scale_x"] = max(
            norm(read(f"2.000000-{j}.f64") - read(f"1.000000-{j}.f64")) / norm(target)
            for j in range(1, len(true) + 1)
        )
        report["scale_defect"] = norm((probes - A @ (2 * gs)) - (probes - act) + act, 2)
        report["scale_field"] = max(
            abs(v[name]["rel"] - z[name]["rel"])
            for v, z in zip(scaled, true)
            for name in (["h1"] if scalar else ["h1", "pressure"])
        )
        if not hold:
            w2 = out / (order + "-repeat")
            repeat = run(probe, case, w2, order)
            assert (
                repeat["factors"] == report["factors"]
                and repeat["scaling"] == report["scaling"]
            )
            for f in list(w.glob("*.f64")):
                assert f.read_bytes() == (w2 / f.name).read_bytes()
            report["repeat_delta"] = 0.0
            report["repeat"] = repeat
        else:
            report["correction"] = {}
            for arm in "BRSC":
                r = []
                for j in range(1, 1 + len(list(w.glob(arm + "-*.f64")))):
                    trial = read(f"{arm}-{j}.f64")
                    r.append(
                        {
                            "step": j,
                            "rho": norm(b - A @ trial) / norm(b),
                            **errors(K, None, trial, target),
                        }
                    )
                np.testing.assert_array_equal(trial, read(arm + "final"))
                if arm == "B":
                    np.testing.assert_array_equal(trial, read("solution.f64"))
                info = {"history": r, "bytes": 0 if arm == "B" else 16 * m}
                for name, col in zip("uasb", (u[:, 0], a[:, 0], s, b)):
                    applied = A @ read(arm + name)
                    info[name + "_defect"] = norm(applied - col) / norm(col)
                    info[name + "_delta"] = norm(applied - A @ read("B" + name)) / norm(
                        col
                    )
                    info[name + "_turn"] = norm(
                        col - applied * (col @ applied) / (applied @ applied)
                    ) / norm(col)
                if arm != "B":
                    info["norm"] = norm(read(arm + "left"))
                report["correction"][arm] = info
            assert np.array_equal(read("Rleft"), read("Sleft"))
        save(out / (order + ".json"), report)
        print(out.name, order, report["factor"][:2], true[-1], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    root = Path(sys.argv[1]).resolve()
    probe = Path(sys.argv[2]).resolve()
    if sys.argv[3] == "dev":
        for n, warp in [(6, False), (12, False), (24, False), (12, True)]:
            for scalar in (True, False):
                prepare(root, n, warp, scalar, False, probe)
    elif sys.argv[3] == "held":
        assert (
            hashlib.sha256((root / "bands.json").read_bytes()).hexdigest()
            == sys.argv[4]
        )
        prepare(root, 32, False, True, True, probe)
    else:
        raise ValueError(sys.argv)
