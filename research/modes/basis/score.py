# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Rescore physical checkpoints and actions from raw arrays, without new solves."""

import csv
import json
import re
import sys
from pathlib import Path

import numpy as np
from basis import base, loads, members, original, read, sha
from numpy.linalg import norm
from scipy import sparse as sp

sys.path.insert(0, "research/stokes")
import assemble

if not __debug__ or np.finfo(np.longdouble).nmant < 63:
    raise RuntimeError("Enable assertions and extended precision")
archive = base / "analysis/final"


def table(name):
    with (archive / "tables" / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


old = table("matrix")


def write(out, key, rows):
    with (out / (key + ".csv")).open("w") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def projector(A, members):
    ids = np.concatenate([x.ravel() for x in members])
    lens = np.concatenate([np.full(len(x), x.shape[1]) for x in members])
    Z = sp.csr_matrix(
        (
            np.repeat(1 / np.sqrt(lens), lens),
            (ids, np.repeat(np.arange(len(lens)), lens)),
        ),
        shape=(A.shape[0], len(lens)),
    )
    Y = A @ Z
    gram = (Y.T @ Y).toarray()
    assert np.linalg.cond(gram) < 1e8

    def project(x):
        y = Y @ np.linalg.solve(gram, Y.T @ x)
        return y

    return project


def parse(path):
    run = {}
    info = {}
    levels = []
    with (path / "log").open() as f:
        for line in f:
            if not line.startswith(
                (
                    "begin ",
                    "pre ",
                    "factor ",
                    "capacity ",
                    "terminal ",
                    "true ",
                    "finish ",
                    "estimate ",
                )
            ):
                continue
            key, *v = line.split()
            if key == "pre":
                j = v[0]
                levels.append(
                    dict(
                        attempt=j,
                        level=v[1],
                        branch=v[3],
                        incoming=v[4],
                        eligible=v[6],
                        **{
                            s: sha(path / ("a" + j + s))
                            for s in ["mp", "mq", "p", "q", "rp", "rq", "s", "t"]
                        },
                    )
                )
            if key == "begin":
                run[v[0]] = cur = {"checkpoints": [], "est": []}
            if key == "true":
                cur["checkpoints"].append((int(v[0]), int(v[1]), float(v[2])))
            if key == "estimate":
                cur["est"].append(float(v[1]))
            if key == "finish":
                cur.update(zip(("solve", "apply", "mapping"), map(float, v[2:])))
                assert len(cur["est"]) == cur["checkpoints"][-1][0]
            if key == "terminal":
                info.update(terminal=int(v[1]), rank=int(v[2]))
            if key == "factor":
                info.update(setup=float(v[2]), slots=int(v[1]))
            if key == "capacity":
                info.update(bytes=int(v[0]))
                assert int(v[1]) == info["slots"]
    info["branch"] = "/".join(l["branch"] for l in levels)
    info["rss"] = int(
        re.search(
            "Maximum resident set size .*: (\\d+)", (path / "timing").read_text()
        )[1]
    )
    return info, run, levels


def actions(path, arm, A, q):
    rows = []
    for j, z in enumerate(q):
        g = read(path / f"{arm}{j}.g")
        y = A @ g
        v = norm(z - y * ((z @ y) / (y @ y))) if y @ y else 1.0
        rows.append({"probe": j, "turn": v, "defect": norm(z - y), "response": norm(y)})
    return rows


def energy(x, K):
    return x @ (K @ x)


def score(root, out):
    n, d, t = root.name.split("-")
    n = int(n)
    d = int(d)
    scalar = t == "K"
    m = (2 * n - 1) ** 2
    cut = m if scalar else 2 * m
    A = original(root)
    K = A[:cut, :cut]
    if not scalar:
        M = assemble.operators(n, d)[7]
        wt = np.asarray(M.sum(axis=0)).ravel().astype(np.longdouble)

    def center(x):
        x = x.astype(np.longdouble)
        if not scalar:
            x[cut:] -= wt @ x[cut:] / wt.sum()
        return x

    R, C = members(n, scalar)
    pair = projector(A, [R])
    chain = projector(A, [C])
    both = projector(A, [R, C])
    qs = read(root / "probes").reshape(12, -1)
    inputs = json.loads((root / "input.json").read_text())
    records = []
    probes = []
    levels = []
    hist = []
    compare = []
    screen = []
    for order in ["stock", "auto"]:
        common = root.name == "150-10000-A" and order == "stock"
        arms = ["B", "R"] if scalar else ["B", "R", "S"]
        arms.extend(
            [
                a + "c"
                for a in ("R", "S")
                if common and (root / (a + "-stock-common/complete")).exists()
            ]
        )
        checkpoints = {}
        totals = {}
        for label in arms:
            a = label[0]
            path = root / (a + "-" + order + ("-common" if len(label) > 1 else "-nat"))
            if common and a == "B":
                path = root / "B-stock-cal"
            reuse = a == "B" and not scalar
            assert (path / "complete").exists(), path
            info, runs, snap = parse(path)
            key = {"N": n, "d": d, "system": t, "order": order, "arm": label}
            levels.extend([{**key, **r} for r in snap])
            act = actions(path, a, A, qs)
            probes.extend([{**key, **r} for r in act])
            if reuse:
                ref = base / f"{n}-{d}-smooth.{order}.BC"
                for file in ref.glob("l[0-9]*"):
                    assert sha(path / file.name) == sha(file), file
            read(root / a / "planes", "<i4").reshape(-1, 2)
            for j, l in enumerate(loads):
                b = read(root / f"b{j}")
                target = center(
                    read(root / f"x{j}")
                    if scalar
                    else np.load(archive / f"{n}-{d}-{l}.first.npy")
                )
                xt = target[:cut]
                header = {**key, "load": l}
                if reuse:
                    (r,) = [
                        r
                        for r in old
                        if r["arm"] == "B"
                        and (r["N"], r["d"], r["load"], r["order"])
                        == (str(n), str(d), l, "AMD" if order == "stock" else "AUTO")
                    ]
                    src = base / f"{n}-{d}-{l}.{order}.BC"
                    assert (
                        int(r["slots"]) == info["slots"]
                        and r["branch"] == info["branch"]
                    )
                    pts = []
                    with (src / "log").open() as f:
                        for line in f:
                            if line.startswith("solve "):
                                break
                            if line.startswith("true "):
                                _, h, k, v = line.split()
                                pts.append(
                                    (int(h), int(k), float(v), src / f"base{h}.f64")
                                )
                    cost = {
                        "solve": float(r["solve"]),
                        "apply": "",
                        "mapping": "",
                        "source": "V",
                        "oldSetup": r["setup"],
                    }
                else:
                    seg = runs[a + str(j)]
                    pts = [
                        (h, k, v, path / f"{a}{j}-{h}.x")
                        for h, k, v in seg["checkpoints"]
                    ]
                    cost = {
                        **{u: seg[u] for u in ("solve", "apply", "mapping")},
                        "source": "VI",
                        "oldSetup": "",
                    }
                track = {}
                for h, k, v, fn in pts:
                    x = read(fn)
                    z = b - A @ x
                    rho = norm(z) / norm(b)
                    ext = float(norm(b - A @ x.astype(np.longdouble)) / norm(b))
                    dx = center(x) - target
                    u = float(np.sqrt(energy(dx[:cut], K) / energy(xt, K)))
                    p = (
                        ""
                        if scalar
                        else float(
                            np.sqrt(energy(dx[cut:], M) / energy(target[cut:], M))
                        )
                    )
                    check = {
                        "step": h,
                        "calls": k,
                        "driver": v,
                        "rho": rho,
                        "extended": ext,
                        "u": u,
                        "p": p,
                    }
                    hist.append({**header, **check})
                    track[h] = (fn, rho)
                if reuse:
                    assert sha(fn) == r["solution_sha256"]
                    np.testing.assert_allclose(
                        [rho, u, p],
                        [float(r[i]) for i in ("full", "u", "p")],
                        atol=1e-16,
                        rtol=1e-11,
                    )
                checkpoints[label, j] = track
                checks = {
                    "residual": rho <= 1e-9,
                    "velocity": u <= 1e-3,
                    "pressure": "" if scalar else p <= 1e-3,
                }
                joint = bool(
                    checks["residual"]
                    and checks["velocity"]
                    and (scalar or checks["pressure"])
                )
                first = min(h, 30) if min(h, 30) in track else None
                val = dict(
                    **header,
                    **check,
                    **checks,
                    joint=joint,
                    endpoint=first,
                    rho30=track[first][1] if first else None,
                    **info,
                    **cost,
                    nnz=inputs[a]["nnz"],
                    assembly=inputs[a]["transform"],
                    pairTurn=np.median([r["turn"] for r in act[:4]]),
                    targetFile=fn.name,
                )
                val["cold"] = (
                    float(cost["oldSetup"] or info["setup"])
                    + cost["solve"]
                    + inputs[a]["transform"]
                )
                totals[label, j] = val
                records.append(val)
            print(
                root,
                order,
                label,
                info["slots"],
                val["pairTurn"],
                totals[label, 0]["rho30"],
                flush=True,
            )
        for j, l in enumerate(loads):
            b = read(root / f"b{j}")
            stock = checkpoints["B", j]
            B = totals["B", j]
            for h, (fn, rho) in [(0, (None, 1.0)), *stock.items()]:
                x = np.zeros_like(b) if fn is None else read(fn)
                z = b - A @ x
                scale = norm(z)
                fix = {
                    "N": n,
                    "d": d,
                    "system": t,
                    "order": order,
                    "load": l,
                    "step": h,
                    "rhoB": rho,
                    "pair": norm(pair(z)) / scale,
                    "chain": norm(chain(z)) / scale,
                    "both": norm(both(z)) / scale,
                }
                for a in arms[1:]:
                    track = checkpoints[a, j]
                    delta = {"rho": "", "image": "", "outside": ""}
                    if h in track:
                        change = A @ (read(track[h][0]) - x)
                        proj = both(change)
                        delta = {
                            "rho": track[h][1],
                            "image": norm(proj) / scale,
                            "outside": norm(change - proj) / scale,
                        }
                    compare.append(dict(**fix, arm=a, **delta))
            for a in ("R", "Rc"):
                if a not in arms:
                    continue
                r = totals[a, j]
                s = None if scalar else totals.get(("S" + a[1:], j))
                ratio = (
                    max(r["slots"], s["slots"]) / min(r["slots"], s["slots"])
                    if s
                    else None
                )
                screen.append(
                    {
                        "N": n,
                        "d": d,
                        "system": t,
                        "order": order,
                        "load": l,
                        "path": a,
                        "rb": r["slots"] / B["slots"],
                        "sb": s["slots"] / B["slots"] if s else "",
                        "ratio": ratio,
                        "within": ratio <= 1.05 if s else "",
                        "r30b": r["rho30"] / B["rho30"]
                        if r["rho30"] and B["rho30"]
                        else "",
                        "r30s": r["rho30"] / s["rho30"]
                        if s and r["rho30"] and s["rho30"]
                        else "",
                        "lost": B["joint"] and not r["joint"],
                        "gain": r["joint"] and not B["joint"],
                    }
                )
    out.mkdir(exist_ok=True)
    for key, rows in [
        ("scores", records),
        ("actions", probes),
        ("levels", levels),
        ("history", hist),
        ("paired", compare),
        ("screens", screen),
    ]:
        write(out, key, rows)


if __name__ == "__main__":
    for name in sys.argv[1:]:
        score(Path(name), Path("scores") / name)
