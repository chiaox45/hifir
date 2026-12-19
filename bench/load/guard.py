###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Small-grid causal dropping study. Never use as a target-size driver."""

import ctypes as ct
import hashlib
import json
import resource
import sys
from contextlib import contextmanager
from time import perf_counter

import numpy as np
from numpy.linalg import lstsq, norm, svd
from pilot import SIDE, loads
from projection import gmres
from scipy.sparse import csr_matrix, diags, kronsum

SCHEMA = {
    "factor": "nnz terminal rank qr_s",
    "level": "n m L U E F",
    "attempt": "level pivot retry accepted committed diagonal inverse row_swaps seconds schur_s",
    "pass": "attempt candidates kept conflicts swaps numeric block_in block_out gain absolute_l1 net_l1",
    "exchange": "attempt col pivot_row removed restored out_value in_value gain numeric out_in_block in_in_block",
}
EMIT = ct.CFUNCTYPE(None, ct.c_char_p, ct.c_size_t, ct.POINTER(ct.c_double))


def bridge(path):
    lib = ct.CDLL(path)
    ptr, d, n = ct.c_void_p, ct.c_double, ct.c_size_t
    vector = np.ctypeslib.ndpointer(np.float64, ndim=1, flags="C_CONTIGUOUS")
    lib.load_build.argtypes = [n, ptr, ptr, vector, d, d, n, vector, ct.c_int]
    lib.load_build.restype = ptr
    lib.load_free.argtypes = [ptr]
    lib.load_free.restype = None
    lib.load_solve.argtypes = [ptr, vector, vector]
    lib.load_read.argtypes = [ptr, EMIT]
    return lib


@contextmanager
def build(lib, a, setting, directions, absolute, *, target=None):
    ptr = np.ascontiguousarray(a.indptr, dtype=np.intp)
    col = np.ascontiguousarray(a.indices, dtype=np.int32)
    probes = np.ascontiguousarray(directions, dtype=np.float64).ravel()
    n = a.shape[0]
    if probes.size != len(directions) * n or a.shape != (n, n):
        raise ValueError("invalid input dimensions")
    args = n, ptr.ctypes.data, col.ctypes.data, a.data
    if target is None:
        handle = lib.load_build(*args, *setting, len(directions), probes, absolute)
    else:
        if len(directions) != 4 or not 0 < n <= 65536:
            raise ValueError("invalid replay dimensions")
        argspec = lib.load_build.argtypes
        lib.replay_build.argtypes = [*argspec[:4], argspec[7], ct.c_int]
        lib.replay_build.restype = ct.c_void_p
        handle = lib.replay_build(*args, probes, target)
    if not handle:
        raise RuntimeError("factorization failed")

    def solve(rhs):
        x = np.empty(n)
        solve.calls += 1
        if rhs.shape != (n,) or lib.load_solve(handle, rhs, x):
            raise RuntimeError("solve failed")
        return x

    solve.calls = 0
    try:
        yield solve, handle
    finally:
        lib.load_free(handle)


def inspect(lib, handle, extra=None):
    schema = {**SCHEMA, **(extra or {})}
    data = {k: [] for k in schema}
    pattern, errors = set(), []

    @EMIT
    def collect(key, count, values):
        try:
            name = key.decode()
            if name == "pattern":
                level = len(data["level"])
                pattern.update((level, int(x)) for x in values[:count])
            else:
                if schema[name] is None:
                    data[name].append(np.ctypeslib.as_array(values, shape=(count,)).copy())
                    return
                fields = schema[name].split()
                data[name].append(dict(zip(fields, values[:count], strict=True)))
        except (ValueError, KeyError, TypeError, MemoryError) as error:
            errors.append(str(error))

    if lib.load_read(handle, collect) or errors:
        raise RuntimeError(errors)
    if len(pattern) != sum(row["L"] for row in data["level"]):
        raise ArithmeticError("lost retained entries")
    for row in data["pass"]:
        denom = row["absolute_l1"]
        row["cancellation"] = 1 - row["net_l1"] / denom if denom else None
    return data, pattern


def basis(a):
    u, s, _ = svd(a, full_matrices=False)
    return u[:, s > max(a.shape) * np.finfo(float).eps * s[0]]


def distance(q, p):
    """Frobenius norm of projector difference without forming n by n matrices."""
    return float(np.hypot(norm(q - p @ (p.T @ q)), norm(p - q @ (q.T @ p))))


def diagnostic(a, g, b, scale):
    """Observe true residuals at direct image minima in the first cycle."""
    start = g.calls
    r = b.copy()
    defects = []
    for _ in range(3):
        r -= scale * (a @ g(r))
        defects.append(float(norm(r) / norm(b)))
    q, z, images, steps = [b / norm(b)], [], [], []
    for _ in range(3):
        z.append(scale * g(q[-1]))
        images.append(a @ z[-1])
        w = images[-1].copy()
        for _ in range(2):
            for v in q:
                w -= v * (v @ w)
        Z, W = np.column_stack(z), np.column_stack(images)
        weights = lstsq(W, b, rcond=None)[0]
        rho = float(norm(b - a @ (Z @ weights)) / norm(b))
        steps.append((rho, basis(Z), basis(W)))
        if norm(w) <= 64 * np.finfo(float).eps * norm(images[-1]):
            break
        q.append(w / norm(w))
    return defects, steps, g.calls - start


def summarize(diag, stock):
    defects, steps, calls = diag
    result = []
    for i, (rho, z, w) in enumerate(steps):
        row = {"rho": rho, "rank_z": z.shape[1], "rank_w": w.shape[1]}
        if i < len(stock):
            row.update(
                delta_z=distance(z, stock[i][1]), delta_w=distance(w, stock[i][2])
            )
        result.append(row)
    return {"defects": defects, "steps": result, "calls": calls}


def directions(name, family, other, index):
    """Probe assembly is charged to the arm. First two members are setup loads."""
    h = 2 if index == 2 else 1
    n = family[0].size
    if name == "stock":
        return []
    if name == "blind":
        return np.random.default_rng(13903).choice([-1.0, 1.0], (h, n)) / np.sqrt(n)
    if name == "ones":
        return [np.ones(n) / np.sqrt(n), (-1.0) ** np.arange(n) / np.sqrt(n)][:h]
    if name == "wrong":
        return other[:2] if h == 2 else [family[1 - index]]
    return family[:2] if h == 2 else [family[index]]


def same_objective(left, right):
    """Test proportional probe covariances via a thin orthogonal projection."""
    a, b = np.asarray(left).T, np.asarray(right).T
    q = np.linalg.qr(np.column_stack((a, b)), mode="reduced")[0]
    u, v = q.T @ a / norm(a), q.T @ b / norm(b)
    return bool(norm(u @ u.T - v @ v.T) < 1e-12)


def trial(lib, a, setting, name, family, other, index):
    start = perf_counter()
    probes = directions(name, family, other, index)
    with build(lib, a, setting, probes, name == "absolute") as (g, handle):
        setup = perf_counter() - start
        known = 0 if index == 2 else index
        order = [known, 1 - known, 2, 3]
        solves = [None] * 4
        for i in order:
            b = family[i]
            before = g.calls
            start = perf_counter()
            out = gmres(a, g, b, 8)
            elapsed = perf_counter() - start
            if g.calls - before != len(out["curve"]):
                raise ArithmeticError("application count mismatch")
            solves[i] = dict(seconds=elapsed, calls=g.calls - before, **out)
        start = perf_counter()
        stats, pattern = inspect(lib, handle)
        diagnostics = [
            (diagnostic(a, g, b, 1.0), diagnostic(a, g, b, 2.0)) for b in family
        ]
        extra = perf_counter() - start
    record = dict(
        solve_order=order,
        name=name,
        setup_s=setup,
        solves=solves,
        diagnostics_s=extra,
        single_s=setup + solves[known]["seconds"],
        four_s=setup + sum(x["seconds"] for x in solves),
        applications=g.calls,
        probe_sha256=[hashlib.sha256(b).hexdigest() for b in probes],
        **stats,
    )
    record["all_in_s"] = record["four_s"] + extra
    return record, pattern, diagnostics, probes


def block(lib, a, setting, family, other, index, rng):
    arms = ["stock", "blind", "ones", "wrong", "absolute", "signed"]
    records = {}
    for name in rng.permutation(arms):
        records[name] = trial(lib, a, setting, name, family, other, index)
    _, base, reference, _ = records["stock"]
    for name, (row, pattern, diagnostics, probes) in records.items():
        start = perf_counter()
        row["L_added"] = len(pattern - base)
        row["L_added_sample"] = sorted(pattern - base)[:32]
        row["L_removed_sample"] = sorted(base - pattern)[:32]
        row["L_removed"] = len(base - pattern)
        row["equivalent_signed_arms"] = [
            key
            for key in ("blind", "ones", "wrong", "signed")
            if name not in ("absolute", "stock", key)
            and same_objective(probes, records[key][3])
        ]
        row["matches_setup_probe"] = [
            any(same_objective([b], [p]) for p in probes) for b in family
        ]
        row["diagnostics"] = []
        for i, (normal, scaled) in enumerate(diagnostics):
            main = summarize(normal, reference[i][0][1])
            control = summarize(scaled, normal[1])
            main["double_G"] = control
            main["scale_check"] = len(normal[1]) == len(scaled[1]) and all(
                abs(x["rho"] - y["rho"]) <= 1e-10
                and max(y["delta_z"], y["delta_w"]) <= 1e-8
                for x, y in zip(main["steps"], control["steps"])
            )
            row["diagnostics"].append(main)
        row["comparison_s"] = perf_counter() - start
        row["all_in_s"] += row["comparison_s"]
    return [rec[0] for rec in records.values()]


def check(lib):
    """Check four-row projections and a tridiagonal terminal QR trace."""
    a = np.eye(4)
    a[2, 1], a[3, :2] = 0.11, 0.09
    a = csr_matrix(a)
    # Matching can reorder the synthetic matrix. Check the driver against
    # a direct solve on a separate zero-drop build.
    b = np.array([1.0, 1.0, 0.0, 10.0])
    with build(lib, a, (0.0, 10.0), [b], False) as (g, handle):
        assert norm(b - a @ g(b)) < 1e-12
        assert inspect(lib, handle)[0]["pass"]
    family = [b, b * [1, -1, 1, 1], b[::-1].copy(), np.ones(4)]
    for index in (0, 1, 2):
        rows = block(
            lib, a, (0.01, 10.0), family, family, index, np.random.default_rng(4)
        )
        assert len(rows) == 6
        for row in rows:
            assert row["solve_order"][0] == (index if index < 2 else 0)
            if row["name"] == "wrong" and index < 2:
                assert row["matches_setup_probe"][1 - index]
            assert all(d["scale_check"] for d in row["diagnostics"])
            assert all(s["flag"] == "converged" for s in row["solves"])
            assert row["applications"] == sum(s["calls"] for s in row["solves"]) + sum(
                d["calls"] + d["double_G"]["calls"] for d in row["diagnostics"]
            )
        json.dumps(rows, allow_nan=False)
    assert same_objective([b], [-b])
    assert not same_objective([b], [np.ones(4)])
    # The dense solver occupies a logical level inside the last sparse block.
    line = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(16, 16), format="csr")
    rhs = np.ones(16)
    for probes in ([], [rhs]):
        with build(lib, line, (0.0001, 10.0), probes, False) as (g, handle):
            assert norm(rhs - line @ g(rhs)) < 1e-11
            trace, _ = inspect(lib, handle)
            terminal = trace["factor"][0]["terminal"]
            assert 0 < terminal < 16
            assert sum(level["m"] for level in trace["level"]) + terminal == 16
            assert len(trace["level"]) == 1
    print("guard bridge and projection checks passed")


def calibrate(lib):
    start = perf_counter()
    line = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(SIDE, SIDE))
    a = kronsum(line, line, format="csr")
    groups = {name: [] for name in ("patch", "mixture", "dense")}
    for meta, b in loads(13901):
        if meta["pair"] < 2:
            groups[meta["family"]].append(b)
    rng = np.random.default_rng(13904)
    families = list(groups)
    for rep in range(3):
        for setting in ((0.0001, 10.0), (0.01, 10.0), (0.01, 1.0)):
            for i, name in enumerate(families):
                family, other = groups[name], groups[families[(i + 1) % 3]]
                for index in range(3):
                    arms = block(lib, a, setting, family, other, index, rng)
                    record = {
                        "rep": rep,
                        "tau_alpha": setting,
                        "family": name,
                        "setup": index,
                        "arms": arms,
                        "n": a.shape[0],
                        "nnz": a.nnz,
                        "sha256": [hashlib.sha256(b).hexdigest() for b in family],
                        "rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                    }
                    print(json.dumps(record, allow_nan=False), flush=True)
    print(json.dumps({"calibration_seconds": perf_counter() - start}))


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[2] not in ("check", "calibrate"):
        raise SystemExit("guard.py path/to/guard.so check|calibrate")
    (check if sys.argv[2] == "check" else calibrate)(bridge(sys.argv[1]))
