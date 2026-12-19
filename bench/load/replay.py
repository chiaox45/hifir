###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""One fixed matrix, four setup probes and independent single-column replays."""

import argparse
import hashlib
import json
import resource
from pathlib import Path
from time import perf_counter as now

import guard
import numpy as np
from numpy.linalg import lstsq, norm
from scipy.sparse import csr_matrix, diags, kronsum

STEPS = (1, 2, 4, 8, 16)
EXTRA = {
    "event": "attempt slot col pivot out in vo vi threshold retained candidates "
    + " ".join(f"{k}{j}" for j in range(4) for k in ("y", "do", "di", "mo", "mi")),
    "schur": "attempt nnz p1 p2 v1 v2",
    "map": None,
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(x):
    return hashlib.sha256(np.ascontiguousarray(x)).hexdigest()


def inputs(side, case):
    if side is not None:
        require(1 < side <= 256, "invalid grid size")
        d = diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(side, side))
        a = kronsum(d, d, format="csr")
        a.sort_indices()
        return a, np.full(side**2, 5, dtype=np.uint8), []

    def read(name, dtype):
        path = case / name
        require(path.stat().st_size % np.dtype(dtype).itemsize == 0, "partial array")
        return np.fromfile(path, dtype=dtype)

    f = read("field.u8", "u1")
    b = read("rhs.f64", "<f8")
    n = len(f)
    require(0 < n <= 65536 and set(f) == set(range(5)), "invalid mixed fields")
    require(len(b) == n and np.isfinite(b).all() and norm(b) > 0, "invalid RHS")
    ptr, col, val = (
        read("ptr.i64", "<i8"),
        read("col.i32", "<i4"),
        read("val.f64", "<f8"),
    )
    require(len(ptr) == n + 1 and ptr[-1] == len(col) == len(val), "CSR size")
    require(np.all(np.isfinite(val)) and not np.any(val == 0), "CSR values")
    a = csr_matrix((val, col, ptr), shape=(n, n))
    a.check_format(full_check=True)
    require(a.has_canonical_format, "CSR not sorted and unique")
    return a, f, [b]


def stream(seed):
    return np.random.Generator(np.random.PCG64(seed))


def probes(seed, n):
    mag = abs(stream(seed).standard_normal(n))
    mag /= norm(mag)

    def signs(offset):
        return stream(seed + offset).choice([-1.0, 1.0], n)

    pair = [mag * signs(i) for i in (1, 2)]
    require(abs(pair[0] @ pair[1]) < 1 - 1e-12, "degenerate twins")
    return np.array([*pair, np.ones(n) / np.sqrt(n), signs(3) / np.sqrt(n)])


def sample(seed, size):
    ids = stream(seed + 4).choice(size, min(8, size), replace=False)
    return sorted(int(i) + 1 for i in ids)


def scores(e):
    """Use only one prefix event. The other twin supplies the wrong score."""

    def gain(j, absolute=False):
        def cost(slot):
            x = e["v" + slot] * e[f"y{j}"]
            if absolute:
                x = abs(x)
            return x * (x + 2 * e[("m" if absolute else "d") + slot + str(j)])

        return cost("i") - cost("o")

    values = [
        {
            "actual": gain(j),
            "wrong": gain(1 - j),
            "absolute": gain(j, True),
            "ones": gain(2),
            "blind": gain(3),
            "magnitude": e["vi"] ** 2 - e["vo"] ** 2,
        }
        for j in range(2)
    ]
    require(all(np.isfinite(list(v.values())).all() for v in values), "invalid score")
    return values


def solve(a, g, b, field, reference, save):
    """Two-pass right Arnoldi with retained corrections and true restart residuals."""
    start = now()
    work = verify = diagnose = 0.0
    calls = g.calls
    x = np.zeros_like(b)
    r = b.copy()
    beta = norm(b)
    curve = []
    small = []
    diag = {}
    base = {}
    first = []
    while True:
        q = [r / norm(r)]
        h = np.zeros((17, 16))
        t = np.zeros(17)
        t[0] = norm(r)
        z = []
        for j in range(16):
            tic = now()
            z.append(g(q[j]))
            work += now() - tic
            w = (a @ z[-1]).astype(np.float64, copy=False)
            if not np.isfinite(w).all():
                return {
                    "flag": "nonfinite",
                    "calls": g.calls - calls,
                    "curve": curve,
                    "diag": diag,
                    "apply_s": work,
                    "verify_s": verify,
                    "diagnostic_s": diagnose,
                    "all_s": now() - start,
                }, base
            scale = norm(w)
            if len(curve) < 16:
                first.append(w.copy())
            for _ in range(2):
                for i, v in enumerate(q):
                    coeff = v @ w
                    h[i, j] += coeff
                    w -= v * coeff
            tail = norm(w)
            h[j + 1, j] = tail
            k = j + 1
            H = h[: k + 1, :k]
            y = lstsq(H, t[: k + 1], rcond=None)[0]
            trial = (x + np.column_stack(z).astype(a.dtype, copy=False) @ y).astype(
                np.float64, copy=False
            )
            tic = now()
            res = (b - a @ trial).astype(np.float64, copy=False)
            rho = float(norm(res) / beta)
            verify += now() - tic
            require(np.isfinite(rho), "invalid true residual")
            curve.append(rho)
            small.append(float(norm(t[: k + 1] - H @ y) / beta))
            if len(curve) == k and k in STEPS:
                tic = now()
                W = np.column_stack(first)
                direct = float(norm(b - W @ lstsq(W, b, rcond=None)[0]) / beta)
                U = guard.basis(W)
                require(
                    abs(direct - rho) <= 1.0e-10,
                    f"image mismatch at {k}: {direct}, {rho}",
                )
                info = {"direct": direct, "rank": U.shape[1]}
                if reference is None:
                    base[k] = (U, rho)
                elif k in reference:
                    V, ref = reference[k]
                    info.update(
                        distance=guard.distance(U, V), delta=ref * ref - rho * rho
                    )
                    info["lead_change"] = info["delta"] - (
                        diag[1]["delta"] if k > 1 else info["delta"]
                    )
                diag[k] = info
                diagnose += now() - tic
            if rho <= 1e-10:
                flag = "ok"
            elif tail <= 64 * np.finfo(float).eps * scale:
                flag = "breakdown"
            elif len(curve) == 96:
                flag = "limit"
            else:
                q.append(w / tail)
                continue
            require(g.calls - calls == len(curve), "unexpected application count")
            if save is not None:
                np.savez(save, b=b, W=np.column_stack(first), x=trial)
            fields = {str(i): float(norm(res[field == i])) for i in np.unique(field)}
            return {
                "curve": curve,
                "hessenberg": small,
                "flag": flag,
                "diag": diag,
                "calls": len(curve),
                "apply_s": work,
                "verify_s": verify,
                "diagnostic_s": diagnose,
                "all_s": now() - start,
                "x": sha(trial),
                "field_norms": fields,
            }, base
        x, r = trial, res


def verify_maps(data, n):
    hashes = []
    live = np.arange(n)
    rows = cols = live
    maps = data.pop("map")
    for level, packed in zip(data["level"], maps, strict=True):
        r, c = divmod(packed.astype(np.int64), n)
        require(
            np.array_equal(np.sort(r), np.sort(rows))
            and np.array_equal(np.sort(c), np.sort(cols)),
            "lost original IDs",
        )
        m = int(level["m"])
        rows, cols = r[m:], c[m:]
        hashes.append(sha(packed))
    require(len(rows) == data["factor"][0]["terminal"], "terminal dimensions")
    return hashes


def parity(row):
    data = row["data"]
    return (
        row["actions"],
        row["maps"],
        row["pattern"],
        data["level"],
        [data["factor"][0][k] for k in ("nnz", "terminal", "rank")],
        [(s.get("x"), s["curve"], s["flag"], s["calls"]) for s in row["solutions"]],
    )


def compare_edit(row, events, stock, p, p0, n):
    """Check original IDs and the entire event prefix, including rejected attempts."""
    target = row["target"]
    e = stock["pool"][target - 1]
    require(events[:target] == stock["pool"][:target], "prefix drift")
    data = row["data"]
    (ex,) = data["exchange"]
    for key, source in zip(
        ("attempt", "col", "pivot_row", "removed", "restored", "out_value", "in_value"),
        ("attempt", "col", "pivot", "out", "in", "vo", "vi"),
        strict=True,
    ):
        require(ex[key] == e[source], "exchange drift")
    require(sum(a["swaps"] for a in data["pass"]) == 1, "multiple edits")
    attempt = int(e["attempt"])
    a = data["attempt"][attempt]
    level = int(a["level"])

    def prior(records):
        return [s for s in records if s["attempt"] < attempt]

    require(
        prior(data["schur"]) == prior(stock["data"]["schur"]), "earlier Schur change"
    )
    donor = (level, int(e["col"] * n + e["out"]))
    recv = (level, int(e["col"] * n + e["in"]))
    committed = bool(a["committed"]) and not a["retry"]
    # A retry may independently keep either endpoint under pivoting.
    if committed:
        require(
            donor not in p and (recv in p) == bool(ex["in_in_block"]), "stored edit"
        )
    if stock["data"]["attempt"][attempt]["committed"]:
        require(recv not in p0, "stock retained omitted entry")
    row.update(
        event=e,
        scores=stock["predictions"][str(target)],
        committed=committed,
        donor_stock=donor in p0,
        restored_in_factor=recv in p,
        L_added=len(p - p0),
        L_removed=len(p0 - p),
        schur_changed=data["schur"] != stock["data"]["schur"],
    )


def run(lib, out, seed, side, case, wide=False):
    start = now()
    a, field, extra = inputs(side, case)
    # Always pass original FP64 CSR to HIF. Only outer products may use
    # wider accumulation, rounded to FP64 before Arnoldi or verification.
    if wide:
        require(np.finfo(np.longdouble).nmant > 52, "wide accumulation unavailable")
    outer = a.astype(np.longdouble) if wide else a
    n = len(field)
    tic = now()
    d = probes(seed, n)
    preparation = now() - tic
    loads = [*d[:2], *extra]
    out.mkdir()
    np.savez(
        out / "input.npz",
        ptr=a.indptr,
        idx=a.indices,
        val=a.data,
        d=d,
        field=field,
        extra=extra,
    )

    def emit(record):
        with (out / "records.jsonl").open("a") as f:
            print(json.dumps(record, allow_nan=False), file=f)

    emit(
        {
            "seed": seed,
            "mantissa": np.finfo(outer.dtype).nmant,
            "n": n,
            "side": side,
            "probe_s": preparation,
            "numpy": np.__version__,
            "hashes": list(map(sha, [a.indptr, a.indices, a.data, field, *d, *extra])),
        }
    )
    refs = [None] * len(loads)
    targets = [-3, -2, -1, 0]
    for target in targets:
        tick = now()
        with guard.build(lib, a, (), d, False, target=target) as (g, h):
            setup = now() - tick
            data, p = guard.inspect(lib, h, EXTRA)
            events = data.pop("event")
            actions = [sha(g(u)) for u in d]
            row = {
                "target": target,
                "setup_s": setup,
                "data": data,
                "actions": actions,
                "solutions": [],
                "maps": verify_maps(data, n),
                "pattern": sha(np.asarray(sorted(p), dtype="<i8")),
            }
            if target == 0:
                require(not data["exchange"], "scan edited stock")
                tic = now()
                selected = sample(seed, len(events))
                row.update(
                    pool=events,
                    sample=selected,
                    predictions={str(t): scores(events[t - 1]) for t in selected},
                )
                row["scoring_s"] = now() - tic
                targets.extend(selected)
                stock, p0 = row, p
            elif target > 0:
                compare_edit(row, events, stock, p, p0, n)
            for j, b in enumerate(loads):
                save = out / f"t{target}_{j}.npz" if target >= 0 else None
                result, base = solve(outer, g, b, field, refs[j], save)
                if target == 0:
                    refs[j] = base
                row["solutions"].append(result)
            require(
                g.calls == 4 + sum(s["calls"] for s in row["solutions"]),
                "action ledger",
            )
            row.update(
                rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                all_s=now() - tick,
                elapsed=now() - start,
            )
            emit(row)
            if target == -2:
                off = parity(row)
            if target in (-1, 0):
                require(parity(row) == off, "trace/scan mismatch")
    (out / "complete").write_text(str(len(targets)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument(
        "--wide-products",
        action="store_true",
        help="accumulate outer products in long double, keep FP64 iterates",
    )
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--side", type=int)
    group.add_argument("--case", type=Path)
    args = parser.parse_args()
    run(
        guard.bridge(str(args.library.resolve())),
        args.out,
        args.seed,
        args.side,
        args.case,
        args.wide_products,
    )
