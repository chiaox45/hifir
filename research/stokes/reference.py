# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check an exported system and compare solutions in physical norms."""

import argparse
import json
from pathlib import Path

import numpy as np
from assemble import arguments, inputs, ordered, system
from scipy.sparse.linalg import splu


def solve(A, b):
    """One sparse LU and two corrections using extended residual accumulation."""
    lu = splu(A.tocsc(), permc_spec="COLAMD")
    x = lu.solve(b)
    for _ in range(2):
        r = b - A @ x.astype(np.longdouble)
        x += lu.solve(r.astype(float))
    return x


def residual(A, b, x, field):
    if x.shape != b.shape or not np.all(np.isfinite(x)):
        raise ValueError("invalid solution")
    r = b - A @ x
    rr = b - A @ x.astype(np.longdouble)
    return {
        "rho": np.linalg.norm(r) / np.linalg.norm(b),
        "rho_extended": float(np.linalg.norm(rr) / np.linalg.norm(b)),
        "field_norm": {str(i): np.linalg.norm(r[field == i]) for i in np.unique(field)},
    }


def physical(x, ids, ops):
    M = ops[7]
    full = np.zeros(len(ids))
    full[ids >= 0] = x[ids[ids >= 0]]
    if len(ids) == M.shape[0]:
        return (full,)
    p = full[-M.shape[0] :]
    p -= (M @ p).sum() / M.sum()
    return full[: -len(p)], p


def errors(ops, trial, target):
    def ratio(v, u, a):
        e = v - u
        return np.sqrt((e @ (a @ e)) / (u @ (a @ u)))

    if len(trial) == 1:
        return {"h1": ratio(trial[0], target[0], ops[8])}
    K, M = ops[5], ops[7]
    u, p = target
    du = (trial[0] - u).reshape(2, -1)
    u = u.reshape(2, -1)
    h1 = np.sqrt(sum(e @ (K @ e) for e in du) / sum(v @ (K @ v) for v in u))
    return {"h1": h1, "pressure_l2": ratio(trial[1], p, M)}


def run(args):
    ops, tags = inputs(args)
    A, b, field, ids, exact = ordered(ops, args)
    for name, data, dtype in (
        ("ptr.i64", A.indptr, "<i8"),
        ("col.i32", A.indices, "<i4"),
        ("val.f64", A.data, "<f8"),
        ("rhs.f64", b, "<f8"),
        ("field.u8", field, "u1"),
    ):
        if (args.out / name).read_bytes() != data.astype(dtype).tobytes():
            raise ValueError("input mismatch " + name)
    with np.load(args.out / "map.npz") as meta:
        for k, v in dict(
            nodes=ops[0],
            edges=ops[1],
            cells=ops[2],
            fixed=ops[3],
            ids=ids,
            pin=-1 if args.poisson or args.pin is None else args.pin,
            **tags,
        ).items():
            if not np.array_equal(meta[k], v):
                raise ValueError(k)
    if exact is not None and (args.out / "exact.f64").read_bytes() != exact.astype("<f8").tobytes():
        raise ValueError("discrete solution mismatch")
    def lifted(pin):
        keep = np.arange(len(b)) != ids[2 * len(ops[0]) + pin]
        v = np.zeros_like(b)
        v[keep] = solve(A[keep][:, keep], b[keep])
        return v

    x = lifted(0) if args.pin is None else solve(A, b)
    primary = physical(x, ids, ops)
    report = {"reference": residual(A, b, x, field)}
    if exact is not None:
        report["known"] = errors(ops, primary, physical(exact, ids, ops))
    if args.pin is None:
        y = lifted(ops[7].shape[0] - 1)
        report["alternate"] = residual(A, b, y, field)
        report["gauge"] = errors(ops, physical(y, ids, ops), primary)
    elif not args.poisson:
        other = ops[7].shape[0] - 1 if args.pin == 0 else 0
        C, g, f, j, _ = system(ops, args.load, other, False, args.seed)
        y = solve(C, g)
        report["alternate"] = residual(C, g, y, f)
        report["gauge"] = errors(ops, physical(y, j, ops), primary)
        # Restore the omitted continuity equation from a different pin.
        row = j[2 * len(ops[0]) + args.pin]

        def omitted(v):
            u = physical(v, ids, ops)[0]
            return float(abs(g[row] - (ops[6][args.pin, :] @ u).item()))

        report["reference"]["omitted"] = omitted(x)
    if args.solution:
        v = np.fromfile(args.solution, dtype="<f8")
        report["trial"] = residual(A, b, v, field)
        report["vs_reference"] = errors(ops, physical(v, ids, ops), primary)
        if not args.poisson and args.pin is not None:
            report["trial"]["omitted"] = omitted(v)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solution", type=Path)
    print(json.dumps(run(arguments(parser)), allow_nan=False))
