# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Measure one original-order, pressure-pinned square trace."""

import json
import sys
from pathlib import Path

import numpy as np
from actions import Pressure, Solve, equal, hierarchy, lines, ratio, require
from choices import original
from numpy.linalg import norm
from verify import parity, verify

GROUPS = ("site", "band", "ordinary", "random", "whole")


def probes(size, indices):
    if indices is None:
        return np.random.Generator(np.random.PCG64(41825)).choice(
            [-1.0, 1.0], size=(size, 32)
        )
    x = np.zeros((size, len(indices)))
    x[indices, np.arange(len(indices))] = 1
    return x


def energy(a, ids, mask, key):
    result = {}
    seen = np.zeros(len(ids), bool)
    for r in range(3):
        keep = np.isin(ids, mask[f"{key}_r{r}"])
        require(not (keep & seen).any(), "duplicate")
        seen |= keep
        result[str(r)] = [norm(a[keep & (mask["field"][ids] == j)]) for j in range(5)]
    result["outside"] = norm(a[~seen])
    return result


def summary(reference, error):
    return {"ref": norm(reference), "abs": norm(error), "rel": ratio(error, reference)}


def attribution(parts, err, ref):
    closure = ratio(sum(parts.values()) - err, ref)
    require(closure <= 1e-10, ("attribution", closure))
    stack = np.stack([v.ravel() for v in parts.values()])
    return {
        "closure": closure,
        "names": list(parts),
        "gram": (stack @ stack.T).tolist(),
        "lengths": {k: norm(v) for k, v in parts.items()},
        "coupling": norm(sum(v for k, v in parts.items() if k.startswith("coupling"))),
        "drop": norm(sum(v for k, v in parts.items() if k.startswith("drop"))),
    }


def measure_first(step, pressure, mask, key, nu):
    local = key != "whole"
    ii = mask[key] - 1 if local else None
    basis = probes(len(pressure.pr), ii)
    raw = []
    for start in range(0, basis.shape[1], 16):
        p = basis[:, start : start + 16]
        direct, actual = pressure.compare(p)
        x = np.zeros((len(step.cols), p.shape[1]))
        x[pressure.pc] = p
        ref = step.exact(x)
        raw.append(
            dict(
                common=direct,
                defect=actual - direct,
                first=ref,
                delta=step.actual(x) - ref,
                **step.components(x),
            )
        )
    data = {k: np.hstack([v[k] for v in raw]) for k in raw[0]}
    d = data.pop("defect")
    ref = data.pop("common")
    delta = data.pop("delta")
    first = data.pop("first")
    out = {
        "common": summary(ref, d),
        "first": summary(first, delta),
        "terms": attribution(data, delta, first),
    }
    exports = {}
    if local:
        out["common"]["rings"] = energy(d, np.arange(nu, nu + len(d)), mask, key)
        out["first"]["rings"] = energy(delta, step.rows, mask, key)
        sub = pressure.pr[ii]
        exports[key] = -delta[sub]
        exports[key + "_ids"] = ii + 1
        out["block"] = summary(first[sub], delta[sub])
        out["off_block"] = norm(np.delete(delta, sub, axis=0))
    exports[key + "_common_error"] = d
    exports[key + "_common_ref"] = ref
    exports[key + "_first_error"] = delta
    return out, exports


def inherited(a, step, mask):
    """Re-eliminate the union of all preceding and current pivots from A."""
    ids = np.arange(a.shape[0])
    r, c = [np.setdiff1d(ids, i) for i in (step.rows, step.cols)]
    h = Solve(a[r][:, c])
    f = a[r][:, step.cols]
    e = a[step.rows][:, c]
    z = a[step.rows][:, step.cols]
    rand = probes(len(ids), None)
    result = {}
    for key in GROUPS:
        x = rand[step.cols].copy()
        if key != "whole":
            x[~np.isin(step.cols, mask[key + "_r0"])] = 0
        count = int(np.count_nonzero(x[:, 0]))
        if not count:
            result[key] = {"count": 0}
            continue
        ref = step.exact(x)
        full = z @ x - e @ h(f @ x)
        delta = step.actual(x) - ref
        prev = ref - full
        result[key] = {
            "count": count,
            "local": summary(ref, delta),
            "inherited": summary(full, prev),
            "total": summary(full, delta + prev),
            "dot": np.vdot(prev, delta),
            "terms": attribution(step.components(x), delta, ref),
        }
    return {"actions": result, "cumulative_residual": h.worst}


def main(case, baseline, path, masks):
    a = original(case)
    nu = int(np.sum(np.fromfile(case / "field.u8", "u1") != 4))
    n = a.shape[0]
    with np.load(masks) as table:
        mask = dict(table)
    equal(mask["field"], np.fromfile(case / "field.u8", "u1"))
    with np.load(case / "map.npz") as mesh:
        equal(mesh["pin"], 0)
        equal(mesh["ids"][-(n - nu) :], np.arange(nu, n))
    parity(baseline, path)
    report = verify(case, path, np.arange(n), 3 if "auto" in baseline.name else 1)
    require(all(a["pivot"] == 0 for a in report["attempts"]), "pivoting")
    output = {
        "branch": [a["branch"] for a in report["attempts"]],
        "levels": [],
        "residuals": {},
    }
    for it, _, rho in lines(path, "true"):
        r = np.fromfile(path / ("res" + it), "<f8")
        np.testing.assert_allclose(
            norm(r) / norm(np.fromfile(case / "rhs.f64", "<f8")), float(rho), rtol=1e-10
        )
        output["residuals"][it] = {
            "norm": norm(r),
            "pressure": norm(r[nu:]),
            "rings": {k: energy(r, np.arange(n), mask, k) for k in GROUPS[:-1]},
        }
    for j, step in enumerate(hierarchy(path, a), 1):
        v = {
            "level": j,
            "m": step.h.a.shape[0],
            "tail": len(step.rows),
            "pressure": [int(np.sum(ids >= nu)) for ids in (step.rows, step.cols)],
            "tails": step.drops,
            "closure": step.closure,
        }
        if j == 1:
            compare = Pressure(a, nu, step)
            repairs = {}
            arrays = {"rows": step.rows, "cols": step.cols}
            v["actions"] = {}
            for key in GROUPS:
                metrics, exports = measure_first(step, compare, mask, key, nu)
                v["actions"][key] = metrics
                for k, val in exports.items():
                    (repairs if k in GROUPS or k.endswith("_ids") else arrays)[k] = val
                print(
                    key, metrics["common"]["rel"], metrics["first"]["rel"], flush=True
                )
            v.update(
                two_stage=compare.agreement,
                unscaled_residual=compare.unscaled,
                velocity_residual=compare.velocity.worst,
                K_residual=compare.k.worst,
            )
            del compare
            np.savez(path / "actions.npz", **arrays)
            np.savez(path / "repair.npz", **repairs)
        else:
            v.update(inherited(a, step, mask))
        v.update(H_residual=step.h.worst)
        output["levels"].append(v)
        print(j, v["tails"], v["H_residual"], flush=True)
        del step
    (path / "metrics.json").write_text(
        json.dumps(output, allow_nan=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
