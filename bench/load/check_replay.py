###############################################################################
#                  This file is part of the HIFIR library                     #
###############################################################################
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Recompute first-cycle residuals and decisions without rebuilding factors."""

import argparse
import json
from pathlib import Path

import numpy as np
from replay import STEPS, require, sha
from report import read
from scipy.linalg import norm, qr
from scipy.sparse import csr_matrix


def check_score(event, record):
    """Evaluate squared debt changes directly, without the marginal formula."""
    for j, pred in enumerate(record):
        for name, i in (
            ("actual", j),
            ("wrong", 1 - j),
            ("absolute", j),
            ("ones", 2),
            ("blind", 3),
        ):

            def cost(slot, i=i, name=name):
                amount = event["v" + slot] * event["y" + str(i)]
                absolute = name == "absolute"
                if absolute:
                    amount = abs(amount)
                debt = event[("m" if absolute else "d") + slot + str(i)]
                return debt**2, (amount + debt) ** 2

            before, after = cost("i")
            old, new = cost("o")
            error = abs((after - before) - (new - old) - pred[name])
            require(
                error <= 64 * np.finfo(float).eps * (before + after + old + new),
                "score mismatch",
            )


def audit(path):
    info, scan, changes = read(path)
    with np.load(path / "input.npz") as data:
        a = csr_matrix((data["val"], data["idx"], data["ptr"]), shape=(info["n"],) * 2)
        loads = [*data["d"][:2], *data["extra"]]
    outer = a.astype(np.longdouble) if info.get("mantissa", 52) > 52 else a
    require(
        np.finfo(outer.dtype).nmant == info.get("mantissa", 52),
        "incompatible accumulation",
    )
    native_max = 0.0
    crossings = []
    maximum = 0.0
    checked = 0
    base = {}
    for row in [scan, *changes]:
        t = row["target"]
        if t:
            check_score(row["event"], row["scores"])
        for j, (sol, b) in enumerate(zip(row["solutions"], loads, strict=True)):
            if sol["flag"] == "nonfinite":
                continue
            with np.load(path / f"t{t}_{j}.npz") as data:
                x, W = data["x"], data["W"]
                require(
                    np.array_equal(data["b"], b) and sha(x) == sol["x"],
                    "saved solution",
                )
            native = float(norm(b - a @ x) / norm(b))
            native_max = max(native_max, native)
            if (native <= 1e-10) != (sol["flag"] == "ok"):
                crossings.append([t, j, native, sol["curve"][-1]])
            final = norm((b - outer @ x).astype(float)) / norm(b)
            require(
                abs(final - sol["curve"][-1]) <= 1e-12
                and (final <= 1e-10) == (sol["flag"] == "ok"),
                "true residual",
            )
            require(W.shape == (len(b), min(16, sol["calls"])), "wrong cycle")
            for k in STEPS:
                if k > W.shape[1]:
                    continue
                # Factor each prefix independently. Discard numerically null directions.
                Q, R, _ = qr(W[:, :k], mode="economic", pivoting=True)
                singular = np.linalg.svd(R, compute_uv=False)
                rank = int(
                    np.sum(singular > len(b) * np.finfo(float).eps * singular[0])
                )
                require(rank == sol["diag"][str(k)]["rank"], "invalid image rank")
                Q = Q[:, :rank]
                rho = norm(b - Q @ (Q.T @ b)) / norm(b)
                maximum = max(maximum, abs(rho - sol["curve"][k - 1]))
                if not t:
                    base[j, k] = rho
                elif (j, k) in base:
                    delta = base[j, k] ** 2 - rho**2
                    maximum = max(maximum, abs(delta - sol["diag"][str(k)]["delta"]))
                    checked += 1
    require(maximum <= 1e-10, "independent projection mismatch")
    return {
        "case": path.name,
        "checked": checked,
        "max_error": maximum,
        "max_native_final": native_max,
        "native_crossings": crossings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", type=Path, nargs="+")
    for path in parser.parse_args().paths:
        print(json.dumps(audit(path)))
