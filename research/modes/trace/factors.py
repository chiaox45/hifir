# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Factorization only. The scalar block uses the same velocity restriction."""

import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

if not __debug__:
    raise RuntimeError("Replay requires enabled assertions")

base = Path("phase-v").resolve()
n = int(sys.argv[1])
root = Path(sys.argv[2]).resolve()
root.mkdir()
source = base / f"{n}-10000-smooth"
m = (2 * n - 1) ** 2


def read(name, dtype):
    return np.fromfile(source / name, dtype)


A = csr_matrix((read("val.f64", "<f8"), read("col.i32", "<i4"), read("ptr.i64", "<i8")))
K = A[:m, :m]
assert (A[m : 2 * m, m : 2 * m] != K).nnz == 0 and (K != K.T).nnz == 0
case = root / "scalar"
case.mkdir()
for name, x in [
    ("ptr.i64", K.indptr.astype("<i8")),
    ("col.i32", K.indices.astype("<i4")),
    ("val.f64", K.data),
    ("rhs.f64", read("rhs.f64", "<f8")[:m]),
    ("field.u8", read("field.u8", "u1")[:m]),
]:
    x.tofile(case / name)
for name, data in [("scalar", case), ("stokes", source)]:
    for order in ("stock", "auto"):
        out = root / (name + "-" + order)
        out.mkdir()
        with (out / "log").open("w") as stdout, (out / "audit").open("w") as stderr:
            subprocess.run(
                [
                    "/usr/bin/time",
                    "-v",
                    "-o",
                    "timing",
                    Path("isolated/probe").resolve(),
                    data,
                    "trace",
                    order,
                ],
                cwd=out,
                stdout=stdout,
                stderr=stderr,
                check=True,
            )
        lines = (out / "log").read_text().splitlines()
        assert not any(s.startswith(("solve ", "true ", "estimate ")) for s in lines)
        print(
            out,
            [
                s
                for s in lines
                if s.startswith(("pre ", "attempt ", "factor ", "terminal "))
            ],
            flush=True,
        )
