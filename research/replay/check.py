# This file is part of the HIFIR library.
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Check a successful off/trace pair against the original CSR."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix


def records(directory, name):
    with (directory / "log").open() as log:
        return [line.split()[1:] for line in log if line.startswith(name + " ")]


def check(case, off, trace):
    def load(name, dtype="<f8"):
        return np.fromfile(case / name, dtype=dtype)

    b = load("rhs.f64")
    field = load("field.u8", "u1")
    A = csr_matrix((load("val.f64"), load("col.i32", "<i4"), load("ptr.i64", "<i8")),
                   shape=(len(b), len(b)))
    for key in ("true", "estimate"):
        if not records(off, key) or records(off, key) != records(trace, key):
            raise ValueError(key)
    if records(off, "factor")[0][:2] != records(trace, "factor")[0][:2]:
        raise ValueError("factor counts")
    for path in (off, trace):
        if records(path, "solve")[0][0] != "1":
            raise ValueError("unsuccessful solve")
    if (off / "solution.f64").read_bytes() != (trace / "solution.f64").read_bytes():
        raise ValueError("solution mismatch")
    x = np.fromfile(off / "solution.f64", dtype="<f8")
    r = b - A @ x
    residual = np.linalg.norm(r) / np.linalg.norm(b)
    if not residual <= 1e-9:
        raise ValueError("original residual")
    print(json.dumps(dict(relative=residual, absolute_by_field={
        str(i): float(np.linalg.norm(r[field == i])) for i in np.unique(field)
    }), allow_nan=False))


if __name__ == "__main__":
    check(*map(Path, sys.argv[1:]))
