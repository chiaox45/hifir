# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
import subprocess
import sys
from pathlib import Path

import numpy as np
from basis import fixed, read, sha

root = Path("150-10000-A")
target = np.stack([read(fixed / f"amd-{k}.i32", "<i4") for k in "pq"], axis=1)
m = 178802
todo = []


def check(p):
    for f in sorted(p.glob("a*rp")):
        if f.name != "a1rp":
            continue
        current = np.stack([read(p / f"a1{k}", "<i4") for k in "pq"], axis=1)
        pre = next(l for l in (p / "log").open() if l.startswith("pre "))
        assert pre.split()[-3:] == ["201603", "201603", "178802"]
        idx = np.argsort(current[:, 0])[target[:, 0]]
        assert np.array_equal(np.sort(idx[:m]), np.arange(m))
        bad = np.flatnonzero(np.any(current[idx] != target, axis=1))
        if len(bad):
            raise ValueError((str(p), "matched pair", bad[0]))
        bad = np.flatnonzero(np.any(current[m:] != target[m:], axis=1))
        if len(bad):
            raise ValueError((str(p), "static tail", bad[0] + m))
        return np.count_nonzero(idx != np.arange(len(idx)))
    raise ValueError(p)


reasons = []
for arm in "BRS":
    p = root / (arm + "-stock-" + ("calid" if arm == "B" else "nat"))
    assert (p / "complete").exists()
    try:
        delta = check(p)
    except ValueError as error:
        reasons.append(str(error))
        continue
    print(p, delta, flush=True)
    if delta:
        todo.append(arm)
if reasons:
    print("Ineligible. Common order omitted.", reasons, flush=True)
    sys.exit(0)
for arm in todo:
    subprocess.run(["bash", "execute", f"{root}:{arm}:stock:common"], check=True)
    p = root / (arm + "-stock-common")
    a = root / (arm + "-stock-nat")
    for key in ("mp", "mq", "s", "t", "p", "q"):
        assert sha(p / ("a1" + key)) == sha(a / ("a1" + key))
    for k in "pq":
        assert sha(p / f"a1r{k}") == sha(fixed / f"amd-{k}.i32")
