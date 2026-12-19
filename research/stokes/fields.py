# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Recover field counts on each axis of a completed stock event log."""

import json
import sys
from pathlib import Path

import numpy as np


def require(test, reason):
    if not test:
        raise ValueError(reason)


def summarize(case, path):
    fields = np.fromfile(case / "field.u8", dtype="u1")
    n = len(fields)
    # Codes 0,1,2 are replay decisions. 3 is static and 4 already eliminated.
    state = np.full((2, n), 3, dtype=np.uint8)
    attempts = []

    def counts(mask):
        return np.bincount(fields[mask], minlength=6).tolist()

    summaries = []
    terminal = None
    with path.open() as stream:
        for line in stream:
            if line.startswith("attempt "):
                summaries.append(list(map(int, line.split()[1:])))
            elif line.startswith("terminal "):
                terminal = list(map(int, line.split()[1:]))
    require(terminal is not None, "missing trace terminal")
    with path.open() as stream:
        events = (line for line in stream if line.startswith("event "))
        for current, summary in enumerate(summaries):
            level, pivot, retry, incoming, pre, eligible, accepted, diagonal, inverse, commit = (
                summary
            )
            require(pre == eligible and eligible == accepted + diagonal + inverse, "eligibility")
            require(commit == (0 if retry else accepted), "commitment")
            for position in range(eligible):
                attempt, pos, row, col, fr, fc, decision = map(int, next(events).split()[1:])
                require(attempt == current and pos == position, "event order")
                require(0 <= row < n and 0 <= col < n, "ID bounds")
                require(fields[row] == fr and fields[col] == fc, "field identity")
                require(state[0, row] == state[1, col] == 3 and 0 <= decision <= 2, "candidate")
                state[0, row] = state[1, col] = decision
            record = {"level": level, "pivot": pivot, "retry": retry}
            for name, codes in zip(("row", "column"), state):
                totals = np.bincount(codes, minlength=5).tolist()
                require(
                    totals == [accepted, diagonal, inverse, incoming - eligible, n - incoming],
                    "accounting",
                )
                record[name] = {
                    key: counts(codes == k)
                    for k, key in enumerate(("accepted", "diagonal", "inverse", "static"))
                }
                record[name]["committed"] = counts((codes == 0) & (retry == 0))
            attempts.append(record)
            if not retry:
                state[state == 0] = 4
            state[state < 4] = 3
        require(next(events, None) is None, "extra events")
    remaining = [counts(s == 3) for s in state]
    if terminal[0]:
        require(all(sum(a) == terminal[1] for a in remaining), "terminal dimension")
    return {
        "attempts": attempts,
        "surviving_rows": remaining[0],
        "surviving_cols": remaining[1],
        "terminal": terminal,
    }


if __name__ == "__main__":
    print(json.dumps(summarize(*map(Path, sys.argv[1:]))))
