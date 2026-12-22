# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Generate an isolated, instrumented single translation unit from the replay driver."""

import sys
from pathlib import Path

root = Path(__file__).resolve().parents[2]


def build(out):
    out.mkdir()

    def edit(path, *changes):
        source = (root / path).read_text()
        for old, new in changes:
            if source.count(old) != 1:
                raise ValueError((path, old))
            source = source.replace(old, new)
        dest = out / path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(source)

    # Local quoted includes in the umbrella header must resolve the overlay first.
    edit("src/hifir.hpp")
    for path, marker in [
        ("src/hif/alg/Prec.hpp", "  crs_type _L_crs;"),
        ("src/hif/small_scale/QRCP.hpp", "  dense_type                    _mat;"),
        ("src/hif/builder.hpp", "  precs_type              _precs;"),
    ]:
        edit(path, (marker, "  friend struct ::order_probe::Audit;\n" + marker))

    edit(
        "src/hif/pre/driver.hpp",
        (
            "  const size_type m = match_res.second;",
            """  const size_type m = match_res.second;
  order_probe::matching(p, q);
  std::string branch = "skip";""",
        ),
        (
            "    reorder_finalize_perm(p);",
            """    branch = reorder_name;
    if (order_probe::tracing) order_probe::dump("a" + std::to_string(order_probe::attempt) + "order", P);
    reorder_finalize_perm(p);""",
        ),
        (
            "  return m;",
            """  order_probe::ordered(level, m0, m, IsSymm, branch, p, q, s, t, A_crs);
  return m;""",
        ),
    )
    edit(
        "research/replay/stock.cpp",
        (
            '#include "../inverse/Admission.hpp"',
            '''#include "order/Probe.hpp"
#include "inverse/Admission.hpp"''',
        ),
        (
            'require(argc == 3, "stock CASE off|trace");',
            """if (argc == 2 && std::string(argv[1]) == "--self-test") {
    order_probe::exercise<hif::BiPermMatrix<int>, Matrix, Vec>();
    return 0;
  }
  require(argc == 4 || argc == 5, "order CASE off|trace stock|auto|PLAN [project|FULL]");""",
        ),
        (
            "int main(int argc, char** argv) try {",
            '#include "order/Paired.hpp"\nint main(int argc, char** argv) try {',
        ),
        (
            "[](int, const Vec&) {}",
            'Checkpoint{argc == 5 ? "base" : ""}',
        ),
        (
            "  return ok ? 0 : 1;",
            """  if (argc == 5) {
    audit.solve(n + 1);
    paired(argv[4], G, A, b, field, ptr, col, val);
  }
  return ok ? 0 : 1;""",
        ),
        (
            "  hif::HoldTrace t;",
            """  order_probe::tracing = trace;
  const std::string mode = argv[3];
  if (mode == "auto") opts.reorder = hif::REORDER_AUTO;
  else if (mode != "stock") order_probe::plan = mode;
  hif::HoldTrace t;""",
        ),
        (
            "  audit.solve(n);",
            """  if (trace) {
    order_probe::dump("rows", t.row_ids);
    order_probe::dump("cols", t.col_ids);
  }
  audit.solve(n);""",
        ),
        (
            '  std::ofstream out("solution.f64"',
            '''  order_probe::Audit().record(G);
  std::ofstream out("solution.f64"''',
        ),
    )


if __name__ == "__main__":
    build(Path(sys.argv[1]))
