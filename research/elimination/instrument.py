# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Apply read-only front hooks to an isolated order probe, real general kernel."""

import sys
from pathlib import Path

research = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(research / "order"))
from overlay import build


def edit(text, needle, replacement):
    if text.count(needle) != 1:
        raise ValueError(needle)
    return text.replace(needle, replacement)


def generate(dest):
    build(dest)
    for name in ("factor", "pivot_factor"):
        path = Path("src/hif/alg") / (name + ".hpp")
        text = (research.parent / path).read_text()
        for side, (axis, original, vec, norm) in enumerate(
            [("p", "row", "l", "l"), ("q", "col", "ut", "ut")]
        ):
            block = "LU"[side]
            num = (
                f"apply_num_dropping(tau_{block}, std::abs(k_{norm}) * kappa_d, {vec});"
            )
            text = edit(
                text,
                num,
                f"""if (trace) front_probe::front.begin(
        {vec}, [&](size_t i) {{
          return trace->{original}_ids.at(i < n ? {axis}[i] : {axis.upper()}[i]);
        }}, trace->attempts.size()-1, step, {side});
    {num}
    if (trace) front_probe::front.mark({vec}, false);""",
            )
            sort = f"{vec}.sort_indices();"
            if name == "factor" and not side:
                sort = "      " + sort + '\n      Crout_info("  l sizes'
            text = edit(
                text,
                sort,
                f"if (trace) front_probe::front.mark({vec}, true);\n    " + sort,
            )
        (dest / path).write_text(text)
    driver = dest / "research/replay/stock.cpp"
    text = edit(
        driver.read_text(),
        '#include "order/Probe.hpp"',
        '#include "elimination/Front.hpp"\n#include "order/Probe.hpp"',
    )
    text = edit(
        text,
        "auto i = e.candidate.row",
        """std::cout << "bounds " << e.candidate.step << " " << e.limit
                << " " << e.lower.estimate << " " << e.upper.estimate << "\\n";
      auto i = e.candidate.row""",
    )
    text = edit(
        text,
        "  double setup =",
        """  if (front_probe::front.stream.is_open()) front_probe::front.stream.close();
  double setup =""",
    )
    text = edit(
        text,
        "  audit.solve(n);",
        """  audit.solve(n);
  Action action(G, n);
  action.probe(n);""",
    )
    text = edit(text, "bool ok = solve(A, G,", "bool ok = solve(A, action,")
    text = edit(
        text, "const hif::DefaultHIF& G, const Vec& b", "const Action& G, const Vec& b"
    )
    text = edit(
        text,
        "// Apply the same",
        '#include "elimination/Action.inc"\n// Apply the same',
    )
    text = edit(
        text,
        "    const double rel =",
        """    order_probe::dump("residual" + std::to_string(steps), r);
    const double rel =""",
    )
    driver.write_text(text)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
