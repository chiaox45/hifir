# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Extend the standalone order observer with committed construction arrays."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order"))
from overlay import build, root


def insert(text, marker, code):
    if text.count(marker) != 1:
        raise ValueError(marker)
    return text.replace(marker, code + "\n" + marker)


def capture(out):
    build(out)
    file = out / "research/replay/stock.cpp"
    file.write_text(
        insert(
            file.read_text(),
            "    const double rel = norm(r)",
            """
    if (order_probe::tracing) order_probe::dump("res" + std::to_string(steps), r);""",
        )
    )
    file = Path("src/hif/alg/factor.hpp")
    text = (root / file).read_text()
    text = insert(
        text,
        "  crs_type S;",
        """
  auto save_block = [&](const std::string& name, const auto& block) {
    if (!order_probe::tracing) return;
    const auto key = "c" + std::to_string(cur_level) + name;
    order_probe::dump(key + "ptr", block.ind_start());
    order_probe::dump(key + "ind", block.inds());
    order_probe::dump(key + "val", block.vals());
  };""",
    )
    for name, marker in [
        ("pre", "#ifndef HIF_NO_DROP_LE_UF"),
        ("post", "        U_F = crs_type(U_F2);"),
    ]:
        code = (
            f'        save_block("{name}L", L_E);\n        save_block("{name}U", U_F2);'
        )
        text = insert(text, marker, code)
    text = insert(text, "  if (trace) trace->commit(m, p, q);", '  save_block("S", S);')
    (out / file).write_text(text)


if __name__ == "__main__":
    capture(Path(sys.argv[1]))
