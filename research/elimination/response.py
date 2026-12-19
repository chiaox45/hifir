# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Derive a panel-only solver from the same isolated front driver."""

import sys
from pathlib import Path

from instrument import edit


def generate(path):
    driver = path / "research/replay/stock.cpp"
    source = edit(
        driver.read_text(),
        "  action.probe(n);",
        """
  require(!trace && action.ids.empty(), "use an unmodified off-mode action");
  const auto stride = n * sizeof(double);
  const auto bytes = std::filesystem::file_size("directions.f64");
  require(bytes && bytes % stride == 0 && bytes / stride <= 1024,
          "invalid direction panel");
  std::ifstream directions;
  std::ofstream responses;
  directions.exceptions(std::ios::badbit | std::ios::failbit);
  responses.exceptions(std::ios::badbit | std::ios::failbit);
  directions.open("directions.f64", std::ios::binary);
  responses.open("responses.f64", std::ios::binary);
  for (size_t j = 0; j < bytes / stride; ++j) {
    directions.read(reinterpret_cast<char*>(b.begin()), stride);
    norm(b);
    G.solve(b, x);
    norm(x);
    responses.write(reinterpret_cast<const char*>(x.cbegin()), stride);
  }
  responses.close();
  order_probe::Audit().record(G);
  return 0;""",
    )
    (driver.parent / "response.cpp").write_text(source)


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
