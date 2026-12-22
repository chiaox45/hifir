# This file is part of the HIFIR library.
# Copyright (C) 2021 NumGeom Group at Stony Brook University
# SPDX-License-Identifier: AGPL-3.0-or-later
"""Extend the isolated order replay with passive same-factor action probes."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order"))
from overlay import build


def instrument(out):
    build(out)
    path = out / "research/replay/stock.cpp"
    text = path.read_text()
    for marker, replacement in [
        (
            "// Apply the same fixed right inverse",
            """struct Scaled {
  const hif::DefaultHIF& G;
  double c;
  void solve(const Vec& b, Vec& x) const {
    G.solve(b, x);
    for (size_t i = 0; i < x.size(); ++i) x[i] *= c;
  }
};

// Apply the same fixed right inverse""",
        ),
        (
            "      ++steps;",
            """      ++steps;
      // Extra diagnostic applications occur exclusively in the replay pass.
      if constexpr (std::is_same_v<Inverse, Scaled>) {
        double coeff[restart];
        Vec sum(n), dx(n);
        std::fill_n(sum.begin(), n, 0.);
        for (int a = k - 1; a >= 0; --a) {
          coeff[a] = y[a];
          for (int l = a + 1; l < k; ++l) coeff[a] -= R[a][l] * coeff[l];
          coeff[a] /= R[a][a];
          for (size_t l = 0; l < n; ++l) sum[l] += coeff[a] * q[a][l];
        }
        G.solve(sum, dx);
        for (size_t i = 0; i < n; ++i) dx[i] += x[i];
        observe(steps, dx);
      }""",
        ),
        ('Checkpoint{argc == 5 ? "base" : ""}', 'Checkpoint{"base"}'),
        (
            "  order_probe::Audit().record(G);",
            """  order_probe::Audit().record(G);
  // Reuse the solved system's inverse only after its trajectory is complete.
  if (std::filesystem::exists(dir / "images.f64")) {
    const auto bytes = std::filesystem::file_size(dir / "images.f64");
    require(bytes > 0 && bytes % (8 * n) == 0, "invalid probe size");
    std::ifstream images(dir / "images.f64", std::ios::binary);
    Vec image(n), action(n), product(n);
    for (size_t j = 0; j < bytes / (8 * n); ++j) {
      require(bool(images.read(reinterpret_cast<char*>(image.begin()), 8 * n)),
              "short probe");
      require(norm(image) > 0, "empty probe");
      const auto begin = Clock::now();
      G.solve(image, action);
      const auto elapsed = std::chrono::duration<double>(Clock::now() - begin);
      A.multiply(action, product);
      norm(action);
      norm(product);
      order_probe::dump("g" + std::to_string(j) + ".f64", action);
      order_probe::dump("ag" + std::to_string(j) + ".f64", product);
      std::printf("apply %zu %.17g\\n", j, elapsed.count());
    }
    if (std::filesystem::exists(dir / "history")) {
      Vec trial(n);
      for (double c : {1., 2., 1.3}) {
        const auto key = std::to_string(c) + "-";
        std::printf("replay %.17g\\n", c);
        solve(A, Scaled{G, c}, b, trial, Checkpoint{key});
      }
    }
  }""",
        ),
    ]:
        if text.count(marker) != 1:
            raise ValueError(marker)
        text = text.replace(marker, replacement)
    path.write_text(text)


if __name__ == "__main__":
    instrument(Path(sys.argv[1]))
