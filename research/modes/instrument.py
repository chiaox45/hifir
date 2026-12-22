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
  const Vec* left = nullptr;
  const Vec* right = nullptr;
  bool capture = true;
  void solve(const Vec& b, Vec& x) const {
    G.solve(b, x);
    if (c != 1.)
      for (size_t i = 0; i < x.size(); ++i) x[i] *= c;
    if (left) {
      const double t = hif::inner(b, right->cbegin());
      for (size_t i = 0; i < x.size(); ++i) x[i] += t * (*left)[i];
    }
  }
};

// Apply the same fixed right inverse""",
        ),
        (
            "      ++steps;",
            """      ++steps;
      // Extra diagnostic applications occur exclusively in the replay pass.
      if constexpr (std::is_same_v<Inverse, Scaled>) if (G.capture) {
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
    if (std::filesystem::exists(dir / "arms.f64")) {
      auto raw = read_array<double>(dir / "arms.f64", 5 * n);
      Vec u(n), a(n), sham(n), left(n), target(n), temp(n), trial(n);
      std::copy_n(raw.data(), n, u.begin());
      std::copy_n(raw.data() + n, n, a.begin());
      std::copy_n(raw.data() + 2 * n, n, sham.begin());
      for (char id : std::string("BRSC")) {
        const std::string key(1, id);
        const auto begin = Clock::now();
        if (id != 'B') {
          G.solve(id == 'C' ? a : u, temp);
          for (size_t i = 0; i < n; ++i)
            left[i] = raw[(id == 'C' ? 4 : 3) * n + i] - temp[i];
        }
        Scaled arm{G, 1., id == 'B' ? nullptr : &left,
                   id == 'S' ? &sham : (id == 'C' ? &a : &u), false};
        const auto setup = std::chrono::duration<double>(Clock::now() - begin);
        if (id != 'B') order_probe::dump(key + "left", left);
        std::printf("arm %c %.17g\\n", id, setup.count());
        for (const auto& v : {&u, &a, &sham, &b}) {
          arm.solve(*v, target);
          const std::string which = v == &u ? "u" : v == &a ? "a" : v == &b ? "b" : "s";
          order_probe::dump(key + which, target);
        }
        const auto t0 = Clock::now();
        for (int i = 0; i < 100; ++i) arm.solve(b, target);
        const auto apply = std::chrono::duration<double>(Clock::now() - t0).count() / 100;
        const auto t1 = Clock::now();
        const bool passed = solve(A, arm, b, trial, [](int, const Vec&) {});
        const auto dt = std::chrono::duration<double>(Clock::now() - t1).count();
        std::printf("elapsed %c %d %.17g %.17g\\n", id, int(passed), apply, dt);
        order_probe::dump(key + "final", trial);
        arm.capture = true;
        solve(A, arm, b, trial, Checkpoint{key + "-"});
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
