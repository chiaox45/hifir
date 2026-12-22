///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/order/Paired.hpp
 * \brief Same-factor Stokes controls for the isolated replay probe
 * \author HIFIR contributors

\verbatim
Copyright (C) 2021 NumGeom Group at Stony Brook University

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as published
by the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
\endverbatim

 */
#ifndef _HIF_ORDER_PAIRED_HPP
#define _HIF_ORDER_PAIRED_HPP

namespace {
// Included only in the generated replay translation unit.
struct Checkpoint {
  std::string prefix;
  void        operator()(int step, const Vec& x) const {
    if (prefix.empty()) return;
    std::ofstream f(prefix + std::to_string(step) + ".f64", std::ios::binary);
    f.write(reinterpret_cast<const char*>(x.cbegin()), 8 * x.size());
    f.close();
    require(bool(f), "checkpoint write failed");
  }
};

struct Projected {
  const hif::DefaultHIF& G;
  size_t                 k;
  mutable Vec            tmp;
  double                 project(Vec& v) const {
    long double sum = 0;
    for (size_t i = k; i < v.size(); ++i) sum += v[i];
    const double mean = sum / (v.size() - k);
    for (size_t i = k; i < v.size(); ++i) v[i] -= mean;
    return mean;
  }
  void solve(const Vec& b, Vec& x) const {
    std::copy_n(b.cbegin(), b.size(), tmp.begin());
    const auto before = project(tmp);
    G.solve(tmp, x);
    const auto after = project(x);
    std::cout << "project " << before << " " << after << "\n";
  }
};

struct Lifted {
  const hif::DefaultHIF& G;
  size_t                 k;
  mutable Vec            in, out;
  void                   solve(const Vec& b, Vec& x) const {
    std::copy_n(b.cbegin(), k, in.begin());
    std::copy(b.cbegin() + k + 1, b.cend(), in.begin() + k);
    G.solve(in, out);
    std::copy_n(out.cbegin(), k, x.begin());
    x[k] = 0;
    std::copy(out.cbegin() + k, out.cend(), x.begin() + k + 1);
  }
};

template <class Inverse>
void control(const Matrix& A, const Inverse& inv, const Vec& b) {
  Vec x(b.size());
  std::cout << "control" << std::endl;
  auto start = Clock::now();
  bool ok    = solve(A, inv, b, x, Checkpoint{"control"});
  std::cout << "solve " << ok << " "
            << std::chrono::duration<double>(Clock::now() - start).count()
            << std::endl;
}

void paired(const std::string& mode, const hif::DefaultHIF& G, const Matrix& A,
            const Vec& b, const std::vector<unsigned char>& field,
            const std::vector<std::ptrdiff_t>& ptr, const std::vector<int>& col,
            const std::vector<double>& val) {
  const auto n = b.size();
  size_t     k = 0;
  while (k < n && field[k] < 4) ++k;
  require(
      k && k < n &&
          std::all_of(
              field.begin() + k, field.end(), [](auto i) { return i == 4; }),
      "expected velocity followed by pressure");
  if (mode == "project") {
    control(A, Projected{G, k, Vec(n)}, b);
    return;
  }

  // Require a full companion whose p0 restriction recovers the factor input.
  Path dir(mode);
  auto nz = std::filesystem::file_size(dir / "val.f64") / 8;
  require(nz >= val.size() && nz <= val.size() + 2 * n, "invalid full size");
  auto p    = read_array<std::ptrdiff_t>(dir / "ptr.i64", n + 2);
  auto j    = read_array<int>(dir / "col.i32", nz);
  auto a    = read_array<double>(dir / "val.f64", nz);
  auto rhs  = read_array<double>(dir / "rhs.f64", n + 1);
  auto tags = read_array<unsigned char>(dir / "field.u8", n + 1);
  require(!p[0] && p.back() == std::ptrdiff_t(nz), "invalid offsets");
  Vec load(n + 1);
  for (size_t i = 0; i <= n; ++i) {
    size_t r = i - (i > k);
    require(p[i] >= 0 && p[i] < p[i + 1] && p[i + 1] <= p.back() &&
                tags[i] == (i == k ? 4 : field[r]) && std::isfinite(rhs[i]),
            "invalid full row");
    load[i] = rhs[i];
    if (i != k)
      require(std::abs(rhs[i] - b[r]) <= 1.e-12 * (1 + std::abs(b[r])),
              "load mismatch");
    auto t    = ptr[r];
    int  last = -1;
    for (auto q = p[i]; q < p[i + 1]; ++q) {
      require(
          last < j[q] && size_t(j[q]) <= n && std::isfinite(a[q]) && a[q] != 0,
          "invalid full entry");
      last = j[q];
      if (i == k || size_t(last) == k) continue;
      require(t < ptr[r + 1] && col[t] == last - (size_t(last) > k) &&
                  val[t] == a[q],
              "restriction mismatch");
      ++t;
    }
    require(i == k || t == ptr[r + 1], "short restriction");
  }
  Matrix full(n + 1, p.data(), j.data(), a.data(), true);
  control(full, Lifted{G, k, Vec(n), Vec(n)}, load);
}
}  // namespace
#endif
