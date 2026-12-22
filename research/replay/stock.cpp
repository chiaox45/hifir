///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/replay/stock.cpp
 * \brief Bounded stock replay of an assembled real linear system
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
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

#include "../inverse/Admission.hpp"
#include "hifir.hpp"

namespace {
using Vec                = hif::Array<double>;
using Matrix             = hif::CRS<double, int>;
using Clock              = std::chrono::steady_clock;
using Path               = std::filesystem::path;
constexpr int    restart = 30, limit = 300;
constexpr double tol = 1e-9;

void require(bool ok, const char* what) {
  if (!ok) throw std::runtime_error(what);
}
template <class T>
std::vector<T> read_array(Path path, size_t n) {
  require(std::filesystem::file_size(path) == n * sizeof(T),
          "bad array length");
  std::vector<T> a(n);
  std::ifstream  f(path, std::ios::binary);
  require(bool(f.read(reinterpret_cast<char*>(a.data()), n * sizeof(T))),
          "short input");
  return a;
}

double norm(const Vec& v) {
  double s = hif::norm2(v);
  require(std::isfinite(s), "invalid norm");
  return s;
}

// Apply the same fixed right inverse to each basis vector and cycle update.
template <class Inverse, class Observer>
bool solve(const Matrix& A, const Inverse& G, const Vec& b, Vec& x,
           Observer observe) {
  const auto   n     = b.size();
  const double scale = norm(b);
  require(scale > 0, "zero load");
  Vec r(n), w(n), z(n);
  std::copy_n(b.cbegin(), n, r.begin());
  std::fill_n(x.begin(), n, 0.);
  std::vector<Vec> q;
  for (int i = 0; i <= restart; ++i) q.emplace_back(n);
  int steps = 0, calls = 0;
  while (steps < limit) {
    double R[restart + 1][restart]    = {}, c[restart], s[restart],
                       y[restart + 1] = {norm(r)};
    for (size_t i = 0; i < n; ++i) q[0][i] = r[i] / y[0];
    int k = 0;
    for (int j = 0; j < restart && steps < limit; ++j) {
      G.solve(q[j], z);
      ++calls;
      A.multiply(z, w);
      for (int pass = 0; pass < 2; ++pass)
        for (int i = 0; i <= j; ++i) {
          double t = hif::inner(w, q[i].cbegin());
          R[i][j] += t;
          for (size_t l = 0; l < n; ++l) w[l] -= t * q[i][l];
        }
      double h = norm(w);
      if (h > 0 && j + 1 < restart)
        for (size_t l = 0; l < n; ++l) q[j + 1][l] = w[l] / h;
      for (int i = 0; i < j; ++i) {
        double a = R[i][j], d = R[i + 1][j];
        R[i][j]     = c[i] * a + s[i] * d;
        R[i + 1][j] = -s[i] * a + c[i] * d;
      }
      double rho = std::hypot(R[j][j], h);
      require(rho > 0 && std::isfinite(rho), "Arnoldi breakdown");
      c[j]     = R[j][j] / rho;
      s[j]     = h / rho;
      R[j][j]  = rho;
      y[j + 1] = -s[j] * y[j];
      y[j] *= c[j];
      k = j + 1;
      ++steps;
      double estimate = std::abs(y[k]) / scale;
      std::cout << "estimate " << steps << " " << estimate << "\n";
      if (estimate <= tol || h == 0) break;
    }
    std::fill_n(w.begin(), n, 0.);
    for (int j = k - 1; j >= 0; --j) {
      for (int l = j + 1; l < k; ++l) y[j] -= R[j][l] * y[l];
      y[j] /= R[j][j];
      for (size_t l = 0; l < n; ++l) w[l] += y[j] * q[j][l];
    }
    G.solve(w, z);
    ++calls;
    for (size_t i = 0; i < n; ++i) x[i] += z[i];
    A.multiply(x, r);
    for (size_t i = 0; i < n; ++i) r[i] = b[i] - r[i];
    const double rel = norm(r) / scale;
    std::cout << "true " << steps << " " << calls << " " << rel << "\n";
    observe(steps, x);
    if (rel <= tol) return true;
  }
  return false;
}
}  // namespace

int main(int argc, char** argv) try {
  require(argc == 3, "stock CASE off|trace");
  Path dir   = argv[1];
  bool trace = std::string(argv[2]) == "trace";
  require(trace || std::string(argv[2]) == "off", "unknown mode");
  using namespace prefix_audit;
  rlimit lim{};
  require(!getrlimit(RLIMIT_AS, &lim) && lim.rlim_cur <= 12 * GiB,
          "set virtual memory limit");
  auto n  = std::filesystem::file_size(dir / "rhs.f64") / 8;
  auto nz = std::filesystem::file_size(dir / "val.f64") / 8;
  require(n > 0 && n <= 250000 && nz >= n && nz <= 50000000,
          "unsupported size");
  audit.stage       = lim.rlim_cur;
  audit.dense_limit = (n <= 50176 ? 64 : 512) * MiB;
  audit.expected = audit.n = n;
  audit.z                  = nz;
  audit.check("input", [&](Request& r) {
    r.sparse("csr", nz);
    r.arrays("vectors", 12, n + 1, 8);
  });
  auto ptr   = read_array<std::ptrdiff_t>(dir / "ptr.i64", n + 1);
  auto col   = read_array<int>(dir / "col.i32", nz);
  auto val   = read_array<double>(dir / "val.f64", nz);
  auto rhs   = read_array<double>(dir / "rhs.f64", n);
  auto field = read_array<unsigned char>(dir / "field.u8", n);
  require(ptr.front() == 0 && ptr.back() == std::ptrdiff_t(nz), "bad offsets");
  for (size_t i = 0; i < n; ++i) {
    require(ptr[i] < ptr[i + 1] && ptr[i + 1] <= ptr.back() && field[i] <= 5 &&
                std::isfinite(rhs[i]),
            "invalid row");
    int last = -1;
    for (auto j = ptr[i]; j < ptr[i + 1]; ++j) {
      require(col[j] > last && size_t(col[j]) < n && std::isfinite(val[j]) &&
                  val[j] != 0,
              "invalid entry");
      last = col[j];
    }
  }
  Matrix A(n, ptr.data(), col.data(), val.data(), true);
  Vec    b(n), x(n);
  std::copy_n(rhs.data(), n, b.begin());
  hif::DefaultHIF G;
  auto            opts = hif::DEFAULT_PARAMS;
  opts.threads         = 1;
  opts.verbose         = 0;
  hif::HoldTrace t;
  t.dense_bytes = audit.dense_limit;
  std::cout.exceptions(std::ios::failbit | std::ios::badbit);
  std::cout << std::setprecision(17);
  if (trace)
    t.observe = [&](const hif::InverseEvent& e) {
      auto i = e.candidate.row, j = e.candidate.col;
      std::cout << "event " << e.attempt << " " << e.position << " " << i << " "
                << j << " " << int(field.at(i)) << " " << int(field.at(j))
                << " " << int(e.decision) << "\n";
    };
  auto start = Clock::now();
  G.factorize(A, opts, 0, trace ? &t : nullptr);
  double setup = std::chrono::duration<double>(Clock::now() - start).count();
  for (auto& a : t.attempts)
    std::cout << "attempt " << a.level << " " << a.pivot << " " << a.retry
              << " " << a.incoming << " " << a.preprocessed << " " << a.eligible
              << " " << a.accepted << " " << a.diagonal << " " << a.inverse
              << " " << a.committed << "\n";
  if (trace)
    std::cout << "terminal " << t.entered << " " << t.row_ids.size() << " "
              << t.rank << "\n";
  std::cout << "factor " << G.levels() << " " << G.nnz() << " " << setup
            << std::endl;
  audit.solve(n);
  start   = Clock::now();
  bool ok = solve(A, G, b, x, [](int, const Vec&) {});
  std::cout << "solve " << ok << " "
            << std::chrono::duration<double>(Clock::now() - start).count()
            << std::endl;
  std::ofstream out("solution.f64", std::ios::binary);
  out.write(reinterpret_cast<const char*>(x.cbegin()), 8 * n);
  out.close();
  require(bool(out), "write failed");
  return ok ? 0 : 1;
} catch (const std::exception& e) {
  std::cerr << e.what() << std::endl;
  return 2;
}
