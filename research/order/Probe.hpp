///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/order/Probe.hpp
 * \brief Matched order exchanges and factor audit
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

#ifndef _HIF_ORDER_PROBE_HPP
#define _HIF_ORDER_PROBE_HPP

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace order_probe {
using Size                 = std::size_t;
inline bool        tracing = false;
inline std::string plan;
inline int         attempt = 0;

/// \brief Reject malformed plans even in release builds.
inline void check(bool valid) {
  if (!valid) throw std::runtime_error("invalid order or factor audit");
}

/// \brief Write one contiguous array with strict I/O checks.
template <class Array>
void dump(const std::string& name, const Array& a) {
  std::ofstream out;
  out.exceptions(std::ios::failbit | std::ios::badbit);
  out.open(name, std::ios::binary);
  if (a.size())
    out.write(reinterpret_cast<const char*>(a.data()),
              a.size() * sizeof(*a.data()));
  out.close();
}

/// \brief Capture the pre-order matching in both index spaces.
template <class Perm>
void matching(const Perm& p, const Perm& q) {
  ++attempt;
  if (!tracing) return;
  auto key = "a" + std::to_string(attempt);
  dump(key + "mp", p());
  dump(key + "mq", q());
}

/// \brief Apply a position plan only to identical incoming pairs, including on
/// retry.
template <class Perm, class Array, class Matrix>
void ordered(Size level, Size m0, Size m, bool sym, const std::string& branch,
             Perm& p, Perm& q, const Array& s, const Array& t,
             const Matrix& a) {
  auto key = "a" + std::to_string(attempt);
  if (tracing) {
    std::cout << "pre " << attempt << " " << level << " " << sym << " "
              << branch << " " << a.nrows() << " " << m0 << " " << m << "\n";
    dump(key + "p", p());
    dump(key + "q", q());
    dump(key + "s", s);
    dump(key + "t", t);
    if (level > 1) {
      dump(key + "ptr", a.row_start());
      dump(key + "ind", a.col_ind());
      dump(key + "val", a.vals());
    }
  }
  if (level == 1 && !plan.empty()) {
    std::ifstream in(plan);
    Size          n = 0, expected = 0;
    check(bool(in >> n >> expected) && n == a.nrows() && m == expected &&
          m <= n);
    for (Size i = 0; i < n; ++i) {
      int r, c;
      check(bool(in >> r >> c) && p[i] == r && q[i] == c);
    }
    std::vector<bool> used(m / 2);
    for (Size j = 0; j < m / 64; ++j) {
      Size i;
      check(bool(in >> i) && i < m / 2 && !used[i]);
      used[i] = true;
      std::swap(p[i], p[i + m / 2]);
      std::swap(q[i], q[i + m / 2]);
    }
    in >> std::ws;
    check(in.eof());
    p.build_inv();
    q.build_inv();
  }
  if (tracing) {
    for (Size i = 0; i < a.nrows(); ++i) {
      check(Size(p[i]) < a.nrows() && Size(p.inv(p[i])) == i);
      check(Size(q[i]) < a.ncols() && Size(q.inv(q[i])) == i);
    }
    dump(key + "rp", p());
    dump(key + "rq", q());
  }
}

/// \brief Account for unique array capacities, including dense work arrays.
struct Audit {
  std::map<const void*, Size> seen;
  Size                        bytes = 0, slots = 0;
  template <class Array>
  void count(const Array& a) {
    if (!a.capacity()) return;
    Size b = a.capacity() * sizeof(*a.data());
    check(a.data() && a.size() <= a.capacity());
    auto entry = seen.emplace(a.data(), b);
    if (entry.second)
      bytes += b;
    else
      check(entry.first->second == b);
  }
  template <class Array>
  void save(const std::string& name, const Array& a) {
    count(a);
    dump(name, a);
  }
  template <class Matrix>
  void sparse(const std::string& name, const Matrix& a) {
    slots += a.nnz();
    save(name + "ptr", a.ind_start());
    save(name + "ind", a.inds());
    save(name + "val", a.vals());
  }
  template <class Solver>
  void record(Solver& g) {
    count(g._prec_work);
    Size i = 0;
    for (auto& z : g.precs()) {
      const auto key    = "l" + std::to_string(++i);
      auto       before = bytes;
      check(z._L_crs.nnz() == 0 && z._U_crs.nnz() == 0 &&
            z.symm_dense_solver.empty());
      sparse(key + "L", z.L_B);
      sparse(key + "U", z.U_B);
      sparse(key + "E", z.E);
      sparse(key + "F", z.F);
      save(key + "d", z.d_B);
      slots += z.m;
      save(key + "s", z.s);
      save(key + "t", z.t);
      save(key + "p", z.p);
      save(key + "q", z.q);
      save(key + "ip", z.p_inv);
      save(key + "iq", z.q_inv);
      auto& qr = z.dense_solver;
      if (!qr.empty()) {
        slots += (z.n - z.m) * (z.n - z.m);
        save(key + "dense", qr.mat().array());
        save(key + "backup", qr.mat_backup().array());
        save(key + "tau", qr._tau);
        save(key + "pivot", qr._jpvt);
        count(qr._work);
        count(qr._iwork);
        count(qr._rwork);
        count(qr._x);
        count(qr._y);
        count(qr._mrhs.array());
      }
      std::cout << "stored " << i << " " << z.n << " " << z.m << " "
                << bytes - before << "\n";
    }
    check(slots == g.nnz());
    std::cout << "capacity " << bytes << " " << slots << " " << g.rank()
              << "\n";
  }
};
/// \brief Exercise fresh inputs to a retry with separate row and column IDs.
template <class Perm, class Matrix, class Array>
void exercise() {
  constexpr int n = 149, m = 129;
  Matrix        a(n, n);
  Array         s(n);
  plan = "asymmetric.plan";
  std::ofstream f(plan);
  f << n << " " << m << "\n";
  for (int i = 0; i < n; ++i) f << n - 1 - i << " " << (i + 7) % n << "\n";
  f << "2 63\n";
  f.close();
  check(bool(f));
  for (int pass = 0; pass < 3; ++pass) {
    Perm p(n), q(n);
    for (int i = 0; i < n; ++i) {
      p[i] = n - 1 - i;
      q[i] = (i + 7) % n;
    }
    p.build_inv();
    q.build_inv();
    ordered(pass == 2 ? 2 : 1, n, m, false, "AMD", p, q, s, s, a);
    for (int i = 0; i < n; ++i) {
      int j = i;
      if (pass != 2 && (i % 64 == 2 || i % 64 == 63) && i < 128) j = i ^ 64;
      check(p[i] == n - 1 - j && q[i] == (j + 7) % n);
      check(p.inv(p[i]) == i && q.inv(q[i]) == i);
    }
  }
}

}  // namespace order_probe
#endif
