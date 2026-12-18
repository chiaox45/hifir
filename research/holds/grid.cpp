///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file grid.cpp
 * \brief Nodal Poisson hold experiment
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

#include <sys/resource.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "../../examples/advanced/gmres.hpp"

namespace {
using IDs   = hif::HoldTrace::IDs;
using Clock = std::chrono::steady_clock;
using Cell  = std::array<int, 3>;

/// \brief Wall seconds since a monotonic timestamp
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

/// \brief Node to independent equation and trial number. -1 means eliminated.
struct Mesh {
  int               d, w, c;
  bool              corner, strip;
  std::vector<int>  row, col, nodes;
  std::vector<Cell> cells;
  Mesh(int size, const std::string& shape, bool relabel)
      : d(size),
        w(d + 1),
        c(d / 2),
        corner(shape == "corner"),
        strip(shape == "strip"),
        row(w * w, -1),
        col(row) {
    for (int j = 1; j < d; ++j)
      for (int i = 1; i < d; ++i)
        if (!corner || i < c || j < c) nodes.push_back(i + j * w);
    std::vector<int> order(nodes.size());
    std::iota(order.begin(), order.end(), 0);
    std::mt19937 gen(124);
    for (auto* map : {&row, &col}) {
      if (relabel) std::shuffle(order.begin(), order.end(), gen);
      for (size_t k = 0; k < nodes.size(); ++k) (*map)[nodes[k]] = order[k];
    }
    for (int j = 0; j < d; ++j)
      for (int i = 0; i < d; ++i) {
        if (corner && i >= c && j >= c) continue;
        int a = i + j * w;
        cells.push_back({a, a + 1, a + 1 + w});
        cells.push_back({a, a + 1 + w, a + w});
      }
  }
  double x(int a) const { return a % w - (strip && a % w == c + 1 ? .98 : 0.); }
  std::array<int, 4> neighbors(int a) const {
    return {a - 1, a + 1, a - w, a + w};
  }

  // P1 support includes all three basis functions. FD tests are at centers.
  std::set<int> mark(std::string method) const {
    std::set<int> selected;
    if (method == "p1") {
      for (auto& t : cells) {
        bool hit = false;
        for (int i = 0; i < 3; ++i) {
          int a = t[i], b = t[(i + 1) % 3];
          hit |= (corner && a == c * w + c) ||
                 (a / w == b / w && std::abs(x(a) - x(b)) < .1);
        }
        if (hit)
          for (auto a : t)
            if (row[a] >= 0) selected.insert(a);
      }
    } else {
      for (auto a : nodes) {
        if ((corner && std::abs(a % w - c) + std::abs(a / w - c) == 1) ||
            std::min(x(a) - x(a - 1), x(a + 1) - x(a)) < .1)
          selected.insert(a);
      }
      if (method == "patch") {
        const auto centers = selected;
        for (auto a : centers)
          for (auto b : neighbors(a))
            if (row[b] >= 0) selected.insert(b);
      }
    }
    return selected;
  }

  matrix_t assemble(bool p1) const {
    std::vector<std::map<int, double>> entries(nodes.size());
    auto                               add = [&](int a, int b, double v) {
      if (row[a] >= 0 && col[b] >= 0 && v != 0.) entries[row[a]][col[b]] += v;
    };
    if (p1) {
      for (auto& t : cells) {
        // Gradient numerator is the normal to the opposite edge.
        double dx[3], dy[3];
        for (int i = 0; i < 3; ++i) {
          int a = t[(i + 1) % 3], b = t[(i + 2) % 3];
          dx[i] = a / w - b / w;
          dy[i] = x(b) - x(a);
        }
        double area2 = std::abs(dx[0] * dy[1] - dx[1] * dy[0]);
        for (int i = 0; i < 3; ++i)
          for (int j = 0; j < 3; ++j)
            add(t[i], t[j], (dx[i] * dx[j] + dy[i] * dy[j]) / (2 * area2));
      }
    } else
      for (auto a : nodes) {
        double l = x(a) - x(a - 1), r = x(a + 1) - x(a);
        add(a, a, 2 + 2 / (l * r));
        add(a, a - 1, -2 / (l * (l + r)));
        add(a, a + 1, -2 / (r * (l + r)));
        add(a, a - w, -1);
        add(a, a + w, -1);
      }
    std::vector<std::ptrdiff_t> ptr{0};
    std::vector<int>            indices;
    std::vector<double>         values;
    for (auto& line : entries) {
      for (auto [j, v] : line) {
        indices.push_back(j);
        values.push_back(v);
      }
      ptr.push_back(values.size());
    }
    return matrix_t(nodes.size(), ptr.data(), indices.data(), values.data());
  }
};

/// \brief Test positive row scaling and identical marks on the legacy strip.
/// \param[in] mesh strip mesh with unit vertical spacing
void check_strip(const Mesh& mesh) {
  hif_error_if(!mesh.strip || mesh.mark("p1") != mesh.mark("fd"),
               "strip mark mismatch");
  const auto a = mesh.assemble(true), b = mesh.assemble(false);
  double     worst = 0;
  for (auto node : mesh.nodes) {
    int    row   = mesh.row[node];
    double scale = (mesh.x(node + 1) - mesh.x(node - 1)) / 2;
    hif_error_if(scale <= 0 || a.nnz_in_row(row) != b.nnz_in_row(row),
                 "strip structure mismatch");
    for (size_t j = 0; j < a.nnz_in_row(row); ++j) {
      hif_error_if(a.ind_cbegin(row)[j] != b.ind_cbegin(row)[j],
                   "strip column mismatch");
      double x = a.val_cbegin(row)[j], y = b.val_cbegin(row)[j] * scale;
      double error = std::abs(x - y) / std::max(1., std::abs(x));
      hif_error_if(!(error <= 1.e-12), "strip value mismatch");
      worst = std::max(worst, error);
    }
  }
  std::printf("{\"n\":%zu,\"marks\":%zu,\"max_scaled_error\":%.17g}\n",
              a.nrows(), mesh.mark("fd").size(), worst);
}

/// \brief Count every application, including the GMRES cycle correction.
struct Meter {
  hif::DefaultHIF factor;
  mutable double  seconds = 0;
  mutable int     calls   = 0;
  void solve(const array_t& b, array_t& x, bool trans, size_t rank) const {
    auto start = Clock::now();
    factor.solve(b, x, trans, rank);
    seconds += elapsed(start);
    ++calls;
  }
};

/// \brief Map physical requests through both assembly tables.
void select(const Mesh& mesh, const matrix_t& A, std::string method,
            std::string arm, int seed, hif::HoldTrace& trace) {
  if (arm == "stock") return;
  auto mask = mesh.mark(method);
  if (arm == "uniform" || arm == "degree") {
    std::mt19937 gen(seed);
    auto         pool = mesh.nodes;
    std::shuffle(pool.begin(), pool.end(), gen);
    auto degree = [&](int a) {
      return arm == "degree" ? A.nnz_in_row(mesh.row[a]) : 0;
    };
    std::map<size_t, size_t> need;
    for (auto a : mask) ++need[degree(a)];
    mask.clear();
    for (auto a : pool) {
      auto& count = need[degree(a)];
      if (count) {
        mask.insert(a);
        --count;
      }
    }
    for (auto item : need) {
      hif_error_if(item.second, "unmatched random control");
    }
  }
  for (int a : mask) {
    trace.rows.push_back(mesh.row[a]);
    trace.cols.push_back(mesh.col[a]);
  }
  trace.first_only = arm == "first";
}

/// \brief Emit original zero-based IDs for replay.
void dump(const IDs& ids) {
  std::printf("[");
  for (size_t i = 0; i < ids.size(); ++i)
    std::printf("%s%zu", i ? "," : "", ids[i]);
  std::printf("]");
}
}  // namespace

/// \brief Run a single case in a fresh process.
int main(int argc, char** argv) {
  if (argc == 3 && std::string(argv[1]) == "check-strip") {
    const int d = std::stoi(argv[2]);
    hif_error_if(d < 8 || d > 96 || d % 2, "expected even bounded grid");
    check_strip(Mesh(d, "strip", false));
    return 0;
  }
  hif_error_if(argc != 7,
               "grid d p1|fd|patch regular|corner|strip "
               "stock|first|geo|uniform|degree seed base|relabel|deep");
  const int         d = std::stoi(argv[1]), seed = std::stoi(argv[5]);
  const std::string mode    = argv[6];
  const bool        relabel = mode == "relabel";
  hif_error_if(!relabel && mode != "base" && mode != "deep", "unknown mode");
  const std::string method = argv[2], shape = argv[3], arm = argv[4];
  hif_error_if(d < 8 || d > 96 || d % 2, "expected even bounded grid");
  hif_error_if(method != "p1" && method != "fd" && method != "patch",
               "unknown method");
  hif_error_if(shape != "regular" && shape != "strip" && shape != "corner",
               "unknown shape");
  hif_error_if(arm != "stock" && arm != "first" && arm != "geo" &&
                   arm != "uniform" && arm != "degree",
               "unknown arm");
  hif_error_if(relabel && arm != "geo", "relabel checks require geometry");
  Mesh         mesh(d, shape, relabel);
  auto         A = mesh.assemble(method == "p1");
  array_t      b(A.nrows()), r(A.nrows());
  std::mt19937 load(19);
  for (auto a : mesh.nodes) b[mesh.row[a]] = (load() & 1) ? 1. : -1.;
  auto opts    = hif::DEFAULT_PARAMS;
  opts.threads = 1;
  opts.verbose = 0;
  if (relabel) opts.symm_pre_lvls = 0;
  if (mode == "deep") {
    opts.dense_thres = 1;
    opts.c_d         = 0;
  }
  Meter          meter;
  hif::HoldTrace t;
  auto           start = Clock::now();
  select(mesh, A, method, arm, seed, t);
  double marking = elapsed(start);
  auto   setup   = Clock::now();
  meter.factor.factorize(A, opts, 0, &t);
  double factor      = elapsed(setup);
  auto   solve       = Clock::now();
  auto [x, flag, it] = gmres_hif(A, b, meter, 30, 1.e-9, 300, 0);
  A.multiply(x, r);
  for (size_t i = 0; i < b.size(); ++i) r[i] -= b[i];
  double        residual = hif::norm2(r) / hif::norm2(b);
  double        seconds = elapsed(solve), total = elapsed(start);
  struct rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  // Replay backwards from the actual QR input positions through stored factors.
  // This is an untimed check independent of the forward mask propagation.
  IDs rr(t.row_ids.size()), cc(t.col_ids.size());
  std::iota(rr.begin(), rr.end(), 0);
  cc           = rr;
  auto& levels = meter.factor.precs();
  for (auto p = levels.rbegin(); p != levels.rend(); ++p) {
    for (auto& i : rr) i = p->p[p->m + i];
    for (auto& i : cc) i = p->q[p->m + i];
  }
  hif_error_if(rr != t.row_ids || cc != t.col_ids,
               "stored factor replay failed");
  if (relabel) {
    Mesh original(d, shape, false);
    auto reference = original.mark(method);
    IDs  rows, cols;
    for (int a : reference) {
      rows.push_back(mesh.row[a]);
      cols.push_back(mesh.col[a]);
    }
    hif_error_if(rows != t.rows || cols != t.cols, "mask pullback failed");
    auto plain = original.assemble(method == "p1");
    for (int a : mesh.nodes) {
      auto i = original.row[a];
      for (auto k = plain.ind_start()[i]; k < plain.ind_start()[i + 1]; ++k) {
        int  j   = mesh.col[mesh.nodes[plain.inds()[k]]];
        auto q   = A.ind_start()[mesh.row[a]],
             end = A.ind_start()[mesh.row[a] + 1];
        while (q < end && A.inds()[q] != j) ++q;
        hif_error_if(q == end || A.vals()[q] != plain.vals()[k],
                     "permuted operator mismatch");
      }
    }
  }
  hif_error_if(!t.rows.empty() && !t.first_only && !t.entered, "missing QRCP");
  std::printf(
      R"({"n":%zu,"nnz":%zu,"fill":%zu,"levels":%zu,"qrcp":%d,"s":%zu,"terminal_nnz":%zu,"rank":%zu,"rss":%ld,)",
      A.nrows(), A.nnz(), meter.factor.nnz(), meter.factor.levels(),
      int(t.entered), t.row_ids.size(), t.terminal_nnz, t.rank,
      usage.ru_maxrss * 1024);
  std::printf(
      R"("mark":%.12g,"factor":%.12g,"qr":%.12g,"apply":%.12g,"solve":%.12g,"total":%.12g,"calls":%d,"it":%d,"flag":%d,"residual":)",
      marking, factor, t.qr_seconds, meter.seconds, seconds, total, meter.calls,
      it, flag);
  if (std::isfinite(residual))
    std::printf("%.17g", residual);
  else
    std::printf("null");
  std::printf(",\"rows\":");
  dump(t.rows);
  std::printf(",\"cols\":");
  dump(t.cols);
  std::printf(",\"terminal_rows\":");
  dump(t.row_ids);
  std::printf(",\"terminal_cols\":");
  dump(t.col_ids);
  std::printf(",\"attempts\":[");
  for (auto& a : t.attempts) {
    std::printf(
        R"(%s{"level":%zu,"n":%zu,"planned":%zu,"pre":%zu,"eligible":%zu,"pivot":%d,"retry":%d,"accepted":%zu,"diagonal":%zu,"inverse":%zu,"swaps":%zu,"committed":%zu,"seconds":%.12g,"schur":%.12g})",
        &a == &t.attempts.front() ? "" : ",", a.level, a.incoming, a.planned,
        a.preprocessed, a.eligible, int(a.pivot), int(a.retry), a.accepted,
        a.diagonal, a.inverse, a.swaps, a.committed, a.seconds, a.schur);
  }
  std::puts("]}");
}
