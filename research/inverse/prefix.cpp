///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/inverse/prefix.cpp
 * \brief Stream signed inverse growth diagnostics on nodal P1 meshes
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
#include <chrono>
#include <cmath>
#include <cstdio>
#include <map>
#include <random>
#include <string>
#include <vector>

#ifdef HIF_PREFIX_ADMISSION
#  include "Admission.hpp"
#endif
#include "../../examples/advanced/gmres.hpp"
#include "Nodal.hpp"

namespace {
using Clock = std::chrono::steady_clock;
using Event = hif::InverseEvent;
using Mesh  = hif::research::Nodal;

/// \brief Count every application including the cycle correction.
struct Meter {
  hif::DefaultHIF factor;
  mutable size_t  calls = 0;
  void solve(const array_t& b, array_t& x, bool trans, size_t rank) const {
    ++calls;
    factor.solve(b, x, trans, rank);
  }
};

/// \brief Separate outcomes before a possible attempt reset.
struct Counts {
  size_t accepted = 0, diagonal = 0, inverse = 0, both = 0, ties = 0, empty = 0;
  size_t amplifying_marked = 0, mismatched = 0, lower_only = 0, upper_only = 0;
  void   add(const Event& e, const Mesh& mesh) {
    hif_error_if(e.position != accepted + diagonal + inverse ||
                       e.candidate.step != accepted,
                   "nonconsecutive event");
    mismatched += e.candidate.row != e.candidate.col;
    if (e.decision == Event::Decision::diagonal) {
      ++diagonal;
      return;
    }
    for (auto side : {&e.lower, &e.upper}) {
      const double plus = 1 - side->sum, minus = -1 - side->sum;
      const double expected = std::abs(plus) < std::abs(minus) ? minus : plus;
      hif_error_if(!std::isfinite(side->estimate) ||
                         !std::isfinite(side->absolute_sum) ||
                         std::abs(side->estimate - expected) >
                             1.e-12 * (1 + side->absolute_sum),
                     "inconsistent signed sum");
    }
    const double l = std::abs(e.lower.estimate), u = std::abs(e.upper.estimate);
    ties += l == u;
    both += l > e.limit && u > e.limit;
    lower_only += l > e.limit && u <= e.limit;
    upper_only += u > e.limit && l <= e.limit;
    const auto& side = u > l ? e.upper : e.lower;
    if (e.decision == Event::Decision::inverse) {
      ++inverse;
      if (std::abs(side.sum - side.product) < std::abs(side.sum) &&
          mesh.marked.at(u > l ? side.source.col : side.source.row))
        ++amplifying_marked;
    } else {
      ++accepted;
      empty += side.absolute_sum == 0;
    }
  }
};

/// \brief Export a signed estimate and its leading term.
/// \param[in] s side of an observed candidate
void print_side(const Event::Side& s) {
  std::printf(
      R"({"estimate":%.17g,"sum":%.17g,"absolute":%.17g,"count":%zu,"row":%zu,"col":%zu,"step":%zu,"entry":%.17g,"previous":%.17g,"product":%.17g})",
      s.estimate, s.sum, s.absolute_sum, s.count, s.source.row, s.source.col,
      s.source.step, s.coefficient, s.previous, s.product);
}
}  // namespace

/// \brief Run one bounded diagnostic, printing JSON Lines.
int main(int argc, char** argv) {
  std::string fixture;
#ifdef HIF_PREFIX_FIXTURES
  if (argc == 8) fixture = argv[--argc];
#  ifdef HIF_PREFIX_ADMISSION
  if (argc == 10) {
    prefix_audit::audit.deny_attempt = std::stoul(argv[9]);
    prefix_audit::audit.deny_phase   = argv[8];
    fixture                          = argv[7];
    argc                             = 7;
  }
#  endif
#endif
  hif_error_if(
      argc != 7,
      "prefix dimension width seed regular|irregular|thin trace|stock|ids "
      "matrix_MiB");
  int d = std::stoi(argv[1]), w = std::stoi(argv[2]), seed = std::stoi(argv[3]),
      mb            = std::stoi(argv[6]);
  std::string shape = argv[4], mode = argv[5];
  hif_error_if(
      (d != 2 && d != 3) || w < 5 || w > (d == 2 ? 448 : 100) ||
          (shape != "regular" && shape != "irregular" && shape != "thin") ||
          (mode != "trace" && mode != "stock" && mode != "ids") ||
          (mode == "ids" && w > (d == 2 ? 64 : 16)) || seed < 0 || mb < 1 ||
          mb > 512,
      "invalid diagnostic options");
  struct rlimit limit{};
  hif_error_if(getrlimit(RLIMIT_AS, &limit) || limit.rlim_cur > (12ULL << 30),
               "set address limit <=12 GiB");
  const bool star      = fixture == "star";
  const bool synthetic = star || fixture == "auto" || fixture == "retry" ||
                         fixture == "inherit" || fixture == "auto-keys" ||
                         fixture == "auto-bytes" || fixture == "dense";
#ifdef HIF_PREFIX_ADMISSION
  auto& audit   = prefix_audit::audit;
  audit.fixture = fixture.c_str();
  // Charge at least the synthetic rows and slots before constructing them.
  audit.assembly(d, synthetic ? (star ? 30 : 15) : w, size_t(mb) << 20,
                 mode == "trace");
  if (fixture == "overflow")
    audit.check("overflow", [](auto& r) { r.sparse("impossible", SIZE_MAX); });
#endif
  auto start = Clock::now();
  Mesh mesh(d, w, seed,
            shape == "regular" ? Mesh::Shape::regular
                               : (shape == "thin" ? Mesh::Shape::thin
                                                  : Mesh::Shape::irregular));
#ifdef HIF_PREFIX_FIXTURES
  if (synthetic) {
    // Same block structure as Holds.Retry, here with no planned hold.
    mesh.cells = mesh.thin_cells = 0;
    mesh.min_quality             = 0;
    mesh.ptr                     = {0};
    mesh.col.clear();
    mesh.val.clear();
    const int rows = star ? 881 : 211;
    mesh.marked.assign(rows, 0);
    mesh.shifted.assign(rows, 0);
    for (int i = 0; i < rows; ++i) {
      if (i < (star ? 300 : 120)) {
        mesh.col.insert(mesh.col.end(), {i - i % 2, i - i % 2 + 1});
        mesh.val.insert(mesh.val.end(), {i % 2 ? 1. : .1, i % 2 ? .1 : 1.});
      } else if (star && i < 480) {
        // A center ordered before 179 leaves creates fill on the pivot retry.
        if (i == 300) {
          for (int j = 300; j < 480; ++j) {
            mesh.col.push_back(j);
            mesh.val.push_back(j == 300 ? 1. : .03);
          }
        } else {
          mesh.col.insert(mesh.col.end(), {300, i});
          mesh.val.insert(mesh.val.end(), {.03, 1.});
        }
      } else {
        mesh.col.push_back(i);
        // Leave 81 weak diagonals after pivoting. With 80 the dense
        // fill test reaches equality and never enters the next level.
        mesh.val.push_back(star || i < 201 ? .1 : 1.);
      }
      mesh.ptr.push_back(mesh.col.size());
    }
#  ifdef HIF_PREFIX_ADMISSION
    audit.expected = rows;
    if (fixture == "dense") audit.dense_limit = 15;
#  endif
  }
#endif
  matrix_t   A(mesh.marked.size(), mesh.ptr.data(), mesh.col.data(),
               mesh.val.data(), true);
  const auto assembly =
      std::chrono::duration<double>(Clock::now() - start).count();
  std::map<size_t, size_t> degrees;
  for (size_t i = 0; i < A.nrows(); ++i) ++degrees[A.nnz_in_row(i)];
  std::printf(
      R"({"dim":%d,"width":%d,"seed":%d,"shape":"%s","mode":"%s","matrix_MiB":%d,"n":%zu,"nnz":%zu,"cells":%zu,"thin":%zu,"marked":%zu,"min_quality":%.17g,"assembly":%.12g,"degrees":{)",
      synthetic ? 0 : d, synthetic ? 0 : w, seed,
      star        ? "pivot-star"
      : synthetic ? "retry-blocks"
                  : shape.c_str(),
      mode.c_str(), mb, A.nrows(), A.nnz(), mesh.cells, mesh.thin_cells,
      size_t(std::count(mesh.marked.begin(), mesh.marked.end(), 1)),
      mesh.min_quality, assembly);
  for (auto [degree, count] : degrees)
    std::printf("%s\"%zu\":%zu", degree == degrees.begin()->first ? "" : ",",
                degree, count);
  std::puts("}}");
  std::fflush(stdout);

  hif::HoldTrace t;
  t.dense_bytes = size_t(mb) << 20;
  using Matcher = hif::research::MatchedPrefix;
  Matcher match(fixture == "keys"        ? 1
                : fixture == "auto-keys" ? 0
                                         : Matcher::max_strata,
                mode != "trace" ? 0
                : fixture == "bytes" || fixture == "auto-bytes"
                    ? 1
                    : Matcher::arena_bytes);
  std::vector<Counts>      counts;
  std::vector<Event::Pair> accepted;
  if (mode != "stock")
    t.observe = [&](const Event& e) {
      if (counts.size() <= e.attempt) counts.resize(e.attempt + 1);
      counts[e.attempt].add(e, mesh);
      if (mode == "ids") {
        hif_error_if(e.attempt != 0, "ID export requires a single attempt");
        const auto& pair = e.candidate;
        if (e.decision == Event::Decision::accepted) accepted.push_back(pair);
        const char decision = e.decision == Event::Decision::accepted  ? 'A'
                              : e.decision == Event::Decision::inverse ? 'I'
                                                                       : 'D';
        std::printf(
            R"({"position":%zu,"step":%zu,"row":%zu,"col":%zu,"decision":"%c","row_shifted":%d,"col_shifted":%d,"row_marked":%d,"col_marked":%d})"
            "\n",
            e.position, pair.step, pair.row, pair.col, decision,
            mesh.shifted.at(pair.row), mesh.shifted.at(pair.col),
            mesh.marked.at(pair.row), mesh.marked.at(pair.col));
        return;
      }
      match.add(e, t.attempts.at(e.attempt).eligible, mesh.marked, mesh.marked);
      if (match.missed == 1) {
        std::fprintf(
            stderr,
            R"({"event":"overflow","reason":"%s","attempt":%zu,"position":%zu,"keys":%zu,"arena_bytes":%zu})"
            "\n",
            match.reason, e.attempt, e.position, match.strata.size(),
            match.bytes);
        std::fflush(stderr);
      }
    };
  Meter meter;
  auto  opts   = hif::DEFAULT_PARAMS;
  opts.threads = 1;
  opts.verbose = 0;
#ifdef HIF_PREFIX_FIXTURES
  if (synthetic) {
    opts.no_pre      = 1;
    opts.dense_thres = 1;
    opts.c_d         = 0;
  }
#endif
  start = Clock::now();
  meter.factor.factorize(A, opts, 0, &t);
  const auto setup =
      std::chrono::duration<double>(Clock::now() - start).count();
  if (mode == "ids") {
    hif_error_if(t.attempts.size() != 1 || accepted.empty() ||
                     t.attempts.front().committed != accepted.size(),
                 "ID export requires one committed prefix");
    const auto& level = meter.factor.prec(0);
    for (size_t k = 0; k < accepted.size(); ++k) {
      hif_error_if(accepted[k].step != k ||
                       accepted[k].row != size_t(level.p[k]) ||
                       accepted[k].col != size_t(level.q[k]),
                   "inconsistent accepted ID");
    }
  }
#ifdef HIF_PREFIX_FIXTURES
  for (size_t i = 0; i < meter.factor.levels() - size_t(t.entered); ++i) {
    const auto& lev = meter.factor.prec(i);
    std::fprintf(stderr, R"({"event":"permutations","index":%zu)", i);
    for (auto perm : {&lev.p, &lev.q}) {
      std::fprintf(stderr, ",\"%s\":[", perm == &lev.p ? "p" : "q");
      for (size_t j = 0; j < perm->size(); ++j)
        std::fprintf(stderr, "%s%zu", j ? "," : "", size_t((*perm)[j]));
      std::fputc(']', stderr);
    }
    std::fprintf(stderr, R"(,"pivots":[)");
    for (size_t j = 0; j < lev.m; ++j)
      std::fprintf(stderr, "%s%.17g", j ? "," : "", lev.d_B[j]);
    std::fprintf(stderr, "]}\n");
  }
#endif
  counts.resize(t.attempts.size());
  size_t remaining = A.nrows();
  for (size_t i = 0; i < t.attempts.size(); ++i) {
    const auto& a = t.attempts[i];
    const auto& c = counts[i];
    hif_error_if(a.incoming != remaining || a.committed > remaining ||
                     (a.retry && a.committed),
                 "invalid progress");
    remaining -= a.committed;
    hif_error_if(
        t.observe && (c.accepted != a.accepted || c.inverse != a.inverse ||
                      c.diagonal != a.diagonal),
        "attempt mismatch");
    char progress[32] = "null";
    if (!a.retry) std::snprintf(progress, sizeof progress, "%zu", a.committed);
    std::printf(
        R"({"attempt":%zu,"level":%zu,"pivot":%d,"retry":%d,"incoming":%zu,"planned":%zu,"pre":%zu,"eligible":%zu,"accepted":%zu,"diagonal":%zu,"inverse":%zu,"committed":%s,"swaps":%zu,"seconds":%.12g,"schur":%.12g)",
        i, a.level, a.pivot, a.retry, a.incoming, a.planned, a.preprocessed,
        a.eligible, a.accepted, a.diagonal, a.inverse, progress, a.swaps,
        a.seconds, a.schur);
    if (mode == "trace") {
      std::printf(
          R"(,"both":%zu,"ties":%zu,"empty":%zu,"amplifying_marked":%zu)",
          c.both, c.ties, c.empty, c.amplifying_marked);
      std::printf(R"(,"mismatched":%zu,"lower_only":%zu,"upper_only":%zu)",
                  c.mismatched, c.lower_only, c.upper_only);
      if (match.reason) {
        std::printf(
            R"(,"matched":null,"difference":null,"detail_complete":false,"omitted_total":%zu})",
            match.missed);
        std::puts("");
        continue;
      }
      size_t supported = 0;
      for (const auto& [key, groups] : match.strata)
        if (key[0] == i && groups[0].count) supported += groups[1].count;
      if (supported) {
        size_t       matched;
        const double value = match.difference(i, matched);
        std::printf(R"(,"matched":%zu,"difference":%.17g)", matched, value);
      } else
        std::printf(R"(,"matched":0,"difference":null)");
    }
    std::puts("}");
  }
  hif_error_if(remaining != t.row_ids.size() || remaining != t.col_ids.size() ||
                   t.attempts.back().retry,
               "incomplete commitment");
  if (!match.reason)
    for (const auto& [key, groups] : match.strata)
      for (int k = 0; k < 2; ++k) {
        const auto& g = groups[k];
        if (!g.count) continue;
        const auto& e = g.example;
        std::printf("{\"key\":[");
        for (size_t j = 0; j < key.size(); ++j)
          std::printf("%s%zu", j ? "," : "", key[j]);
        std::printf(
            R"(],"rejected":%d,"count":%zu,"marked":%zu,"position":%zu,"step":%zu,"row":%zu,"col":%zu,"limit":%.17g,"lower":)",
            k, g.count, g.marked, e.position, e.candidate.step, e.candidate.row,
            e.candidate.col, e.limit);
        print_side(e.lower);
        std::printf(",\"upper\":");
        print_side(e.upper);
        std::puts("}");
      }
  std::fflush(stdout);
#ifdef HIF_PREFIX_ADMISSION
  audit.solve(A.nrows());
#endif
  array_t      b(A.nrows()), r(A.nrows());
  std::mt19937 gen(19);
  for (auto& v : b) v = (gen() & 1) ? 1. : -1.;
  start              = Clock::now();
  auto [x, flag, it] = gmres_hif(A, b, meter, 30, 1.e-9, 300, 0);
#ifdef HIF_PREFIX_FIXTURES
  std::fprintf(stderr, R"({"event":"solution","x":[)");
  for (size_t j = 0; j < x.size(); ++j)
    std::fprintf(stderr, "%s%.17g", j ? "," : "", x[j]);
  std::fprintf(stderr, "]}\n");
#endif
  A.multiply(x, r);
  for (size_t i = 0; i < b.size(); ++i) r[i] -= b[i];
  const double residual = hif::norm2(r) / hif::norm2(b);
  const double solve =
      std::chrono::duration<double>(Clock::now() - start).count();
  struct rusage usage{};
  getrusage(RUSAGE_SELF, &usage);
  std::printf(
      R"({"fill":%zu,"s":%zu,"rank":%zu,"rss":%ld,"setup":%.12g,"qr":%.12g,"solve":%.12g,"total":%.12g,"calls":%zu,"it":%d,"flag":%d,"residual":)",
      meter.factor.nnz(), t.row_ids.size(), t.rank, usage.ru_maxrss * 1024,
      setup, t.qr_seconds, solve, setup + solve, meter.calls, it, flag);
  if (std::isfinite(residual))
    std::printf("%.17g", residual);
  else
    std::printf("null");
  std::puts("}");
  return flag || !(residual <= 1.e-8) || std::fflush(stdout) ||
         std::ferror(stdout);
}
