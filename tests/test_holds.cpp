///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file test_holds.cpp
 * \brief Terminal reservation checks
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

#include <gtest/gtest.h>

#include "common.hpp"
#include "hifir.hpp"

// Include the research driver after common.hpp configures HIF_THROW.
#include "../research/inverse/Nodal.hpp"

namespace {
using Solver = hif::DefaultHIF;
using Matrix = Solver::crs_type;

/// \brief A retry has to recover the strong off-diagonals by row swaps.
TEST(Holds, Retry) {
  std::vector<std::ptrdiff_t> ptr{0};
  std::vector<int>            col;
  std::vector<double>         val;
  for (int i = 0; i < 211; ++i) {
    if (i < 120) {
      col.insert(col.end(), {i - i % 2, i - i % 2 + 1});
      val.insert(val.end(), {i % 2 ? 1. : .1, i % 2 ? .1 : 1.});
    } else {
      col.push_back(i);
      val.push_back(i < 200 ? .1 : 1.);
    }
    ptr.push_back(col.size());
  }
  Matrix A(211, ptr.data(), col.data(), val.data(), true);
  auto   opts      = hif::DEFAULT_PARAMS;
  opts.no_pre      = 1;
  opts.dense_thres = 1;
  opts.c_d         = 0;
  opts.threads     = 1;
  for (bool first : {false, true}) {
    hif::HoldTrace trace;
    trace.rows = trace.cols = {210};
    trace.first_only        = first;
    Solver                                      M;
    std::vector<std::vector<hif::InverseEvent>> events(3);
    trace.observe = [&](const auto& e) { events.at(e.attempt).push_back(e); };
    M.factorize(A, opts, 0, &trace);
    for (std::size_t j = 0; j < 3; ++j) {
      ASSERT_EQ(events[j].size(), trace.attempts.at(j).eligible);
      std::size_t accepted = 0;
      for (const auto& e : events[j]) {
        EXPECT_EQ(e.candidate.step, accepted);
        if (e.decision == hif::InverseEvent::Decision::accepted) ++accepted;
      }
      EXPECT_EQ(accepted, trace.attempts[j].accepted);
    }
    for (std::size_t j = 0; j < 120; ++j) {
      EXPECT_EQ(events[1][j].candidate.row, std::size_t(M.prec(0).p[j]));
      EXPECT_EQ(events[1][j].candidate.col, std::size_t(M.prec(0).q[j]));
    }
    EXPECT_EQ(events[2].front().candidate.row, first ? 210u : 120u);

    for (auto a : trace.attempts)
      printf(
          "L%zu pivot%d retry%d n%zu pre%zu eligible%zu acc%zu diag%zu inv%zu "
          "swaps%zu commit%zu\n",
          a.level, a.pivot, a.retry, a.incoming, a.preprocessed, a.eligible,
          a.accepted, a.diagonal, a.inverse, a.swaps, a.committed);
    ASSERT_EQ(M.levels(), 3u);
    ASSERT_EQ(trace.attempts.size(), 3u);
    const auto& a = trace.attempts;
    EXPECT_TRUE(a[0].retry);
    EXPECT_EQ(a[0].planned, 1u);
    EXPECT_EQ(a[1].planned, 1u);
    EXPECT_EQ(a[1].level, 1u);
    EXPECT_EQ(a[2].level, 2u);
    EXPECT_EQ(a[0].accepted, 10u);
    EXPECT_EQ(a[0].diagonal, 200u);
    EXPECT_EQ(a[0].committed, 0u);
    EXPECT_TRUE(a[1].pivot);
    EXPECT_EQ(a[1].swaps, 60u);
    EXPECT_EQ(a[1].eligible, 210u);
    EXPECT_EQ(a[1].committed, 130u);
    EXPECT_EQ(a[1].diagonal, 80u);
    EXPECT_EQ(a[2].planned, first ? 0u : 1u);
    EXPECT_EQ(a[2].accepted, first ? 1u : 0u);
    EXPECT_EQ(a[2].diagonal, 80u);
    EXPECT_EQ(a[2].committed, 0u);
    EXPECT_TRUE(trace.entered);
    EXPECT_EQ(trace.rank, 81u);
    EXPECT_EQ(M.stats(2), 80u);
    const auto& p = M.prec(0);
    EXPECT_NE(p.p[0], p.q[0]);
    EXPECT_GE(p.p_inv[210], 130);
    EXPECT_GE(p.q_inv[210], 130);
    EXPECT_EQ(trace.row_ids.front(), 210u);
    EXPECT_EQ(trace.col_ids.front(), 210u);
    EXPECT_EQ(M.prec(1).dense_solver.mat_backup()(0, 0), 1.);
    hif::Array<double> b(211, 1.), x(211);
    M.solve(b, x);
    for (int i = 0; i < 211; ++i)
      EXPECT_NEAR(x[i], i < 120 ? 1 / 1.1 : (i < 200 ? 10. : 1.), 1e-12);
  }
}
}  // namespace

/// \brief Check map validation, no-mask equivalence and the dense allocation
/// guard.
TEST(Holds, Guard) {
  std::ptrdiff_t ptr[]  = {0, 2, 4, 5};
  int            cols[] = {0, 1, 0, 1, 2};
  double         val[]  = {2., -1., -1., 2., 1.};
  Matrix         A(3, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.threads        = 1;
  Solver plain, traced;
  plain.factorize(A, opts);
  hif::HoldTrace t;
  traced.factorize(A, opts, 0, &t);
  EXPECT_EQ(plain.nnz(), traced.nnz());
  for (int k = 0; k < 6; ++k) EXPECT_EQ(plain.stats(k), traced.stats(k));
  hif::Array<double> b(3, 1.), x(3), y(3);
  b[1] = 2.;
  plain.solve(b, x);
  traced.solve(b, y);
  for (int k = 0; k < 3; ++k) EXPECT_EQ(x[k], y[k]);
  t.rows = {1};
  EXPECT_THROW(traced.factorize(A, opts, 0, &t), std::runtime_error);
  t.cols = {3};
  EXPECT_THROW(traced.factorize(A, opts, 0, &t), std::runtime_error);
  t.rows = t.cols = {1, 1};
  EXPECT_THROW(traced.factorize(A, opts, 0, &t), std::runtime_error);
  t.rows = t.cols = {1};
  t.dense_bytes   = 15;
  EXPECT_THROW(traced.factorize(A, opts, 0, &t), std::runtime_error);
  EXPECT_FALSE(t.entered);
  t.dense_bytes = 144;
  t.rows = t.cols = {0, 1, 2};
  traced.factorize(A, opts, 0, &t);
  EXPECT_EQ(t.rank, 3u);
  traced.solve(b, y);
  EXPECT_NEAR(y[0], 4. / 3, 1e-12);
  EXPECT_NEAR(y[1], 5. / 3, 1e-12);
}

/// \brief Inverse rejections become independent after the first Schur step.
TEST(Holds, TwoEliminations) {
  std::vector<std::ptrdiff_t> ptr{0};
  std::vector<int>            col;
  std::vector<double>         val;
  for (int i = 0; i < 201; ++i) {
    col.push_back(i);
    val.push_back(1.);
    if (i < 200 && i % 2 == 0) {
      col.push_back(i + 1);
      val.push_back(4.);
    }
    ptr.push_back(col.size());
  }
  Matrix A(201, ptr.data(), col.data(), val.data(), true);
  auto   opts      = hif::DEFAULT_PARAMS;
  opts.no_pre      = 1;
  opts.dense_thres = 1;
  opts.c_d         = 0;
  opts.threads     = 1;
  for (bool first : {false, true}) {
    hif::HoldTrace t;
    t.rows = t.cols = {200};
    t.first_only    = first;
    Solver M;
    M.factorize(A, opts, 0, &t);
    ASSERT_EQ(t.attempts.size(), 2u);
    ASSERT_EQ(t.attempts[0].inverse, 100u);
    EXPECT_EQ(t.attempts[0].committed, 100u);
    EXPECT_EQ(t.attempts[1].committed, first ? 101u : 100u);
    EXPECT_EQ(t.entered, !first);
    if (!first) {
      EXPECT_EQ(t.row_ids, t.rows);
      EXPECT_EQ(t.col_ids, t.cols);
      EXPECT_EQ(M.prec(1).dense_solver.mat_backup()(0, 0), 1.);
    }
  }
}

/// \brief Reconstruct both signed estimates from known triangular entries.
/// Consecutive rejects share a step, but must have distinct active IDs.
TEST(Holds, SignedPrefix) {
  using Event    = hif::InverseEvent;
  using Decision = Event::Decision;
  for (bool transpose : {false, true}) {
    std::vector<std::ptrdiff_t> ptr{0};
    std::vector<int>            col;
    std::vector<double>         val;
    for (int i = 0; i < 9; ++i) {
      for (int j = 0; j < 9; ++j) {
        const int r = transpose ? j : i, c = transpose ? i : j;
        double    x = r == c ? (r == 5 ? .1 : 1.) : 0.;
        if (r == 0 && c == 2) x = 4;
        if (r == 1 && c == 3) x = -4;
        if (r < 2 && c == 4) x = r ? -3 : 3;
        if (r == 4 && c == 6) x = 2;
        if (r == 6 && c == 7) x = 1;
        if (!x) continue;
        col.push_back(j);
        val.push_back(x);
      }
      ptr.push_back(col.size());
    }
    Matrix A(9, ptr.data(), col.data(), val.data(), true);
    for (auto mode : {HIF_PIVOTING_OFF, HIF_PIVOTING_ON}) {
      auto opts    = hif::DEFAULT_PARAMS;
      opts.no_pre  = 1;
      opts.threads = 1;
      opts.pivot   = mode;
      opts.gamma   = .1;
      Solver             M, plain;
      hif::HoldTrace     t;
      std::vector<Event> events;
      t.observe = [&](const Event& e) { events.push_back(e); };
      M.factorize(A, opts, 0, &t);
      plain.factorize(A, opts);
      ASSERT_EQ(events.size(), 9u);
      ASSERT_EQ(t.attempts.size(), 1u);
      EXPECT_EQ(t.attempts[0].inverse, 3u);
      EXPECT_EQ(t.attempts[0].diagonal, 1u);
      EXPECT_EQ(t.attempts[0].swaps, 0u);
      EXPECT_EQ(plain.nnz(), M.nnz());
      hif::Array<double> b(9, 1.), x(9), y(9);
      plain.solve(b, x);
      M.solve(b, y);
      const double expected[] = {1, 1, -5, 5, 1, 0, -3, 4, 1};
      for (std::size_t i = 0; i < 9; ++i) {
        EXPECT_EQ(x[i], y[i]);
        const auto& e = events[i];
        EXPECT_EQ(e.position, i);
        EXPECT_EQ(e.candidate.row, i);
        EXPECT_EQ(e.candidate.col, i);
        EXPECT_EQ(e.decision,
                  i == 5 ? Decision::diagonal
                         : (std::abs(expected[i]) > 3 ? Decision::inverse
                                                      : Decision::accepted));
        const auto& side = transpose ? e.lower : e.upper;
        EXPECT_EQ(side.estimate, expected[i]);
        EXPECT_EQ((transpose ? e.upper : e.lower).estimate, i == 5 ? 0. : 1.);
        if (i == 4) {
          EXPECT_EQ(side.count, 2u);
          EXPECT_EQ(side.sum, 0.);
          EXPECT_EQ(side.absolute_sum, 6.);
          EXPECT_EQ(side.source.row, 0u);
          EXPECT_EQ(side.product, 3.);
        }
        if (i == 7) {
          EXPECT_EQ(side.product, -3.);
          EXPECT_EQ(side.previous, -3.);
          EXPECT_EQ(side.source.step, 3u);
          EXPECT_EQ(side.source.row, 6u);
          EXPECT_EQ(side.source.col, 6u);
          EXPECT_EQ(side.source.row_nnz, 2u);
          EXPECT_EQ(side.source.col_nnz, 2u);
        }
      }
    }
  }
}

/// \brief A source, stage, degree or local feature mismatch removes support.
TEST(Holds, PrefixControls) {
  using Matcher = hif::research::MatchedPrefix;
  using Event   = hif::InverseEvent;
  Matcher       m;
  Matcher::Mask rows(100), cols(100);
  cols[1] = 1;
  Event e{0, 70, {70, 70, 5, 7, 60}, Event::Decision::inverse, 3};
  e.upper.estimate = -5;
  e.upper.add({1, 1, 6, 8, 30}, 4, 1);
  e.lower.estimate = 1;
  m.add(e, 100, rows, cols);
  e.decision = Event::Decision::accepted;
  e.upper    = {-2};
  e.upper.add({2, 2, 6, 8, 30}, 1, 1);
  std::size_t matched;
  e.upper.source.col_nnz = 7;
  m.add(e, 100, rows, cols);
  e.upper.source.col_nnz = 8;
  e.position             = 80;
  m.add(e, 100, rows, cols);
  e.position          = 71;
  e.upper.source.step = 29;
  m.add(e, 100, rows, cols);
  e.upper.source.step = 30;
  cols[70]            = 1;
  m.add(e, 100, rows, cols);
  cols[70] = 0;
  EXPECT_THROW(m.difference(0, matched), std::runtime_error);
  m.add(e, 100, rows, cols);
  EXPECT_EQ(m.difference(0, matched), 1.);
  EXPECT_EQ(matched, 1u);
  e.upper.source.col = 1;
  m.add(e, 100, rows, cols);
  EXPECT_EQ(m.difference(0, matched), .5);
  EXPECT_EQ(matched, 1u);
  EXPECT_FALSE(hif::research::thin_simplex(2, 1, std::sqrt(2.)));
  EXPECT_TRUE(hif::research::thin_simplex(3, -.01, 1));
  EXPECT_TRUE(hif::research::thin_simplex(3, -10, 10));
  EXPECT_THROW(hif::research::thin_simplex(3, 0, 1), std::runtime_error);
}

/// \brief Test assembly and cell marks on small synthetic simplices.
TEST(Holds, Nodal) {
  using Mesh  = hif::research::Nodal;
  using Shape = Mesh::Shape;
  for (int d : {2, 3}) {
    constexpr int w           = 8;
    const int     n           = w * w * (d == 2 ? 1 : w);
    std::size_t   regular_nnz = 0;
    for (auto variant : {Shape::regular, Shape::irregular, Shape::thin}) {
      Mesh mesh(d, w, 35, variant);
      EXPECT_NEAR(mesh.volume, std::pow(w + 1, d), 1e-9);
      EXPECT_EQ(mesh.cells,
                std::size_t(w + 1) * (w + 1) * (d == 2 ? 2 : 6 * (w + 1)));
      EXPECT_EQ(mesh.marked.size(), std::size_t(n));
      EXPECT_EQ(mesh.thin_cells > 0, variant == Shape::thin);
      ASSERT_EQ(mesh.shifted.size(), std::size_t(n));
      // The eligible centers are at x=2 and y (and z) in {2,8}.
      for (int i = 0; i < n; ++i) {
        const bool moved = variant == Shape::thin && i % w == 1 &&
                           (i / w % w == 1 || i / w % w == 7) &&
                           (d == 2 || i / (w * w) == 1 || i / (w * w) == 7);
        EXPECT_EQ(mesh.shifted[i], moved);
        if (moved) {
          EXPECT_TRUE(mesh.marked[i]);
          EXPECT_TRUE(mesh.marked[i + 1]);
        }
      }
      EXPECT_EQ(std::count(mesh.marked.begin(), mesh.marked.end(), 1) > 0,
                variant == Shape::thin);
      if (variant == Shape::regular)
        regular_nnz = mesh.col.size();
      else
        EXPECT_GT(mesh.col.size(), regular_nnz);
      for (int i = 0; i < n; ++i) {
        bool interior = true;
        for (int k = 0, j = i; k < d; ++k, j /= w)
          interior &= (j % w != 0 && j % w != w - 1);
        double sum = 0, diag = 0;
        int    last = -1;
        for (auto j = mesh.ptr[i]; j < mesh.ptr[i + 1]; ++j) {
          int col = mesh.col[j];
          ASSERT_GT(col, last);
          ASSERT_LT(col, n);
          last         = col;
          auto a       = mesh.col.begin() + mesh.ptr[col],
               b       = mesh.col.begin() + mesh.ptr[col + 1];
          auto reverse = std::find(a, b, i);
          ASSERT_NE(reverse, b);
          EXPECT_EQ(mesh.val[j], mesh.val[reverse - mesh.col.begin()]);
          sum += mesh.val[j];
          if (col == i)
            diag = mesh.val[j];
          else if (variant == Shape::regular)
            EXPECT_NEAR(mesh.val[j], -1, 1e-12);
        }
        EXPECT_GT(diag, 0.);
        if (variant == Shape::regular) EXPECT_NEAR(diag, 2 * d, 1e-12);
        if (interior) EXPECT_NEAR(sum, 0., 1e-11);
      }
    }
  }
}

/// \brief A cyclic column relabeling requires independent MC64 maps.
TEST(Holds, Matching) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 3, 4};
  int            cols[] = {1, 2, 3, 0};
  double         val[]  = {1., 2., 3., 4.};
  Matrix         A(4, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.symm_pre_lvls  = 0;
  opts.threads        = 1;
  Solver         M;
  hif::HoldTrace t;
  t.rows = {1};
  t.cols = {2};
  M.factorize(A, opts, 0, &t);
  EXPECT_EQ(t.row_ids, t.rows);
  EXPECT_EQ(t.col_ids, t.cols);
  EXPECT_TRUE(t.entered);
  hif::Array<double> b(4, 1.), x(4);
  M.solve(b, x);
  for (int i = 0; i < 4; ++i) EXPECT_NEAR(x[cols[i]], 1 / val[i], 1e-12);
}

/// \brief A size policy may defer QR, but cannot suppress safety stops.
TEST(Holds, Dispatch) {
  hif::HoldTrace t;
  t.attempts.push_back({1, 10, 0, 10, 10, false});
  EXPECT_TRUE(t.dispatch(20, 3, 20, false, false, true));
  t.size_policy = [](const hif::HoldAttempt&, std::size_t) { return false; };
  EXPECT_FALSE(t.dispatch(20, 3, 20, false, false, true));
  EXPECT_TRUE(t.dispatch(20, 3, 20, false, true, true));
  EXPECT_TRUE(t.attempts.back().size_stop && t.attempts.back().fill_stop);
  EXPECT_TRUE(t.dispatch(20, 3, 1, true, false, false));
}
