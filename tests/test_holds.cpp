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
    Solver M;
    M.factorize(A, opts, 0, &trace);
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
