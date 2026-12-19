///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file test_load_drop.cpp
 * \brief Load-aware Crout exchange checks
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
using Vector = std::vector<double>;

/// \brief Reversing one sign cancels two omissions. A smaller local
/// defect can still give a worse one-dimensional projection.
TEST(LoadDrop, SignTwins) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 4, 7};
  int            cols[] = {0, 1, 1, 2, 0, 1, 3};
  double         val[]  = {1, 1, .11, 1, .09, .09, 1};
  Matrix         A(4, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.tau_L = opts.tau_U = .30;
  Solver stock, guarded;
  stock.factorize(A, opts);
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load = &g;
  EXPECT_THROW(guarded.factorize(A, opts, 0, &t), std::runtime_error);
  g.probes = {{1}};
  EXPECT_THROW(guarded.factorize(A, opts, 0, &t), std::runtime_error);
  for (double sign : {1., -1.}) {
    g.probes = {{1, sign, 0, 10}};
    guarded.factorize(A, opts, 0, &t);
    ASSERT_EQ(guarded.nnz(), stock.nnz());
    ASSERT_EQ(g.passes.size(), 1u);
    const auto& a = g.passes.front();
    EXPECT_EQ(a.conflicts, 1u);
    EXPECT_EQ(a.kept, 1u);
    EXPECT_EQ(a.swaps, sign > 0 ? 1u : 0u);
    EXPECT_EQ(a.block_in, a.swaps);
    EXPECT_EQ(a.block_out, a.swaps);
    EXPECT_EQ(a.numerical, a.swaps);
    EXPECT_NEAR(a.accumulated_l1, sign > 0 ? .20 : 0., 1e-14);
    if (sign < 0) continue;
    ASSERT_EQ(a.sample.size(), 1u);
    const auto& e = a.sample.front();
    EXPECT_EQ(e.column, 1u);
    EXPECT_EQ(e.pivot_row, 1u);
    EXPECT_EQ(e.removed, 2u);
    EXPECT_EQ(e.restored, 3u);
    EXPECT_TRUE(e.in_in_block && e.out_in_block);
    EXPECT_NEAR(e.gain, .0122, 1e-14);
    EXPECT_EQ(*guarded.prec(0).L_B.row_ind_cbegin(1), 3);
    // Form both images explicitly, minimizing over their spans.
    auto project = [&](Solver& M) {
      hif::Array<double> b(4, g.probes[0].data(), true), x(4), w(4);
      M.solve(b, x);
      A.multiply_nt_low(x.data(), w.data());
      double num = 0, den = 0, defect = 0, residual = 0;
      for (int i = 0; i < 4; ++i) {
        num += b[i] * w[i];
        den += w[i] * w[i];
        defect += std::pow(b[i] - w[i], 2);
      }
      for (int i = 0; i < 4; ++i)
        residual += std::pow(b[i] - num / den * w[i], 2);
      return std::make_pair(defect, residual);
    };
    const auto before = project(stock), after = project(guarded);
    EXPECT_NEAR(before.first, .0324, 1e-14);
    EXPECT_NEAR(after.first, .0202, 1e-14);
    EXPECT_GT(after.second, before.second);
  }
  // Unsigned misses cancellation, the two-probe objective preserves stock.
  g.absolute = true;
  guarded.factorize(A, opts, 0, &t);
  EXPECT_EQ(g.passes.front().swaps, 1u);
  g.absolute = false;
  g.probes.push_back({1, 1, 0, 10});
  guarded.factorize(A, opts, 0, &t);
  EXPECT_EQ(g.passes.front().swaps, 0u);
}

/// \brief A one-entry cap forces a space exchange after a deferral.
/// The restored row itself later defers and only the coupling survives.
TEST(LoadDrop, SpaceAndTail) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 3, 5, 8, 10};
  int            cols[] = {0, 1, 2, 2, 3, 1, 2, 4, 1, 5};
  double         val[]  = {.1, 1, 1, .11, 1, .09, .09, .1, .25, 1};
  Matrix         A(6, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.alpha_L               = .25;
  opts.tau_L = opts.tau_U = 0;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load   = &g;
  g.probes = {{0, 1, 1, 0, 0, 0}};
  Solver M;
  M.factorize(A, opts, 0, &t);
  const auto& a = g.passes.front();
  ASSERT_EQ(a.swaps, 1u);
  EXPECT_EQ(a.numerical, 0u);
  EXPECT_EQ(a.block_in, 0u);
  EXPECT_EQ(a.block_out, 1u);
  ASSERT_EQ(a.sample.size(), 1u);
  EXPECT_EQ(a.sample.front().column, 2u);
  EXPECT_EQ(a.sample.front().restored, 4u);
  EXPECT_FALSE(a.sample.front().in_in_block);
  EXPECT_EQ(M.prec(0).E.nnz(), 2u);
  EXPECT_EQ(M.prec(0).L_B.nnz(), 1u);
}

/// \brief A dropped .09 coupling must still reduce the next load.
/// All second-level diagonals fail and AUTO retries without the guard.
TEST(LoadDrop, ReducedLoad) {
  std::vector<std::ptrdiff_t> ptr{0};
  std::vector<int>            col;
  Vector                      val;
  for (int i = 0; i < 200; ++i) {
    if (i % 2) {
      col.push_back(i - 1);
      val.push_back(.09);
    }
    col.push_back(i);
    val.push_back(i % 2 ? .1 : 1.);
    ptr.push_back(col.size());
  }
  Matrix A(200, ptr.data(), col.data(), val.data(), true);
  auto   opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = opts.dense_thres = 1;
  opts.c_d                                      = 0;
  opts.tau_L = opts.tau_U = .30;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load   = &g;
  g.probes = {Vector(200, 1.)};
  Solver M;
  M.factorize(A, opts, 0, &t);
  ASSERT_EQ(t.attempts.size(), 3u);
  EXPECT_TRUE(t.attempts[1].retry);
  EXPECT_TRUE(t.attempts[2].pivot);
  ASSERT_EQ(g.passes.size(), 2u);
  EXPECT_EQ(g.passes[1].attempt, 1u);
  ASSERT_EQ(g.state.front().b.size(), 100u);
  for (double x : g.state.front().b) EXPECT_NEAR(x, .91, 1e-14);
}

/// \brief Replay the leading solve in stored order after matching and scaling.
TEST(LoadDrop, Permuted) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 3, 4};
  int            cols[] = {1, 2, 3, 0};
  double         val[]  = {1, 2, 3, 4};
  Matrix         A(4, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.symm_pre_lvls  = 0;
  opts.threads        = 1;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load   = &g;
  g.probes = {{2, 4, 6, 8}};
  Solver M;
  M.factorize(A, opts, 0, &t);
  const auto& p = M.prec(0);
  ASSERT_EQ(p.m, 4u);
  for (int i = 0; i < 4; ++i) {
    EXPECT_NE(p.p[i], p.q[i]);
    EXPECT_DOUBLE_EQ(g.state.front().y[i], p.s[p.p[i]] * g.probes[0][p.p[i]]);
  }
}

/// \brief Discard a real exchange on an AUTO retry. The resulting action
/// must agree with the pivot-only build even when sampling is disabled.
TEST(LoadDrop, DiscardedExchange) {
  std::vector<std::ptrdiff_t> ptr{0, 1, 2, 4, 7};
  std::vector<int>            col{0, 1, 1, 2, 0, 1, 3};
  Vector                      val{1, 1, .11, 1, .09, .09, 1};
  for (int i = 4; i < 20; ++i) {
    col.push_back(i);
    val.push_back(.1);
    ptr.push_back(col.size());
  }
  Matrix A(20, ptr.data(), col.data(), val.data(), true);
  auto   opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.tau_L = opts.tau_U = .3;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load         = &g;
  g.probes       = {Vector(20, 1.)};
  g.sample_limit = 0;
  Solver retry, direct;
  retry.factorize(A, opts, 0, &t);
  ASSERT_EQ(g.passes.size(), 1u);
  EXPECT_EQ(g.passes.front().swaps, 1u);
  EXPECT_EQ(g.passes.front().block_in, 0u);
  EXPECT_EQ(g.passes.front().block_out, 0u);
  EXPECT_TRUE(g.passes.front().sample.empty());
  ASSERT_EQ(t.attempts.size(), 2u);
  EXPECT_TRUE(t.attempts.front().retry);
  EXPECT_TRUE(t.attempts.back().pivot);
  opts.pivot = hif::PIVOTING_ON;
  direct.factorize(A, opts);
  hif::Array<double> b(20, 1.), x(20), y(20);
  retry.solve(b, x);
  direct.solve(b, y);
  for (int i = 0; i < 20; ++i) EXPECT_DOUBLE_EQ(x[i], y[i]);
}

/// \brief Both omission modes must propagate the signed retained term.
/// The second setup coordinate is zero but the pivot sees -1/4. The last
/// RHS coordinate is downstream of the choice and cannot affect the gain.
TEST(LoadDrop, SignedForwardState) {
  std::ptrdiff_t ptr[]  = {0, 1, 3, 5, 8};
  int            cols[] = {0, 0, 1, 1, 2, 0, 1, 3};
  double         val[]  = {1, -.25, 1, .11, 1, .09, .075, 1};
  Matrix         A(4, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.tau_L = opts.tau_U = .30;
  Solver         M;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load = &g;
  for (bool absolute : {false, true}) {
    g.absolute = absolute;
    for (double tail : {0., -7.}) {
      g.probes = {{-1, 0, 0, tail}};
      M.factorize(A, opts, 0, &t);
      const auto& a = g.passes.front();
      ASSERT_EQ(a.swaps, 1u);
      ASSERT_EQ(a.sample.size(), 1u);
      EXPECT_EQ(a.sample.front().column, 1u);
      EXPECT_EQ(a.sample.front().restored, 3u);
      EXPECT_NEAR(a.gain, .01875 * (2 * .09 + .01875) - .0275 * .0275, 1e-15);
      const auto& w = g.state.front();
      EXPECT_DOUBLE_EQ(w.y[1], -.25);
      EXPECT_DOUBLE_EQ(w.y[3], tail + .01875);
      EXPECT_DOUBLE_EQ(w.debt[2], absolute ? .0275 : -.0275);
      EXPECT_DOUBLE_EQ(w.debt[3], absolute ? .09 : -.09);
    }
  }
}

/// \brief A beneficial local exchange is still forbidden below the
/// half-magnitude boundary. Exactly half is eligible. Flipping and
/// scaling a setup direction preserves decisions and scales gain quadratically.
TEST(LoadDrop, CoefficientFloor) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 4, 7};
  int            cols[] = {0, 1, 1, 2, 0, 1, 3};
  double         val[]  = {1, 1, .125, 1, .09375, .0625, 1};
  Matrix         A(4, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.tau_L = opts.tau_U = .30;
  Solver         M;
  hif::HoldTrace t;
  hif::LoadDrop  g;
  t.load = &g;
  for (double x : {1., -2.}) {
    g.probes = {{2 * x, x, 0, 0}};
    M.factorize(A, opts, 0, &t);
    ASSERT_EQ(g.passes.front().swaps, 1u);
    EXPECT_DOUBLE_EQ(g.passes.front().gain,
                     x * x * (.0625 * (.375 + .0625) - .125 * .125));
  }
  val[5] = .05;
  M.factorize(A, opts, 0, &t);
  EXPECT_EQ(g.passes.front().conflicts, 1u);
  EXPECT_EQ(g.passes.front().swaps, 0u);
  EXPECT_EQ(*M.prec(0).L_B.row_ind_cbegin(1), 2);
}
/// \brief Replay indexes the full stream and can override a negative score.
TEST(LoadDrop, SingleReplay) {
  std::ptrdiff_t ptr[]  = {0, 1, 2, 4, 7, 8, 9, 11, 14};
  int            cols[] = {0, 1, 1, 2, 0, 1, 3, 4, 5, 5, 6, 4, 5, 7};
  double         val[] = {1, 1, .11, 1, .09, .09, 1, 1, 1, .11, 1, .09, .09, 1};
  Matrix         A(8, ptr, cols, val, true);
  auto           opts = hif::DEFAULT_PARAMS;
  opts.no_pre = opts.threads = 1;
  opts.tau_L = opts.tau_U = .3;
  hif::LoadDrop         g;
  hif::LoadDrop::Replay replay;
  hif::HoldTrace        t;
  g.probes = {{1, 1, 0, 0, 1, -1, 0, 0}};
  g.replay = &replay;
  t.load   = &g;
  Solver M;
  for (unsigned target : {0u, 2u, 1u}) {
    replay.target = target;
    M.factorize(A, opts, 0, &t);
    ASSERT_EQ(replay.events.size(), 2u);
    EXPECT_EQ(g.passes.front().swaps, target ? 1u : 0u);
    for (unsigned i = 0; i < 2; ++i) {
      const auto& e = replay.events[i];
      EXPECT_EQ(e.column, 4 * i + 1);
      EXPECT_EQ(e.retained, 1u);
      EXPECT_EQ(e.candidates, 2u);
      EXPECT_DOUBLE_EQ(e.probes.front().in_mass, .09);
      EXPECT_EQ(*M.prec(0).L_B.row_ind_cbegin(e.column),
                4 * i + 2 + (target == i + 1));
    }
    if (target == 2) EXPECT_LT(g.passes.front().gain, 0.);
  }
}
}  // namespace
