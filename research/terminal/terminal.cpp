///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file terminal.cpp
 * \brief Bounded Dirichlet stencil and terminal QR comparison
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

#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <string>

#include "../../examples/advanced/gmres.hpp"
#include "stencil.hpp"

namespace {
using Clock = std::chrono::steady_clock;

/// \brief Return elapsed wall seconds.
double elapsed(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

/// \brief Compare predicted avoided cubic work with sparse work at current
/// density.
/// \param[in] a committed attempt
/// \param[in] bytes matrix budget
bool adaptive(const hif::HoldAttempt& a, size_t bytes) {
  const double s = a.incoming - a.committed;
  if (!s) return true;
  const double f = s / a.incoming, degree = a.slots / s;
  return 16 * s * s <= bytes && s * s * (1 - f * f * f) <= 16 * degree * degree;
}

/// \brief Meter the unfiltered forward solve, including GMRES cycle
/// corrections.
struct Meter {
  hif::DefaultHIF factor;
  mutable array_t work;
  mutable double  apply = 0, ldu = 0;
  mutable int     calls = 0;
  /// \brief Apply the fixed right preconditioner.
  void solve(const array_t& b, array_t& x, bool transpose, size_t rank) const {
    hif_error_if(transpose, "expected forward solve");
    auto        start = Clock::now();
    const auto& p     = factor.precs();
    if (work.empty())
      work.resize(hif::compute_prec_work_space(p.cbegin(), p.cend()));
    hif::prec_solve(p.cbegin(), b, rank, x, work, &ldu);
    apply += elapsed(start);
    ++calls;
  }
};
}  // namespace

/// \brief Solve one bounded case and emit one JSON record per attempt and load.
int main(int argc, char** argv) {
  hif_error_if(argc != 6,
               "terminal dim width base|threshold|scale|mid|deep|adaptive rhs "
               "matrix_MiB");
  const int dim = std::stoi(argv[1]), width = std::stoi(argv[2]),
            rhs = std::stoi(argv[4]), mb = std::stoi(argv[5]);
  const std::string mode = argv[3];
  hif_error_if((dim != 2 && dim != 3) || width < 4 ||
                   width > (dim == 2 ? 448 : 100) || rhs < 1 || rhs > 8 ||
                   mb < 1 || mb > 512,
               "out of range");
  struct rlimit limit{};
  hif_error_if(getrlimit(RLIMIT_AS, &limit) || limit.rlim_cur > (12ULL << 30),
               "set address limit <=12 GiB");
  hif::HoldTrace trace;
  trace.dense_bytes = size_t(mb) << 20;
  auto opts         = hif::DEFAULT_PARAMS;
  opts.threads      = 1;
  opts.verbose      = 0;
  if (mode == "threshold" || mode == "deep") opts.dense_thres = 1;
  if (mode == "mid") opts.dense_thres = 512;
  if (mode == "deep" || mode == "mid" || mode == "scale")
    opts.c_d = 0;
  else if (mode == "adaptive")
    trace.size_policy = adaptive;
  else
    hif_error_if(mode != "base" && mode != "threshold", "unknown mode");
  const auto A = research::stencil(dim, width);
  Meter      meter;
  auto       start = Clock::now();
  meter.factor.factorize(A, opts, 0, &trace);
  const double setup = elapsed(start);
  for (const auto& a : trace.attempts)
    std::printf(
        R"({"level":%zu,"incoming":%zu,"committed":%zu,"pivot":%d,"retry":%d,"seconds":%.12g,"schur":%.12g,"slots":%zu,"fill_limit":%zu,"size_limit":%zu,"forced":%d,"fill_stop":%d,"size_stop":%d,"dense":%d})"
        "\n",
        a.level, a.incoming, a.committed, int(a.pivot), int(a.retry), a.seconds,
        a.schur, a.slots, a.fill_limit, a.size_limit, int(a.forced),
        int(a.fill_stop), int(a.size_stop), int(a.dense));
  std::mt19937 gen(19);
  double       total = setup;
  for (int k = 1; k <= rhs; ++k) {
    array_t b(A.nrows()), r(A.nrows());
    for (auto& v : b) v = (gen() & 1) ? 1. : -1.;
    meter.calls = 0;
    meter.apply = meter.ldu = 0;
    start                   = Clock::now();
    auto [x, flag, it]      = gmres_hif(A, b, meter, 30, 1.e-9, 300, 0);
    A.multiply(x, r);
    for (size_t i = 0; i < b.size(); ++i) r[i] -= b[i];
    const double residual = hif::norm2(r) / hif::norm2(b);
    const double solve    = elapsed(start);
    total += solve;
    struct rusage usage{};
    getrusage(RUSAGE_SELF, &usage);
    std::printf(
        R"({"rhs":%d,"n":%zu,"nnz":%zu,"fill":%zu,"s":%zu,"rank":%zu,"rss":%ld,"setup":%.12g,"qr":%.12g,"apply":%.12g,"ldu":%.12g,"solve":%.12g,"total":%.12g,"calls":%d,"it":%d,"flag":%d,"residual":)",
        k, A.nrows(), A.nnz(), meter.factor.nnz(), trace.row_ids.size(),
        trace.rank, usage.ru_maxrss * 1024, setup, trace.qr_seconds,
        meter.apply, meter.ldu, solve, total, meter.calls, it, flag);
    if (std::isfinite(residual))
      std::printf("%.17g", residual);
    else
      std::printf("null");
    std::puts("}");
    std::fflush(stdout);
    if (flag || !(residual <= 1.e-8)) return 1;
  }
}
