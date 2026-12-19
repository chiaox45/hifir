///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////
/*!
 * \file bench/load/guard.cpp
 * \brief Small-grid bridge for lower-factor exchange diagnostics.
 * \author HIFIR contributors

\verbatim
Copyright (C) 2026 HIFIR contributors

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as published
by the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program. If not, see <https://www.gnu.org/licenses/>.
\endverbatim
 */

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <memory>
#include <numeric>
#include <vector>

#define HIF_THROW
#include "hifir.hpp"

namespace {
/// \brief Private handle for the serial calibration script.
struct Build {
  hif::DefaultHIF factor;
  hif::HoldTrace  trace;
  hif::LoadDrop   load;
};
using Size = std::size_t;
using IDs  = std::vector<Size>;
}  // namespace

extern "C" {
/// \brief Construct one factor from trusted native arrays.
/// \param[in] n number of active rows
/// \param[in] ptr CSR offsets
/// \param[in] col CSR column indices
/// \param[in] val CSR values
/// \param[in] tau common drop threshold
/// \param[in] alpha common fill multiplier
/// \param[in] count number of probe directions, zero for stock
/// \param[in] probes contiguous directions
/// \param[in] absolute use unsigned accumulation
/// \return owned handle or null on failure
Build* load_build(Size n, std::ptrdiff_t* ptr, int* col, double* val,
                  double tau, double alpha, Size count, double* probes,
                  int absolute) {
  try {
    if (!n || n > 4096 || count > 2) return nullptr;
    auto b       = std::make_unique<Build>();
    auto opts    = hif::DEFAULT_PARAMS;
    opts.threads = 1;
    opts.verbose = 0;
    opts.alpha_L = opts.alpha_U = alpha;
    opts.tau_L = opts.tau_U = tau;
    b->load.absolute        = absolute != 0;
    if (count) b->trace.load = &b->load;
    for (Size k = 0; k < count; ++k)
      b->load.probes.emplace_back(probes + k * n, probes + (k + 1) * n);
    hif::DefaultHIF::crs_type A(n, ptr, col, val, true);
    b->factor.factorize(A, opts, 0, &b->trace);
    return b.release();
  } catch (const std::exception& e) {
    std::fprintf(stderr, "%s\n", e.what());
    return nullptr;
  }
}

/// \brief Apply the same factor without iterative refinement.
/// \param[in] b build handle
/// \param[in] rhs original right hand side
/// \param[out] out solution buffer
/// \return zero on success
int load_solve(Build* b, double* rhs, double* out) {
  try {
    const auto         n = b->factor.nrows();
    hif::Array<double> u(n, rhs, true), x(n, out, true);
    b->factor.solve(u, x);
    return 0;
  } catch (...) {
    return 1;
  }
}

/// \brief Free the handle.
/// \param[in] b build handle
void load_free(Build* b) { delete b; }

/// \brief Stream labeled numeric records outside timed solves.
/// \param[in] b build handle
/// \param[in] emit synchronous callback with temporary storage
/// \return zero on success
int load_read(Build* b, void (*emit)(const char*, Size, const double*)) {
  try {
    auto row = [&](const char* label, auto... fields) {
      const double values[] = {double(fields)...};
      emit(label, sizeof...(fields), values);
    };
    const auto& t = b->trace;
    row("factor", b->factor.nnz(), t.row_ids.size(), t.rank, t.qr_seconds);
    for (const auto& a : t.attempts)
      row("attempt", a.level, a.pivot, a.retry, a.accepted, a.committed,
          a.diagonal, a.inverse, a.swaps, a.seconds, a.schur);
    for (const auto& a : b->load.passes) {
      row("pass", a.attempt, a.candidates, a.kept, a.conflicts, a.swaps,
          a.numerical, a.block_in, a.block_out, a.gain, a.omitted_l1,
          a.accumulated_l1);
      for (const auto& e : a.sample)
        row("exchange", a.attempt, e.column, e.pivot_row, e.removed, e.restored,
            e.out_value, e.in_value, e.gain, e.numerical, e.out_in_block,
            e.in_in_block);
    }
    IDs rows(b->factor.nrows());
    std::iota(rows.begin(), rows.end(), 0);
    IDs cols = rows;
    // levels() includes the terminal dense solver, stored inside the last
    // Prec. Iterating the stored blocks avoids a past-the-end access.
    for (const auto& p : b->factor.precs()) {
      row("level", p.n, p.m, p.L_B.nnz(), p.U_B.nnz(), p.E.nnz(), p.F.nnz());
      IDs r(p.n), c(p.n);
      for (Size i = 0; i < p.n; ++i) {
        r[i] = rows[p.p[i]];
        c[i] = cols[p.q[i]];
      }
      // Pack each (pivot unknown, destination equation) into an exact
      // integer below 2^24. One callback per level.
      std::vector<double> keys;
      keys.reserve(p.L_B.nnz());
      for (Size j = 0; j < p.m; ++j)
        for (auto it = p.L_B.row_ind_cbegin(j); it != p.L_B.row_ind_cend(j);
             ++it)
          keys.push_back(4096 * c[j] + r[*it]);
      if (!keys.empty()) emit("pattern", keys.size(), keys.data());
      rows.assign(r.begin() + p.m, r.end());
      cols.assign(c.begin() + p.m, c.end());
    }
    return 0;
  } catch (...) {
    return 1;
  }
}
}
