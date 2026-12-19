///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////
/*!
 * \file bench/load/guard.cpp
 * \brief Serial bridge for lower-factor exchange diagnostics.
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
#include <cstdint>
#include <cstdio>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using Record = std::vector<double>;
thread_local std::vector<Record> schurs;

/// \brief Cap even null-trace builds, fingerprint only replay builds.
/// \tparam Matrix CSR type
/// \tparam Trace optional trace type
/// \param[in] s outgoing Schur matrix
/// \param[in] trace trace or null
/// \param[in] dense stock terminal dispatch
template <class Matrix, class Trace>
void audit_schur(const Matrix& s, const Trace* trace, bool dense) {
  // 64 MiB for a square FP64 matrix and backup. No policy overrides.
  if (dense && s.nrows() > 2048)
    throw std::length_error("dense budget exceeded");
  if (!trace || !trace->load || !trace->load->replay) return;
  std::uint64_t h   = 14695981039346656037ULL;
  auto          mix = [&](const auto& a, std::size_t n) {
    if (!n) return;
    const auto* p = reinterpret_cast<const unsigned char*>(&a[0]);
    for (std::size_t k = 0; k < n * sizeof(a[0]); ++k)
      h = (h ^ p[k]) * 1099511628211ULL;
  };
  if (s.nrows()) mix(s.ind_start(), s.nrows() + 1);
  mix(s.col_ind(), s.nnz());
  const auto pattern = h;
  mix(s.vals(), s.nnz());
  schurs.push_back({double(trace->attempts.size() - 1), double(s.nnz()),
                    double(pattern >> 32), double(pattern & 0xffffffff),
                    double(h >> 32), double(h & 0xffffffff)});
}
}  // namespace
#define HIF_SCHUR_AUDIT(S, trace, dense) audit_schur(S, trace, dense)

#define HIF_THROW
#include "hifir.hpp"

namespace {
/// \brief Private handle for the serial calibration script.
struct Build {
  hif::DefaultHIF       factor;
  hif::HoldTrace        trace;
  hif::LoadDrop         load;
  hif::LoadDrop::Replay replay;
  std::vector<Record>   schur;
  bool                  experiment = false;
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

/// \brief Build one offline replay from trusted native arrays.
/// \param[in] n active equations
/// \param[in] ptr CSR offsets
/// \param[in] col CSR indices
/// \param[in] val CSR values
/// \param[in] probes four contiguous unit vectors
/// \param[in] target -3 default, -2 off, -1 trace, 0 scan, positive edit
/// \return owned handle or null on error
Build* replay_build(Size n, std::ptrdiff_t* ptr, int* col, double* val,
                    double* probes, int target) {
  try {
    if (!n || n > 65536 || target < -3) return nullptr;
    auto b        = std::make_unique<Build>();
    b->experiment = true;
    auto opts     = hif::DEFAULT_PARAMS;
    opts.threads  = 1;
    opts.verbose  = 0;
    if (target != -3) {
      opts.alpha_L = opts.alpha_U = 3;
      opts.tau_L = opts.tau_U = .01;
    }
    if (target >= 0) {
      b->trace.load    = &b->load;
      b->load.replay   = &b->replay;
      b->replay.target = target;
      for (Size k = 0; k < 4; ++k)
        b->load.probes.emplace_back(probes + k * n, probes + (k + 1) * n);
    }
    schurs.clear();
    hif::DefaultHIF::crs_type A(n, ptr, col, val, true);
    b->factor.factorize(A, opts, 0, target < -1 ? nullptr : &b->trace);
    b->schur.swap(schurs);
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
    if (b->experiment) {
      row("factor", b->factor.nnz(), b->factor.schur_size(),
          b->factor.schur_rank(), t.qr_seconds);
      for (const auto& e : b->replay.events) {
        Record v = {double(e.attempt),  double(e.slot),      double(e.column),
                    double(e.pivot),    double(e.out),       double(e.in),
                    e.out_value,        e.in_value,          e.threshold,
                    double(e.retained), double(e.candidates)};
        for (const auto& p : e.probes)
          v.insert(v.end(),
                   {p.y, p.out_debt, p.in_debt, p.out_mass, p.in_mass});
        emit("event", v.size(), v.data());
      }
      for (const auto& v : b->schur) emit("schur", v.size(), v.data());
    } else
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
      if (b->experiment) {
        Record map;
        for (Size i = 0; i < p.n; ++i)
          map.push_back(double(r[i] * b->factor.nrows() + c[i]));
        emit("map", map.size(), map.data());
      }
      // Keep the original packing for the small calibration bridge.
      const Size          stride = b->experiment ? b->factor.nrows() : 4096;
      std::vector<double> keys;
      keys.reserve(p.L_B.nnz());
      for (Size j = 0; j < p.m; ++j)
        for (auto it = p.L_B.row_ind_cbegin(j); it != p.L_B.row_ind_cend(j);
             ++it)
          keys.push_back(stride * c[j] + r[*it]);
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
