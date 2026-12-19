///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file hif/alg/HoldTrace.hpp
 * \brief Optional matched-pair reservations and attempt accounting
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

#ifndef _HIF_ALG_HOLDTRACE_HPP
#define _HIF_ALG_HOLDTRACE_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numeric>
#include <type_traits>
#include <vector>

#include "hif/alg/LoadDrop.hpp"
#include "hif/utils/log.hpp"

namespace hif {
/// \brief One Crout pass, including discarded AUTO passes
/// \ingroup fac
struct HoldAttempt {
  std::size_t level, incoming, planned, preprocessed, eligible;
  bool        pivot, retry = false;
  std::size_t accepted = 0, diagonal = 0, inverse = 0, swaps = 0, committed = 0;
  std::size_t slots = 0, fill_limit = 0, size_limit = 0;
  bool   forced = false, fill_stop = false, size_stop = false, dense = false;
  double seconds = 0, schur = 0;
};

/// \brief One decision in the original active coordinates
/// \ingroup fac
struct InverseEvent {
  /// \brief Candidate or accepted predecessor at this level
  struct Pair {
    std::size_t row, col;          ///< original active IDs
    std::size_t row_nnz, col_nnz;  ///< incoming structural counts
    std::size_t step;              ///< accepted prefix length before this pair
  };
  /// \brief One side of the signed triangular estimate
  struct Side {
    double      estimate = 0, sum = 0, absolute_sum = 0;
    std::size_t count = 0;
    Pair        source{};  ///< valid when count is positive
    double      coefficient = 0, previous = 0, product = 0;

#ifndef DOXYGEN_SHOULD_SKIP_THIS
    void add(Pair from, double entry, double value) {
      const double term = entry * value;
      sum += term;
      absolute_sum += std::abs(term);
      if (!count || std::abs(term) > std::abs(product) ||
          (std::abs(term) == std::abs(product) && from.step < source.step)) {
        source      = from;
        coefficient = entry;
        previous    = value;
        product     = term;
      }
      ++count;
    }
#endif
  };
  enum class Decision { accepted, diagonal, inverse };
  std::size_t attempt, position;  ///< zero-based attempt and eligible ordinal
  Pair        candidate;
  Decision    decision;
  double      limit;
  Side        lower{}, upper{};  ///< unavailable for diagonal rejects
};

/// \brief Optional FP64 QRCP experiment. Supply paired, zero-based active IDs.
/// \ingroup fac
struct HoldTrace {
  using IDs = std::vector<std::size_t>;
  /// \brief Optional size decision for research runs after a committed level.
  /// Forced stops, fill stops and the allocation budget remain binding.
  bool (*size_policy)(const HoldAttempt&, std::size_t) = nullptr;
  IDs         rows, cols;           ///< paired requests in input coordinates
  bool        first_only  = false;  ///< release after one committed level
  std::size_t dense_bytes = 64u << 20;  ///< cap on matrix plus QRCP backup
  std::vector<HoldAttempt>                 attempts;
  std::function<void(const InverseEvent&)> observe;  ///< synchronous, optional
  IDs         row_ids, col_ids;  ///< surviving original IDs in Schur order
  std::size_t terminal_nnz = 0, rank = 0;
  double      qr_seconds = 0;
  bool        entered    = false;
  LoadDrop*   load       = nullptr;  ///< optional caller-owned L guard

#ifndef DOXYGEN_SHOULD_SKIP_THIS
  using Clock = std::chrono::steady_clock;
  Clock::time_point start, qr_start;
  std::vector<bool> held_r, held_c;

  void reset(std::size_t n) {
    hif_error_if(rows.size() != cols.size(), "unpaired holds");
    auto init = [n](const IDs& requested, IDs& ids, std::vector<bool>& held) {
      ids.resize(n);
      std::iota(ids.begin(), ids.end(), std::size_t(0));
      held.assign(n, false);
      for (auto id : requested) {
        hif_error_if(id >= n || held[id], "invalid or duplicate hold %zd", id);
        held[id] = true;
      }
    };
    init(rows, row_ids, held_r);
    init(cols, col_ids, held_c);
    attempts.clear();
    if (load) load->reset(n);
    terminal_nnz = rank = 0;
    qr_seconds          = 0;
    entered             = false;
  }

  // Keep the matched pair together if either endpoint is reserved.
  // Never promote a position previously excluded by preprocessing.
  template <class Perm>
  std::size_t partition(std::size_t level, bool pivot, std::size_t m, Perm& p,
                        Perm& q) {
    const auto count = first_only && level > 1 ? 0 : rows.size();
    attempts.push_back({level, row_ids.size(), count, m, m, pivot});
    if (!count) return m;
    auto&       a = attempts.back();
    IDs         tail_r, tail_c;
    std::size_t k = 0;
    for (std::size_t i = 0; i < m; ++i) {
      if (held_r[row_ids[p[i]]] || held_c[col_ids[q[i]]]) {
        tail_r.push_back(p[i]);
        tail_c.push_back(q[i]);
      } else {
        p[k]   = p[i];
        q[k++] = q[i];
      }
    }
    std::copy(tail_r.begin(), tail_r.end(), p().begin() + k);
    std::copy(tail_c.begin(), tail_c.end(), q().begin() + k);
    p.build_inv();
    q.build_inv();
    return a.eligible = k;
  }

  // Read the same retained incidences as update_kappa, before a deferral
  // moves them or the next candidate overwrites the current estimate.
  template <class Perm, class CRS, class CCS, class Array, class Visit>
  void emit(std::size_t position, std::size_t step, InverseEvent::Decision why,
            double limit, const Perm& p, const Perm& q, const CRS& rows_in,
            const CCS& cols_in, const Array& lower, const Array& upper,
            bool mirror, Visit visit) const {
    if (!observe) return;
    auto pair = [&](std::size_t i, std::size_t ordinal) {
      return InverseEvent::Pair{row_ids[p[i]], col_ids[q[i]],
                                rows_in.nnz_in_row(p[i]),
                                cols_in.nnz_in_col(q[i]), ordinal};
    };
    InverseEvent event{attempts.size() - 1, position, pair(position, step), why,
                       limit};
    if (why != InverseEvent::Decision::diagonal) {
      event.lower.estimate = lower[step];
      event.upper.estimate = upper[step];
      visit([&](bool is_upper, std::size_t j, double entry) {
        auto& side = is_upper ? event.upper : event.lower;
        side.add(pair(j, j), entry, is_upper ? upper[j] : lower[j]);
      });
      if (mirror) event.lower = event.upper;
    }
    observe(event);
  }

  template <class I>
  void record(std::size_t m, const I* c, std::size_t swaps) {
    auto& a    = attempts.back();
    a.accepted = m;
    a.diagonal = c[0];
    a.inverse  = c[1];
    a.swaps    = swaps;
#  ifdef HIF_ALLOCATION_AUDIT
    HIF_ALLOCATION_AUDIT(counts(a));
#  endif
    hif_error_if(a.accepted + a.diagonal + a.inverse != a.eligible,
                 "unaccounted pivot candidates");
  }

  template <class Perm>
  void commit(std::size_t m, const Perm& p, const Perm& q) {
    auto& a = attempts.back();
#  ifdef HIF_ALLOCATION_AUDIT
    HIF_ALLOCATION_AUDIT(maps(m, row_ids.size(), col_ids.size()));
#  endif
    a.committed  = m;
    auto advance = [&](IDs& ids, const Perm& perm,
                       const std::vector<bool>& held) {
      IDs next;
      next.reserve(ids.size() - m);
      for (std::size_t i = 0; i < ids.size(); ++i) {
        const std::size_t j = perm[i];
        hif_error_if(j >= ids.size() || std::size_t(perm.inv()[j]) != i,
                     "invalid final permutation");
        hif_error_if(i < m && a.planned && held[ids[j]],
                     "reserved ID eliminated");
        if (i >= m) next.push_back(ids[j]);
      }
      ids.swap(next);
    };
    advance(row_ids, p, held_r);
    advance(col_ids, q, held_c);
  }

  /// \brief Record overlapping reasons and optionally replace only the size
  /// test.
  bool dispatch(std::size_t slots, std::size_t fill_limit,
                std::size_t size_limit, bool forced, bool fill_stop,
                bool size_stop) {
    auto& a      = attempts.back();
    a.slots      = slots;
    a.fill_limit = fill_limit;
    a.size_limit = size_limit;
    a.forced     = forced;
    a.fill_stop  = fill_stop;
    a.size_stop  = size_stop;
    a.dense      = forced || fill_stop ||
              (size_policy ? size_policy(a, dense_bytes) : size_stop);
    return a.dense;
  }

  void budget(std::size_t n, std::size_t nnz) {
    hif_error_if(n && n > dense_bytes / (2 * sizeof(double)) / n,
                 "QRCP matrices exceed budget");
    terminal_nnz = nnz;
  }

  void enter(std::size_t n) {
    hif_error_if(n != row_ids.size() || n != col_ids.size(),
                 "wrong QRCP input size");
    if (attempts.back().planned) {
      hif_error_if(std::count_if(row_ids.begin(), row_ids.end(),
                                 [&](auto i) { return held_r[i]; }) !=
                       std::ptrdiff_t(rows.size()),
                   "lost QRCP row");
      hif_error_if(std::count_if(col_ids.begin(), col_ids.end(),
                                 [&](auto i) { return held_c[i]; }) !=
                       std::ptrdiff_t(cols.size()),
                   "lost QRCP column");
    }
    entered  = true;
    qr_start = Clock::now();
  }
  void finish(bool retry) {
#  ifdef HIF_ALLOCATION_AUDIT
    HIF_ALLOCATION_AUDIT(finish(retry));
#  endif
    attempts.back().retry = retry;
    attempts.back().seconds =
        std::chrono::duration<double>(Clock::now() - start).count();
  }
#endif
};
}  // namespace hif
#endif
