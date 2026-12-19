///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file hif/alg/LoadDrop.hpp
 * \brief Signed discarded action in ordinary Crout columns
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

#ifndef _HIF_ALG_LOADDROP_HPP
#define _HIF_ALG_LOADDROP_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "hif/alg/prec_solve.hpp"
#include "hif/utils/log.hpp"

namespace hif {

/// \brief Optional general FP64 Crout experiment with equal local retention.
/// \ingroup fac
///
/// Attach to HoldTrace for the duration of factorization. Pivoting passes
/// (including AUTO fallback) use the original rules. IDs are zero based.
/// Each probe is an original equation vector. Normalize before setup if
/// uniform weighting of a batch is desired.
struct LoadDrop {
  using Vector = std::vector<double>;
  using Size   = std::size_t;
  std::vector<Vector> probes;
  bool absolute     = false;  ///< accumulate unsigned omissions for an ablation
  Size sample_limit = 32;     ///< maximum exchanges recorded per attempt

  /// \brief A changed decision relative to stock on the same prefix.
  struct Exchange {
    Size   column, pivot_row, removed, restored;  ///< original active IDs
    double out_value, in_value, gain;
    bool   numerical, out_in_block = false, in_in_block = false;
  };
  /// \brief Join by zero-based index into HoldTrace::attempts.
  struct Pass {
    Size attempt, candidates = 0, kept = 0, conflicts = 0, swaps = 0,
                  numerical = 0, block_in = 0, block_out = 0;
    double                gain = 0, omitted_l1 = 0, accumulated_l1 = 0;
    std::vector<Exchange> sample;
  };
  std::vector<Pass> passes;

  /// \brief Offline single-exchange experiment, independent of guard gains.
  /// \ingroup fac
  struct Replay {
    /// \brief Probe state just before a possible exchange.
    struct Probe {
      double y, out_debt, in_debt, out_mass, in_mass;
    };
    /// \brief One eligible column on the current prefix.
    struct Event {
      Size   attempt, slot, column, pivot, out, in, retained, candidates;
      double out_value, in_value, threshold;
      std::vector<Probe> probes;
    };
    Size target =
        0;  ///< zero scans stock, positive selects one one-based event
    std::vector<Event> events;  ///< includes discarded attempts
  };
  Replay* replay = nullptr;  ///< optional caller-owned replay, replaces guard

#ifndef DOXYGEN_SHOULD_SKIP_THIS
  struct State {
    Vector b, y, debt, mass;
  };
  std::vector<State>         state;
  std::vector<Size>          candidates, added, removed;
  std::vector<unsigned char> kept;

  void reset(Size n) {
    hif_error_if(probes.empty(), "supply at least one setup load");
    if (replay) {
      hif_error_if(absolute, "replay records both accounts in signed mode");
      replay->events.clear();
    }
    passes.clear();
    state.clear();
    for (const auto& b : probes) {
      hif_error_if(b.size() != n, "wrong setup load dimension");
      for (double x : b)
        hif_error_if(!std::isfinite(x), "nonfinite setup load");
      state.push_back({b, {}, {}, {}});
    }
  }

  // The uncompressed pivot position and every still eligible destination
  // keep their initial permutation slots, even across dynamic deferrals.
  template <class Scale, class Perm>
  void begin(Size attempt, Size m, const Scale& s, const Perm& p) {
    passes.emplace_back();
    passes.back().attempt = attempt;
    added.assign(m, 0);
    removed.assign(m, 0);
    kept.assign(m, 0);
    for (auto& w : state) {
      w.y.resize(m);
      w.debt.assign(m, 0);
      if (replay) w.mass.assign(m, 0);
      for (Size i = 0; i < m; ++i) w.y[i] = s[p[i]] * w.b[p[i]];
    }
  }

  template <class Sparse>
  void capture(const Sparse& l) {
    candidates.clear();
    for (Size i = 0; i < l.size(); ++i)
      if (Size(l.idx(i)) < kept.size()) candidates.push_back(l.idx(i));
  }

  // One exchange at most. Both sides must still be pivot candidates.
  // Ignore static tails and already deferred positions (possibly >= n).
  template <class Sparse, class Map, class IDs>
  void select(Size j, Sparse& l, double threshold, const Map& P,
              const IDs& rows, Size column) {
    auto& a = passes.back();
    a.block_in += added[j];
    a.block_out += removed[j];
    a.candidates += candidates.size();
    const auto& v      = l.vals();
    auto        action = [&](const State& w, Size i) {
      const double x = v[i] * w.y[j];
      return absolute ? std::abs(x) : x;
    };
    auto score = [&](Size i) {
      double sum = 0;
      for (const auto& w : state) {
        const double x = action(w, i);
        sum += x * (2 * w.debt[i] + x);
      }
      hif_error_if(!std::isfinite(sum), "nonfinite omission score");
      return sum;
    };

    Size donor = l.size(), count = 0;
    for (Size k = 0; k < l.size(); ++k) {
      const Size i = l.idx(k);
      if (i >= kept.size()) continue;
      kept[i] = 1;
      ++count;
      if (donor == l.size() || std::abs(v[i]) < std::abs(l.val(donor)) ||
          (std::abs(v[i]) == std::abs(l.val(donor)) && i < Size(l.idx(donor))))
        donor = k;
    }
    a.kept += count;
    if (count && count < candidates.size()) {
      ++a.conflicts;
      const Size   out  = l.idx(donor);
      const double cost = score(out);
      Size         in   = kept.size();
      double       best = cost;
      for (auto i : candidates) {
        if (kept[i] || v[i] == 0 || std::abs(v[i]) < .5 * std::abs(v[out]))
          continue;
        if (replay) {
          if (in == kept.size() || std::abs(v[i]) > std::abs(v[in]) ||
              (std::abs(v[i]) == std::abs(v[in]) && i < in))
            in = i;
          continue;
        }
        const double benefit = score(i);
        if (benefit > best || (benefit == best && benefit > cost && i < in)) {
          best = benefit;
          in   = i;
        }
      }
      if (replay && in != kept.size()) {
        auto& events = replay->events;
        events.push_back({a.attempt,
                          j,
                          column,
                          rows[P[j]],
                          rows[P[out]],
                          rows[P[in]],
                          count,
                          candidates.size(),
                          v[out],
                          v[in],
                          threshold,
                          {}});
        for (const auto& w : state)
          events.back().probes.push_back(
              {w.y[j], w.debt[out], w.debt[in], w.mass[out], w.mass[in]});
        if (events.size() == replay->target)
          best = score(in);
        else
          in = kept.size();
      }
      if (in != kept.size()) {
        kept[out]       = 0;
        kept[in]        = 1;
        l.inds()[donor] = in;
        ++added[in];
        ++removed[out];
        ++a.swaps;
        const bool numeric = std::abs(v[in]) <= threshold;
        a.numerical += numeric;
        a.gain += best - cost;
        if (a.sample.size() < sample_limit)
          a.sample.push_back({column, rows[P[j]], Size(P[out]), Size(P[in]),
                              v[out], v[in], best - cost, numeric});
      }
    }
    for (auto i : candidates) {
      for (auto& w : state) {
        if (kept[i]) {
          w.y[i] -= v[i] * w.y[j];
        } else {
          const double x = action(w, i);
          w.debt[i] += x;
          if (replay) w.mass[i] += std::abs(x);
          a.omitted_l1 += std::abs(x);
        }
      }
      kept[i] = 0;
    }
  }

  template <class Perm, class IDs>
  void finish(Size m, const Perm& p, const IDs& rows) {
    auto& a = passes.back();
    for (const auto& w : state)
      for (double x : w.debt) a.accumulated_l1 += std::abs(x);
    // At acceptance, the current slot is still the original position.
    // Counts were collected there, even if samples were suppressed.
    if (!m) a.block_in = a.block_out = 0;
    for (auto& e : a.sample) {
      e.in_in_block  = Size(p.inv()[e.restored]) < m;
      e.out_in_block = Size(p.inv()[e.removed]) < m;
      e.restored     = rows[e.restored];
      e.removed      = rows[e.removed];
    }
  }

  // Apply only the committed leading block, using the extracted coupling
  // from the input. Crout tails used to build the Schur matrix do not give
  // the next solve's right hand side.
  template <class Prec>
  void reduce(const Prec& prec) {
    const Size m = prec.m, n = prec.n;
    for (auto& w : state) {
      Vector work(n), next(n - m);
      for (Size i = 0; i < n; ++i) {
        const Size r = prec.p[i];
        work[i]      = prec.s[r] * w.b[r];
      }
      internal::prec_solve_ldu(prec.U_B, prec.d_B, prec.L_B, work);
      prec.E.multiply_nt_low(work.data(), next.data());
      for (Size i = m; i < n; ++i) next[i - m] = work[i] - next[i - m];
      w.b.swap(next);
    }
  }
#endif
};
}  // namespace hif
#endif
