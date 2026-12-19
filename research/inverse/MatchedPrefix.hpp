///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/inverse/MatchedPrefix.hpp
 * \brief Bounded matching of inverse decisions within an attempt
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

#ifndef _HIF_RESEARCH_MATCHEDPREFIX_HPP
#define _HIF_RESEARCH_MATCHEDPREFIX_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <memory_resource>
#include <random>
#include <vector>

#include "hif/alg/HoldTrace.hpp"

namespace hif {
namespace research {

/// \brief Test a simplex using absolute Jacobian determinant over diameter^d.
/// \param[in] dimension two or three
/// \param[in] determinant signed determinant with edge vectors as columns
/// \param[in] diameter longest edge length
/// \return true for quality below 0.05
/// \ingroup fac
inline bool thin_simplex(int dimension, double determinant, double diameter) {
  hif_error_if((dimension != 2 && dimension != 3) || !std::isfinite(diameter) ||
                   !std::isfinite(determinant) || diameter <= 0 ||
                   determinant == 0,
               "invalid simplex geometry");
  double quality = std::abs(determinant);
  for (int i = 0; i < dimension; ++i) quality /= diameter;
  return quality < .05;
}

/// \brief Stream one build, retaining counts and one example per group.
/// \ingroup fac
struct MatchedPrefix {
  using Mask = std::vector<unsigned char>;
  using Key  = std::array<std::size_t,
                          8>;  ///< attempt, side, stages, degrees, local flag
  /// \brief Sufficient statistics and a reservoir sample
  struct Group {
    std::size_t  count = 0, marked = 0;
    InverseEvent example{};
  };
  using Stratum = std::array<Group, 2>;  ///< accepted, inverse
  static constexpr std::size_t max_strata = 32768;
  // A monotonic arena with no upstream fallback. Leave room for the
  // RNG, metadata and stdio. Stock does not allocate an arena.
  static constexpr std::size_t        arena_bytes = (64u << 20) - (64u << 10);
  std::size_t                         limit, bytes, missed = 0;
  const char*                         reason = nullptr;
  std::unique_ptr<std::byte[]>        storage;
  std::pmr::monotonic_buffer_resource arena;
  std::pmr::map<Key, Stratum>         strata;

  /// \brief Bound sampled groups separately from the decision counters.
  /// \param[in] keys maximum distinct strata
  /// \param[in] budget byte limit on the map arena
  explicit MatchedPrefix(std::size_t keys   = max_strata,
                         std::size_t budget = arena_bytes)
      : limit(std::min(keys, max_strata)),
        bytes(std::min(budget, arena_bytes)),
        storage(bytes ? new std::byte[bytes] : nullptr),
        arena(storage.get(), bytes, std::pmr::null_memory_resource()),
        strata(&arena) {}
  std::size_t     diagonal = 0, no_source = 0;
  std::mt19937_64 rng{827};

  /// \brief Consume one event. Use separate assembly maps for equations and
  /// unknowns.
  /// \param[in] e event before the decision is committed
  /// \param[in] eligible size after any planned exclusions
  /// \param[in] rows original active equation marks
  /// \param[in] cols original active unknown marks
  void add(const InverseEvent& e, std::size_t eligible, const Mask& rows,
           const Mask& cols) {
    if (reason) {
      ++missed;
      return;
    }
    using Decision = InverseEvent::Decision;
    hif_error_if(e.position >= eligible, "invalid candidate position");
    if (e.decision == Decision::diagonal) {
      ++diagonal;
      return;
    }
    const bool  upper = std::abs(e.upper.estimate) > std::abs(e.lower.estimate);
    const auto& side  = upper ? e.upper : e.lower;
    const bool  rejected = e.decision == Decision::inverse;
    hif_error_if(rejected != (std::abs(side.estimate) > e.limit),
                 "inconsistent inverse decision");
    if (!side.count || !side.absolute_sum) {
      hif_error_if(rejected, "inverse reject without an incoming term");
      ++no_source;
      return;
    }
    auto marked = [&](const InverseEvent::Pair& p) {
      return upper ? cols.at(p.col) != 0 : rows.at(p.row) != 0;
    };
    auto degree = [&](const InverseEvent::Pair& p) {
      return upper ? p.col_nnz : p.row_nnz;
    };
    const auto& c = e.candidate;
    const auto& j = side.source;
    hif_error_if(j.step >= c.step || c.step > e.position,
                 "invalid predecessor");
    Key  key{e.attempt,
            upper,
            10 * e.position / eligible,
            10 * c.step / eligible,
            10 * j.step / eligible,
            degree(c),
            degree(j),
            marked(c)};
    auto it = strata.lower_bound(key);
    if (it == strata.end() || it->first != key) {
      if (strata.size() >= limit) {
        reason = "keys";
      } else {
        try {
          it = strata.emplace_hint(it, key, Stratum{});
        } catch (const std::bad_alloc&) {
          reason = "bytes";
        }
      }
      if (reason) {
        ++missed;
        return;
      }
    }
    auto& group = it->second[rejected];
    group.marked += marked(j);
    ++group.count;
    if (!std::uniform_int_distribution<std::size_t>(0, group.count - 1)(rng))
      group.example = e;
  }

  /// \brief Inverse-count weighted difference over common support
  /// \param[in] attempt zero-based attempt ordinal
  /// \param[out] matched number of supported inverse rejects
  /// \return difference in marked source fractions
  double difference(std::size_t attempt, std::size_t& matched) const {
    hif_error_if(reason, "incomplete matched prefix");
    matched               = 0;
    double difference_sum = 0;
    for (const auto& item : strata) {
      if (item.first[0] != attempt) continue;
      const auto& a = item.second[0];
      const auto& r = item.second[1];
      if (!a.count || !r.count) continue;
      matched += r.count;
      difference_sum += r.marked - double(r.count) * a.marked / a.count;
    }
    hif_error_if(!matched, "no supported inverse rejects");
    return difference_sum / matched;
  }
};
}  // namespace research
}  // namespace hif
#endif
