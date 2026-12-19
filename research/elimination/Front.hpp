///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/elimination/Front.hpp
 * \brief Signed sparse fronts in the original active coordinate systems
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

#ifndef _HIF_ELIMINATION_FRONT_HPP
#define _HIF_ELIMINATION_FRONT_HPP

#include <fstream>
#include <stdexcept>
#include <vector>

namespace front_probe {

/// \brief One scaled update before dropping, tagged by final disposition.
struct Entry {
  int    attempt, step, target, tag;  ///< zero-based indices and side/status
  double value;                       ///< signed multiplier
};
static_assert(sizeof(Entry) == 24);

/// \brief Buffer a single front while numerical and space filters run.
struct Front {
  std::ofstream       stream;
  std::vector<Entry>  entries;
  std::vector<size_t> positions;

  /// \brief Snapshot destinations before dropping in workspace order.
  /// \tparam Vector sparse workspace
  /// \tparam Lookup position to original ID
  /// \param[in] v workspace
  /// \param[in] lookup original axis map
  /// \param[in] attempt zero-based factorization attempt
  /// \param[in] step accepted prefix length
  /// \param[in] side zero for L, one for U
  template <class Vector, class Lookup>
  void begin(const Vector& v, Lookup lookup, int attempt, int step, int side) {
    if (!stream.is_open()) {
      stream.exceptions(std::ios::badbit | std::ios::failbit);
      stream.open("fronts.bin", std::ios::binary);
    }
    entries.clear();
    for (size_t k = 0; k < v.size(); ++k) {
      const size_t i = v.idx(k);
      if (positions.size() <= i) positions.resize(2 * i + 1);
      positions[i] = k;
      entries.push_back({attempt, step, int(lookup(i)), side * 3, v.val(k)});
    }
  }

  /// \brief Mark numerical survivors, then final survivors and write.
  /// \tparam Vector sparse workspace
  /// \param[in] v workspace after the filter
  /// \param[in] final true after the second filter
  template <class Vector>
  void mark(const Vector& v, bool final) {
    for (size_t k = 0; k < v.size(); ++k) {
      auto& e = entries.at(positions.at(v.idx(k)));
      if (e.value != v.val(k) || e.tag % 3 != int(final))
        throw std::runtime_error("inconsistent sparse filter");
      ++e.tag;
    }
    if (final && !entries.empty())
      stream.write(reinterpret_cast<const char*>(entries.data()),
                   entries.size() * sizeof(Entry));
  }
};
inline Front front;
}  // namespace front_probe
#endif
