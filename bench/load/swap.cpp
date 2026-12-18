///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////
/*!
 * \file bench/load/swap.cpp
 * \brief Count applications at a stagnating first projection.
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

#include <cmath>
#include <cstdio>

#include "../../examples/advanced/gmres.hpp"

namespace {
/// \brief Two-coordinate swap with an observed product counter.
struct Swap {
  mutable int calls = 0;  ///< products
  /// \brief Apply the swap.
  /// \param[in] v input
  /// \param[out] w output
  void multiply(const array_t& v, array_t& w) const {
    ++calls;
    w[0] = v[1];
    w[1] = v[0];
  }
};

/// \brief Identity action including calls for cycle updates.
struct Identity {
  mutable int calls = 0;  ///< solves
  /// \brief Apply identity regardless of transpose and rank.
  /// \param[in] v input
  /// \param[out] w output
  /// \param[in] trans ignored transpose flag
  /// \param[in] rank ignored rank
  void solve(const array_t& v, array_t& w, bool /*trans*/,
             array_t::size_type /*rank*/) const {
    ++calls;
    w[0] = v[0];
    w[1] = v[1];
  }
};
}  // namespace

/// \brief Verify the example's actual stop independently of two-step
/// diagnostics.
int main() {
  Swap     a;
  Identity g;
  array_t  b(2);
  b[0]                             = 1;
  b[1]                             = 0;
  const auto [x, flag, iterations] = gmres_hif(a, b, g, 2, 1e-10, 2, 0);
  const double rho                 = std::hypot(b[0] - x[1], b[1] - x[0]);
  std::printf(
      "{\"flag\":%d,\"iterations\":%d,\"products\":%d,\"solves\":%d,\"rho\":%."
      "17g,\"rho2\":null}\n",
      flag, iterations, a.calls, g.calls, rho);
  return !(flag == STAGNATED && iterations == 0 && a.calls == 1 &&
           g.calls == 2 && rho == 1);
}
