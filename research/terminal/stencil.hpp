///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file stencil.hpp
 * \brief Bounded Dirichlet stencil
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

#ifndef _HIF_RESEARCH_STENCIL_HPP
#define _HIF_RESEARCH_STENCIL_HPP

#include <cstddef>
#include <vector>

#include "hifir.hpp"

namespace research {
/// \brief Sorted CSR on interior nodes, x fastest, homogeneous Dirichlet
/// boundary.
/// \param[in] dim number of axes
/// \param[in] width interior nodes per axis
inline hif::CRS<double, int> stencil(int dim, int width) {
  hif_error_if(
      (dim != 2 && dim != 3) || width < 4 || width > (dim == 2 ? 448 : 100),
      "invalid grid");
  const int                   n = width * width * (dim == 3 ? width : 1);
  std::vector<std::ptrdiff_t> ptr(n + 1);
  std::vector<int>            col;
  std::vector<double>         val;
  col.reserve(n * (2 * dim + 1));
  val.reserve(col.capacity());
  const int strides[] = {1, width, width * width};
  for (int i = 0; i < n; ++i) {
    for (int j = dim - 1; j >= 0; --j)
      if (i / strides[j] % width) col.push_back(i - strides[j]);
    val.resize(col.size(), -1);
    col.push_back(i);
    val.push_back(2 * dim);
    for (int j = 0; j < dim; ++j)
      if (i / strides[j] % width != width - 1) col.push_back(i + strides[j]);
    val.resize(col.size(), -1);
    ptr[i + 1] = col.size();
  }
  return hif::CRS<double, int>(n, ptr.data(), col.data(), val.data());
}

}  // namespace research
#endif
