///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/inverse/Nodal.hpp
 * \brief Conforming nodal simplices with localized distortions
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

#ifndef _HIF_RESEARCH_NODAL_HPP
#define _HIF_RESEARCH_NODAL_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>

#include "MatchedPrefix.hpp"

namespace hif {
namespace research {

/// \brief Scalar Dirichlet P1 on a square or cube with unit lattice spacing.
/// Original active equation and unknown IDs coincide, x fastest.
/// \ingroup fac
struct Nodal {
  enum class Shape { regular, irregular, thin };
  using Point = std::array<double, 3>;
  std::vector<std::ptrdiff_t> ptr{0};
  std::vector<int>            col;
  std::vector<double>         val;
  MatchedPrefix::Mask         marked, shifted;
  std::size_t                 cells = 0, thin_cells = 0;
  double min_quality = std::numeric_limits<double>::infinity(), volume = 0;

  /// \brief Assemble from small Cartesian neighborhoods, discarding each cell.
  /// \param[in] d dimension, two or three
  /// \param[in] w active width per axis
  /// \param[in] seed variation of orientations and interior displacements
  /// \param[in] shape regular, irregular or locally compressed
  Nodal(int d, int w, unsigned seed, Shape shape) {
    hif_error_if((d != 2 && d != 3) || w < 5 || w > (d == 2 ? 448 : 100),
                 "unsupported nodal extent");
    const int    n         = w * w * (d == 2 ? 1 : w);
    const int    slots     = d == 2 ? 9 : 27;
    const int    side      = w + 2;
    const int    strides[] = {1, side, side * side};
    const int    active[]  = {1, w, w * w};
    const int    local[]   = {1, 3, 9};
    const bool   varied    = shape != Shape::regular;
    std::mt19937 gen(seed);
    // Reflections depend on the interval along their own axis. Adjacent
    // cubes therefore agree on both tangential directions of a shared face.
    std::vector<unsigned> flip(d * side);
    for (auto& f : flip) f = varied ? gen() & 1u : 0;
    std::vector<Point> coords(side * side * (d == 2 ? 1 : side));
    std::vector<int>   ids(coords.size(), -1);
    marked.resize(n);
    shifted.resize(n);
    for (int z = 0; z < (d == 2 ? 1 : side); ++z)
      for (int y = 0; y < side; ++y)
        for (int x = 0; x < side; ++x) {
          int   node = x + side * (y + side * z);
          auto& p    = coords[node];
          p          = {double(x), double(y), double(z)};
          if (x == 0 || x > w || y == 0 || y > w ||
              (d == 3 && (z == 0 || z > w)))
            continue;
          ids[node] = x - 1 + w * (y - 1 + w * (d == 2 ? 0 : z - 1));
          if (!varied) continue;
          // Leave a one-ring of exact lattice points around isolated moved
          // vertices, so a 0.98 translation cannot cross an incident face.
          auto distance = [](int i) { return std::abs((i + 1) % 6 - 3); };
          int  radius   = std::max(distance(x), distance(y));
          if (d == 3) radius = std::max(radius, distance(z));
          if (radius > 1) {
            for (int k = 0; k < d; ++k)
              p[k] += .07 * (double(gen()) / 4294967296. - .5);
          } else if (!radius && x < w && shape == Shape::thin) {
            p[0] += .98;
            shifted[ids[node]] = 1;
          }
        }
    // Only offsets in {-1,0,1}^d can be incident. Keep one double per
    // possible neighbor, independent of tetrahedron multiplicity.
    std::vector<double> entries(std::size_t(n) * slots);
    for (int z = 0; z < (d == 2 ? 1 : side - 1); ++z)
      for (int y = 0; y < side - 1; ++y)
        for (int x = 0; x < side - 1; ++x) {
          const int          base[] = {x, y, z};
          std::array<int, 3> order{0, 1, 2};
          do {
            int start = x + side * (y + side * z), sign = 1;
            int dir[3] = {1, 1, 1};
            for (int k = 0; k < d; ++k) {
              if (flip[k * side + base[k]]) {
                start += strides[k];
                dir[k] = -1;
                sign   = -sign;
              }
              for (int j = 0; j < k; ++j)
                if (order[j] > order[k]) sign = -sign;
            }
            int vertex[4] = {start}, offset[4] = {0};
            for (int k = 0; k < d; ++k) {
              int axis      = order[k];
              vertex[k + 1] = vertex[k] + dir[axis] * strides[axis];
              offset[k + 1] = offset[k] + dir[axis] * local[axis];
            }
            auto edge = [&](int a, int b) {
              Point v = coords[vertex[a]];
              for (int k = 0; k < 3; ++k) v[k] -= coords[vertex[b]][k];
              return v;
            };
            Point a = edge(1, 0), b = edge(2, 0),
                  c    = d == 3 ? edge(3, 0) : Point{0, 0, 1};
            auto cross = [](Point u, Point v) {
              return Point{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
                           u[0] * v[1] - u[1] * v[0]};
            };
            auto dot = [](Point u, Point v) {
              return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
            };
            Point        g[4] = {{}, cross(b, c), cross(c, a), cross(a, b)};
            const double det  = dot(a, g[1]);
            hif_error_if(!(sign * det > 0), "inverted simplex");
            double diameter2 = 0;
            for (int i = 1; i <= d; ++i) {
              for (int k = 0; k < d; ++k) g[0][k] -= g[i][k];
              for (int j = 0; j < i; ++j) {
                auto v    = edge(i, j);
                diameter2 = std::max(diameter2, dot(v, v));
              }
            }
            const double diameter = std::sqrt(diameter2);
            const bool   thin     = thin_simplex(d, det, diameter);
            min_quality = std::min(min_quality, std::abs(det) / diameter2 /
                                                    (d == 3 ? diameter : 1));
            ++cells;
            thin_cells += thin;
            const double measure = std::abs(det) / (d == 2 ? 2 : 6);
            volume += measure;
            for (int i = 0; i <= d; ++i) {
              const int row = ids[vertex[i]];
              if (row < 0) continue;
              marked[row] |= thin;
              for (int j = 0; j <= d; ++j) {
                if (ids[vertex[j]] < 0) continue;
                const int slot = slots / 2 + offset[j] - offset[i];
                entries[row * slots + slot] +=
                    dot(g[i], g[j]) * measure / (det * det);
              }
            }
          } while (std::next_permutation(order.begin(), order.begin() + d));
        }
    const auto nnz = std::count_if(entries.begin(), entries.end(),
                                   [](double x) { return x != 0; });
    col.reserve(nnz);
    val.reserve(nnz);
    for (int row = 0; row < n; ++row) {
      for (int slot = 0; slot < slots; ++slot) {
        double x = entries[row * slots + slot];
        if (x == 0) continue;
        int j = row;
        for (int k = 0; k < d; ++k) j += (slot / local[k] % 3 - 1) * active[k];
        col.push_back(j);
        val.push_back(x);
      }
      ptr.push_back(col.size());
    }
  }
};
}  // namespace research
}  // namespace hif
#endif
