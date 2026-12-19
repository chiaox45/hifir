///////////////////////////////////////////////////////////////////////////////
//                  This file is part of the HIFIR library                   //
///////////////////////////////////////////////////////////////////////////////

/*!
 * \file research/elimination/Action.inc
 * \brief Fixed dense correction on selected input coordinates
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

/// \brief Read distinct active IDs from an optional binary file.
/// \param[in] path input filename
/// \param[in] n active dimension
/// \return requested coordinates
std::vector<int> coordinates(Path path, size_t n) {
  if (!std::filesystem::exists(path)) return {};
  auto k = std::filesystem::file_size(path) / sizeof(int);
  require(k > 0 && k <= 1024, "invalid sample size");
  auto              ids = read_array<int>(path, k);
  std::vector<bool> seen(n);
  for (auto i : ids) {
    require(size_t(i) < n && !seen[i], "invalid original ID");
    seen[i] = true;
  }
  return ids;
}

/// \brief Apply the stored inverse and optionally subtract Z times its
/// restriction.
struct Action {
  const hif::DefaultHIF& factor;
  std::vector<int>       ids;
  std::vector<double>    z;

  /// \brief Load the column-major correction once.
  /// \param[in] g factored hierarchy
  /// \param[in] n active dimension
  Action(const hif::DefaultHIF& g, size_t n)
      : factor(g), ids(coordinates("patch.i32", n)) {
    if (!ids.empty()) {
      z = read_array<double>("Z.f64", n * ids.size());
      for (double x : z) require(std::isfinite(x), "nonfinite patch");
    }
  }

  /// \brief Apply the same fixed linear map to every vector.
  /// \param[in] b right hand side
  /// \param[out] x correction
  void solve(const Vec& b, Vec& x) const {
    factor.solve(b, x);
    std::vector<double> small;
    for (auto i : ids) small.push_back(x[i]);
    for (size_t j = 0; j < ids.size(); ++j)
      for (size_t i = 0; i < x.size(); ++i)
        x[i] -= z[j * x.size() + i] * small[j];
  }

  /// \brief Save selected columns for an independent action check.
  /// \param[in] n active dimension
  void probe(size_t n) const {
    auto points = coordinates("sample.i32", n);
    if (points.empty()) return;
    Vec b(n), x(n);
    std::fill_n(b.begin(), n, 0.);
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open("action.f64", std::ios::binary);
    for (auto i : points) {
      b[i] = 1.;
      solve(b, x);
      out.write(reinterpret_cast<const char*>(x.cbegin()), n * sizeof(double));
      b[i] = 0.;
    }
    out.close();
  }
};
