/**
 * @file orient.cpp
 * @brief Principal-axis orientation: ports of `gui/model/geometry.py::
 *        principal_angle` and `gui/model/arrange.py::orient_layout`,
 *        operation for operation (sequential sums, `pow`, Python's float `%`).
 */

#include <cmath>

#include "rna_layout/layout_options.hpp"
#include "rna_layout/postpass.hpp"

namespace rna_layout {

namespace {

/// `_ISOTROPY_TOLERANCE`: eigenvalues this close (relative) have no axis.
constexpr double isotropy_tolerance = 1e-9;

/// Python's float `%`: the result takes the divisor's sign.
double python_mod(double value, double divisor) {
  double mod = std::fmod(value, divisor);
  if (mod != 0.0) {
    if ((divisor < 0.0) != (mod < 0.0)) {
      mod += divisor;
    }
  } else {
    mod = std::copysign(0.0, divisor);
  }
  return mod;
}

double mean(const std::vector<double>& values) {
  double total = 0.0;
  for (const double value : values) {
    total += value;
  }
  return total / static_cast<double>(values.size());
}

}  // namespace

std::optional<double> principal_angle(const Coords& coords) {
  const std::size_t n = coords.x.size();
  if (n == 0) {
    return std::nullopt;
  }
  const double mx = mean(coords.x);
  const double my = mean(coords.y);
  double sxx = 0.0;
  double syy = 0.0;
  double sxy = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    sxx += std::pow(coords.x[i] - mx, 2.0);
  }
  for (std::size_t i = 0; i < n; ++i) {
    syy += std::pow(coords.y[i] - my, 2.0);
  }
  for (std::size_t i = 0; i < n; ++i) {
    sxy += (coords.x[i] - mx) * (coords.y[i] - my);
  }
  const double scale = sxx + syy;
  if (scale <= 0.0) {
    return std::nullopt;
  }
  const double eigen_gap = std::hypot(sxx - syy, 2.0 * sxy);
  if (eigen_gap < isotropy_tolerance * scale) {
    return std::nullopt;
  }
  return python_mod(0.5 * std::atan2(2.0 * sxy, sxx - syy), geom::kPi);
}

Coords orient_coords(Coords coords, Orientation orientation) {
  if (orientation == Orientation::Auto) {
    return coords;
  }
  const std::optional<double> current = principal_angle(coords);
  if (!current) {
    return coords;
  }
  // `_TEMPLATE_TARGET`: "horizontal" -> 0, "vertical" -> pi / 2.
  const double target = orientation == Orientation::Wide ? 0.0 : geom::kPi / 2.0;
  const std::pair<double, double> centroid{mean(coords.x), mean(coords.y)};
  const int last = static_cast<int>(coords.x.size()) - 1;
  postpass::rotate_range(coords, {0, last}, centroid, target - *current);
  return coords;
}

}  // namespace rna_layout
