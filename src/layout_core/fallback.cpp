/**
 * @file fallback.cpp
 * @brief Implements `fallback.hpp`, following `rna_draw/layout/fallback.py`.
 *        Expressions keep Python's operation order for 1e-9 parity.
 */

#include "rna_layout/fallback.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace rna_layout::fallback {

namespace {

/// `_MAX_SEGMENT_PIECES`: spatial-hash pieces the pair chords may tile into,
/// so every checker pass on a several-thousand-nt circle stays ~seconds.
constexpr double max_segment_pieces = 450'000.0;

/// `_SCALE_MARGIN`: grow strictly past the checker's `tol`, not onto it.
constexpr double scale_margin = 1.0 + 1e-6;

/// `max_passes` default: one pass sizes the radius, the rest absorb FP residue.
constexpr int max_passes = 3;

constexpr double pi = 3.14159265358979323846;

/// `_unit_circle_positions`: `(cos(2*pi*k/n), sin(2*pi*k/n))` per nucleotide.
Coords unit_circle_positions(int n) {
  Coords unit;
  unit.x.reserve(n);
  unit.y.reserve(n);
  for (int k = 0; k < n; ++k) {
    const double angle = 2 * pi * k / n;
    unit.x.push_back(std::cos(angle));
    unit.y.push_back(std::sin(angle));
  }
  return unit;
}

/// `_scaled_positions`.
Coords scaled_positions(const Coords& unit, double radius) {
  Coords scaled = unit;
  for (double& value : scaled.x) {
    value = radius * value;
  }
  for (double& value : scaled.y) {
    value = radius * value;
  }
  return scaled;
}

/// `_initial_radius`: a seed scaled with `n` and the largest clearance.
double initial_radius(int n, const overlap::OverlapParams& params) {
  const double clearance =
      params.node_r + std::max(params.backbone_half_width, params.pair_half_width);
  return std::max(2.0, 2 * clearance) * n;
}

/// `_radius_cap`: the radius at which pair chords reach `max_segment_pieces`
/// pieces (infinite when there are no pairs: the cost then does not grow).
double radius_cap(const Coords& unit, const std::vector<int>& pair_map,
                  const overlap::OverlapParams& params) {
  double total_unit_chord = 0.0;
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    const int j = pair_map[i];
    if (j != -1 && i < j) {
      total_unit_chord += std::hypot(unit.x[i] - unit.x[j], unit.y[i] - unit.y[j]);
    }
  }
  if (total_unit_chord <= 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  double cell_size =
      2 * (params.node_r + std::max(params.backbone_half_width, params.pair_half_width));
  cell_size = cell_size > 0 ? cell_size : 1.0;
  return max_segment_pieces * cell_size / total_unit_chord;
}

}  // namespace

double analytic_scale(const std::vector<overlap::Witness>& witnesses) {
  bool has_factor = false;
  double largest = 0.0;
  for (const overlap::Witness& witness : witnesses) {
    if (witness.separation <= 0.0) {
      continue;
    }
    const double factor = (witness.separation + witness.overlap_depth) / witness.separation;
    largest = has_factor ? std::max(largest, factor) : factor;
    has_factor = true;
  }
  if (!has_factor) {
    return 2.0;
  }
  return largest * scale_margin;
}

Coords safe_fallback_layout(const std::vector<int>& pair_map,
                            const overlap::OverlapParams& params) {
  const int n = static_cast<int>(pair_map.size());
  if (n == 0) {
    return {};
  }
  const Coords unit = unit_circle_positions(n);
  const double cap = radius_cap(unit, pair_map, params);
  double radius = std::min(initial_radius(n, params), cap);
  Coords coords = scaled_positions(unit, radius);
  for (int pass = 0; pass < max_passes; ++pass) {
    const overlap::OverlapResult report =
        overlap::check_overlaps(coords.x, coords.y, pair_map, params);
    if (report.passed()) {
      return coords;
    }
    const double next_radius = std::min(radius * analytic_scale(report.witnesses), cap);
    if (next_radius <= radius) {
      break;  // the cost cap (or a degenerate scale) blocks further growth
    }
    radius = next_radius;
    coords = scaled_positions(unit, radius);
  }
  return coords;
}

}  // namespace rna_layout::fallback
