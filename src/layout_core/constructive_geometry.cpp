/**
 * @file constructive_geometry.cpp
 * @brief Implements `constructive_geometry.hpp`, following
 *        `rna_draw/layout/constructive/geometry_helpers.py` operation for
 *        operation (1e-9 parity).
 */

#include "rna_layout/constructive_geometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "rna_layout/geometry.hpp"

namespace rna_layout::constructive {

namespace {

using geom::kPi;

/// Python's `repr(float)`: the shortest `%g` that round-trips, with `.0`
/// on integral values (packer error messages quote the radius floor).
std::string python_float_repr(double value) {
  std::array<char, 32> buffer{};
  for (int precision = 1; precision <= 17; ++precision) {
    std::snprintf(buffer.data(), buffer.size(), "%.*g", precision, value);
    if (std::strtod(buffer.data(), nullptr) == value) {
      break;
    }
  }
  std::string text = buffer.data();
  if (text.find_first_of(".eni") == std::string::npos) {
    text += ".0";
  }
  return text;
}

std::string no_fit_message(const char* packer, const RadiusSearch& search) {
  return std::string(packer) + ": no fitting radius found within " +
         std::to_string(search.max_steps) + " steps from " + python_float_repr(search.floor) +
         " (step " + python_float_repr(search.step) + ")";
}

void require_positive_step(const char* packer, const RadiusSearch& search) {
  if (search.step <= 0.0) {
    throw std::invalid_argument(std::string(packer) + " requires radius_step > 0, got " +
                                python_float_repr(search.step));
  }
}

/// `_angular_half_width`: `asin(half_width / radius)`, `pi / 2` once the
/// slot no longer fits (the radius search keeps growing), `pi` at `r <= 0`.
double angular_half_width(double half_width, double radius) {
  if (radius <= 0.0) {
    return kPi;
  }
  const double ratio = half_width / radius;
  if (ratio >= 1.0) {
    return kPi / 2.0;
  }
  return std::asin(ratio);
}

/// `_total_required_angle`: every slot's and the reserved sector's full width.
double total_required_angle(const std::vector<double>& half_widths, double reserved_half_width,
                            double radius) {
  double total = 2.0 * angular_half_width(reserved_half_width, radius);
  for (const double half_width : half_widths) {
    total += 2.0 * angular_half_width(half_width, radius);
  }
  return total;
}

/// `_angles_at`: slot centres at a fitting radius, slack split evenly
/// before the first slot and after the last.
std::vector<double> angles_at(const std::vector<double>& half_widths, double reserved_half_width,
                              double radius) {
  const double slack = 2.0 * kPi - total_required_angle(half_widths, reserved_half_width, radius);
  std::vector<double> angles;
  angles.reserve(half_widths.size());
  double cursor = angular_half_width(reserved_half_width, radius) + slack / 2.0;
  for (const double half_width : half_widths) {
    const double half_angle = angular_half_width(half_width, radius);
    cursor += half_angle;
    angles.push_back(cursor);
    cursor += half_angle;
  }
  return angles;
}

/// `_seam_arc_required_angle`: half the reserved sector, the side's slots,
/// half the dominant child.
double seam_arc_required_angle(const std::vector<double>& side_half_widths,
                               const TwoSeamSlots& slots, double radius) {
  double total = angular_half_width(slots.reserved_half_width, radius);
  total += angular_half_width(slots.dom_half_width, radius);
  for (const double half_width : side_half_widths) {
    total += 2.0 * angular_half_width(half_width, radius);
  }
  return total;
}

/// The fixed edges `[start, end]` of one seam-to-seam arc, in radians.
struct ArcSpan {
  double start;
  double end;
};

/// `_seam_arc_angles`: slot centres between two fixed edges, slack split evenly.
std::vector<double> seam_arc_angles(const std::vector<double>& side_half_widths, ArcSpan span,
                                    double radius) {
  const double start_angle = span.start;
  const double end_angle = span.end;
  std::vector<double> half_angles;
  half_angles.reserve(side_half_widths.size());
  for (const double half_width : side_half_widths) {
    half_angles.push_back(angular_half_width(half_width, radius));
  }
  // Python's `sum(...)` starts from integer 0 and adds left to right.
  double occupied = 0.0;
  for (const double half_angle : half_angles) {
    occupied += 2.0 * half_angle;
  }
  const double slack = (end_angle - start_angle) - occupied;
  double cursor = start_angle + slack / 2.0;
  std::vector<double> angles;
  angles.reserve(half_angles.size());
  for (const double half_angle : half_angles) {
    cursor += half_angle;
    angles.push_back(cursor);
    cursor += half_angle;
  }
  return angles;
}

/// `_two_seam_angles`: `before`, then exactly `pi`, then `after`.
std::vector<double> two_seam_angles(const TwoSeamSlots& slots, double radius) {
  const double reserved_half_angle = angular_half_width(slots.reserved_half_width, radius);
  const double dom_half_angle = angular_half_width(slots.dom_half_width, radius);
  std::vector<double> angles =
      seam_arc_angles(slots.before, {reserved_half_angle, kPi - dom_half_angle}, radius);
  angles.push_back(kPi);
  const std::vector<double> after =
      seam_arc_angles(slots.after, {kPi + dom_half_angle, 2.0 * kPi - reserved_half_angle}, radius);
  angles.insert(angles.end(), after.begin(), after.end());
  return angles;
}

}  // namespace

/*===========================================================================
 *  Vector helpers
 *==========================================================================*/

Vec2 rotate90_ccw(Vec2 vec) { return {-vec.y, vec.x}; }

Vec2 rotate(Vec2 vec, double theta) {
  const double c = std::cos(theta);
  const double s = std::sin(theta);
  return {vec.x * c - vec.y * s, vec.x * s + vec.y * c};
}

Vec2 midpoint(Vec2 a, Vec2 b) { return {(a.x + b.x) / 2.0, (a.y + b.y) / 2.0}; }

Vec2 translate(Vec2 point, Vec2 direction, double distance) {
  return {point.x + distance * direction.x, point.y + distance * direction.y};
}

Vec2 stem_base_for_attachment(Vec2 attachment, Vec2 axis_dir, double pair_space) {
  return translate(attachment, rotate90_ccw(axis_dir), pair_space / 2.0);
}

/*===========================================================================
 *  Stems
 *==========================================================================*/

StemLadder place_stem(int depth, Vec2 base_point, Vec2 axis_dir, const DrawSpacing& spacing) {
  if (depth < 1) {
    throw std::invalid_argument("place_stem requires depth >= 1, got " + std::to_string(depth));
  }
  const Vec2 perp = rotate90_ccw(axis_dir);
  const double half_pair = spacing.pair_space / 2.0;
  StemLadder ladder{{}, {}, axis_dir};
  ladder.strand_a.reserve(depth);
  ladder.strand_b.reserve(depth);
  for (int k = 0; k < depth; ++k) {
    const Vec2 rung_center =
        translate(base_point, axis_dir, static_cast<double>(k) * spacing.primary_space);
    ladder.strand_a.push_back(translate(rung_center, perp, -half_pair));
    ladder.strand_b.push_back(translate(rung_center, perp, half_pair));
  }
  return ladder;
}

/*===========================================================================
 *  Loop packers
 *==========================================================================*/

LoopPacking pack_loop_angles(const std::vector<double>& half_widths, double reserved_half_width,
                             const RadiusSearch& search) {
  require_positive_step("pack_loop_angles", search);
  for (int step = 0; step < search.max_steps; ++step) {
    const double radius = search.floor + static_cast<double>(step) * search.step;
    if (total_required_angle(half_widths, reserved_half_width, radius) <= 2.0 * kPi) {
      return {radius, angles_at(half_widths, reserved_half_width, radius)};
    }
  }
  throw PackerNoFit(no_fit_message("pack_loop_angles", search));
}

bool two_seam_fits(const TwoSeamSlots& slots, double radius) {
  const double arc_a = seam_arc_required_angle(slots.before, slots, radius);
  const double arc_b = seam_arc_required_angle(slots.after, slots, radius);
  return arc_a <= kPi && arc_b <= kPi;
}

LoopPacking pack_two_seam_angles(const TwoSeamSlots& slots, const RadiusSearch& search) {
  require_positive_step("pack_two_seam_angles", search);
  for (int step = 0; step < search.max_steps; ++step) {
    const double radius = search.floor + static_cast<double>(step) * search.step;
    if (two_seam_fits(slots, radius)) {
      return {radius, two_seam_angles(slots, radius)};
    }
  }
  throw PackerNoFit(no_fit_message("pack_two_seam_angles", search));
}

Vec2 loop_member_point(Vec2 center, Vec2 zero_dir, double radius, double angle) {
  return translate(center, rotate(zero_dir, angle), radius);
}

/*===========================================================================
 *  Bulges and the exterior line
 *==========================================================================*/

BulgePacking pack_bulge_linear(int n_before, int n_after) {
  BulgePacking packing;
  packing.steps = std::max(n_before, n_after) + 1;
  for (int axial = 1; axial <= n_before; ++axial) {
    packing.near_axials.push_back(axial);
  }
  for (int k = 0; k < n_after; ++k) {
    packing.far_axials.push_back(n_after - k);
  }
  return packing;
}

BulgePlacement place_bulge_geometry(const Rung& closing, Vec2 axis_dir, const BulgePacking& packing,
                                    const DrawSpacing& spacing) {
  const Vec2 perp = rotate90_ccw(axis_dir);
  const double half_pair = spacing.pair_space / 2.0;
  const Vec2 center0 = midpoint(closing.tip_a, closing.tip_b);
  const auto axial_point = [&](int step, double side) {
    const Vec2 rung_center =
        translate(center0, axis_dir, static_cast<double>(step) * spacing.primary_space);
    return translate(rung_center, perp, side * half_pair);
  };
  BulgePlacement placement;
  for (const int step : packing.near_axials) {
    placement.near_points.push_back(axial_point(step, -1.0));
  }
  for (const int step : packing.far_axials) {
    placement.far_points.push_back(axial_point(step, 1.0));
  }
  placement.attachment = axial_point(packing.steps, -1.0);
  return placement;
}

std::vector<double> pack_line_positions(const std::vector<double>& extents, double primary_space) {
  std::vector<double> positions;
  positions.reserve(extents.size());
  double x = 0.0;
  double prev_extent = 0.0;
  for (std::size_t index = 0; index < extents.size(); ++index) {
    if (index > 0) {
      x += std::max(primary_space, prev_extent + extents[index]);
    }
    positions.push_back(x);
    prev_extent = extents[index];
  }
  return positions;
}

}  // namespace rna_layout::constructive
