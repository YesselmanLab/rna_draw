/**
 * @file exterior_shape.cpp
 * @brief The exterior curl (port of `rna_draw/layout/arc_compact.py`,
 *        operation for operation for 1e-9 parity) and the WP1 Auto rule.
 */

#include <algorithm>
#include <cmath>
#include <unordered_map>

#include "rna_layout/layout_options.hpp"

namespace rna_layout {

std::vector<std::pair<int, int>> top_level_domains(const std::vector<int>& pair_map) {
  std::vector<std::pair<int, int>> domains;
  const int n = static_cast<int>(pair_map.size());
  int i = 0;
  while (i < n) {
    const int j = pair_map[i];
    if (j > i) {
      domains.emplace_back(i, j);
      i = j + 1;
    } else {
      ++i;
    }
  }
  return domains;
}

namespace {

/// `_Segment`: nucleotides `[first, last]` moved rigidly together.
struct Segment {
  int first = 0;
  int last = 0;
  /// Original x the rigid rotation pivots about.
  double anchor_x = 0.0;
  /// Arc length allocated to the segment before and after its anchor.
  double before = 0.0;
  double after = 0.0;
};

/// `_ArcFrame`: arc geometry shared by every segment.
struct ArcFrame {
  double y_base = 0.0;
  double radius = 0.0;
  double center_angle_offset = 0.0;
};

/// The y of the exterior loop: the median over its own nucleotides (the
/// lone exterior bases and each domain's closing pair). arc_compact took the
/// median over every unpaired base, which hairpin and interior loops pull off
/// the exterior, so lone bases landed inside the arc, bunched together.
double exterior_baseline_y(const std::vector<double>& y, const std::vector<int>& pair_map) {
  std::vector<double> exterior_y;
  const int n = static_cast<int>(y.size());
  int k = 0;
  while (k < n) {
    exterior_y.push_back(y[k]);
    const int partner = pair_map[k];
    if (partner > k) {
      exterior_y.push_back(y[partner]);
      k = partner;
    }
    ++k;
  }
  std::sort(exterior_y.begin(), exterior_y.end());
  return exterior_y[exterior_y.size() / 2];
}

/// `_build_segments`: each domain (alloc = x-width, floored at 1, times the
/// spread, and never less than its own stem plus half a base step each side,
/// which is what an evenly spaced backbone needs), and each exterior base
/// outside a domain (alloc = base step).
std::vector<Segment> build_segments(const std::vector<double>& x, const std::vector<int>& pair_map,
                                    const CurlParams& params) {
  std::unordered_map<int, int> close_by_open;
  for (const auto& [open, close] : top_level_domains(pair_map)) {
    close_by_open[open] = close;
  }
  std::vector<Segment> segments;
  const int n = static_cast<int>(x.size());
  std::size_t domain_index = 0;
  int k = 0;
  while (k < n) {
    const auto domain = close_by_open.find(k);
    if (domain == close_by_open.end()) {
      segments.push_back({k, k, x[k], params.base_step / 2.0, params.base_step / 2.0});
      ++k;
      continue;
    }
    const int i = domain->first;
    const int j = domain->second;
    const auto [low, high] = std::minmax_element(x.begin() + i, x.begin() + j + 1);
    const double width = *high - *low;
    const double stem_room = std::abs(x[j] - x[i]) + params.base_step;
    const auto half_room = [&](std::size_t side) {
      const double spread = params.domain_spreads.empty()
                                ? params.domain_spread
                                : params.domain_spreads[2 * domain_index + side];
      return std::max(std::max(width, 1.0) * spread, stem_room) / 2.0;
    };
    segments.push_back({i, j, 0.5 * (x[i] + x[j]), half_room(0), half_room(1)});
    ++domain_index;
    k = j + 1;
  }
  return segments;
}

/// `_place_segment`: rotate by `-phi` about `(anchor_x, y_base)`, then move
/// the anchor onto the arc at angle `phi` (the outward-fanning sign).
void place_segment(const Segment& segment, const ArcFrame& frame, double cumulative_alloc,
                   const Coords& original, Coords& curled) {
  const double segment_mid = cumulative_alloc + segment.before;
  const double phi = segment_mid / frame.radius - frame.center_angle_offset;
  const double anchor_x_new = frame.radius * std::sin(phi);
  const double anchor_y_new = (frame.y_base - frame.radius) + frame.radius * std::cos(phi);
  const double angle = -phi;
  const double sin_a = std::sin(angle);
  const double cos_a = std::cos(angle);
  for (int t = segment.first; t <= segment.last; ++t) {
    const double dx = original.x[t] - segment.anchor_x;
    const double dy = original.y[t] - frame.y_base;
    const double rx = segment.anchor_x + dx * cos_a - dy * sin_a;
    const double ry = frame.y_base + dx * sin_a + dy * cos_a;
    curled.x[t] = rx + (anchor_x_new - segment.anchor_x);
    curled.y[t] = ry + (anchor_y_new - frame.y_base);
  }
}

}  // namespace

Coords curl_exterior_onto_arc(const Coords& coords, const std::vector<int>& pair_map,
                              const CurlParams& params) {
  if (coords.x.size() < 2) {
    return coords;  // nothing to curl, and one nucleotide has no backbone step to scale by
  }
  const std::vector<Segment> segments = build_segments(coords.x, pair_map, params);
  double total_alloc = 0.0;
  for (const Segment& segment : segments) {
    total_alloc += segment.before + segment.after;
  }
  const ArcFrame frame{exterior_baseline_y(coords.y, pair_map), total_alloc / params.psi_total,
                       params.psi_total / 2.0};
  Coords curled = coords;
  double cumulative = 0.0;
  for (const Segment& segment : segments) {
    place_segment(segment, frame, cumulative, coords, curled);
    cumulative += segment.before + segment.after;
  }
  return curled;
}

/*===========================================================================
 *  Auto rule
 *==========================================================================*/

double bbox_aspect(const Coords& coords, double node_r) {
  if (coords.x.empty()) {
    return 1.0;
  }
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  const double width = *max_x - *min_x + 2 * node_r;
  const double height = *max_y - *min_y + 2 * node_r;
  return std::max(width, height) / std::min(width, height);
}

std::vector<Exterior> auto_curl_order(int n_domains, double line_aspect) {
  if (n_domains <= auto_d_min || line_aspect <= auto_a_line) {
    return {};
  }
  if (line_aspect >= auto_a_circle) {
    return {Exterior::Circle, Exterior::Arc};
  }
  return {Exterior::Arc};
}

Exterior choose_exterior(int n_domains, double line_aspect, bool arc_clean, bool circle_clean) {
  for (const Exterior shape : auto_curl_order(n_domains, line_aspect)) {
    if ((shape == Exterior::Circle && circle_clean) || (shape == Exterior::Arc && arc_clean)) {
      return shape;
    }
  }
  return Exterior::Line;
}

}  // namespace rna_layout
