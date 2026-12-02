/**
 * @file tighten_loops.cpp
 * @brief Implements `tighten_loops` (`postpass.hpp`): pulls loops the first
 *        layout stretched back toward even spacing.
 *
 * The puzzler resolves a collision between two branches of a loop by
 * widening the loop, which leaves one or more backbone steps many times the
 * normal length (a long straight jump between two stems, and a loop far
 * larger than its nucleotides need). Its test is conservative (bounding
 * boxes with clearance), so much of that widening is not needed: each
 * stretched loop is re-drawn on a circle with its long steps shortened as
 * far as the exact overlap checker still passes.
 */

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>

#include "rna_layout/edit.hpp"
#include "rna_layout/postpass.hpp"

namespace rna_layout::postpass {

namespace st = structure_tree;

namespace {

using Clock = std::chrono::steady_clock;

constexpr double two_pi = 6.283185307179586476925286766559;
/// Loops with less stretch than this many backbone steps are left alone.
constexpr double min_excess_steps = 0.5;
/// Halvings of the shortening when the full one collides.
constexpr int bisection_rounds = 4;
constexpr int radius_solver_rounds = 60;

/// A loop as a closed polygon: the closing pair first and last, each child
/// stem as its two ends. Edge `k` joins `nodes[k]` and `nodes[k + 1]`; the
/// closing pair's own edge closes the ring and is not listed.
struct Ring {
  std::vector<int> nodes;
  /// Current length of each edge.
  std::vector<double> lengths;
  /// Length each edge is drawn to when fully tightened (pairs keep theirs).
  std::vector<double> targets;
  double closing_length = 0.0;
  /// Total length the backbone edges are over their targets.
  double excess = 0.0;
};

double distance(const Coords& coords, int a, int b) {
  return std::hypot(coords.x[b] - coords.x[a], coords.y[b] - coords.y[a]);
}

Ring ring_of(const st::Loop& loop, const Coords& coords, const std::vector<int>& pair_map,
             double step) {
  Ring ring;
  const auto [open, close] = *loop.closing_pair;
  ring.nodes = edit::loop_ring(pair_map, open);
  for (std::size_t k = 0; k + 1 < ring.nodes.size(); ++k) {
    const int a = ring.nodes[k];
    const double length = distance(coords, a, ring.nodes[k + 1]);
    const bool is_pair = pair_map[a] == ring.nodes[k + 1];
    ring.lengths.push_back(length);
    ring.targets.push_back(is_pair ? length : std::min(length, step));
    ring.excess += length - ring.targets.back();
  }
  ring.closing_length = distance(coords, open, close);
  return ring;
}

/// Sum of the angles @p chords subtend on a circle of @p radius.
double subtended(const std::vector<double>& chords, double radius) {
  double total = 0.0;
  for (const double chord : chords) {
    total += 2.0 * std::asin(std::min(1.0, chord / (2.0 * radius)));
  }
  return total;
}

/// Radius of the circle a closed polygon with these edge lengths lies on.
/// When one edge is so long that the centre falls outside the polygon, that
/// edge's arc is the sum of the others (`longest_spans_the_rest`).
struct Circle {
  double radius = 0.0;
  bool longest_spans_the_rest = false;
};

Circle circle_through(const std::vector<double>& chords) {
  const double longest = *std::max_element(chords.begin(), chords.end());
  double low = longest / 2.0;
  const bool outside = subtended(chords, low) < two_pi;
  // Inside: the angles sum to a full turn. Outside: the longest edge's angle
  // equals the sum of the others, i.e. the total is twice the longest's.
  const auto is_too_small = [&](double radius) {
    const double total = subtended(chords, radius);
    return outside ? total < 4.0 * std::asin(std::min(1.0, longest / (2.0 * radius)))
                   : total > two_pi;
  };
  double high = low * 2.0;
  while (is_too_small(high)) {
    high *= 2.0;
  }
  for (int round = 0; round < radius_solver_rounds; ++round) {
    const double middle = 0.5 * (low + high);
    (is_too_small(middle) ? low : high) = middle;
  }
  return {high, outside};
}

/// Angle each ring edge advances around the circle, closing edge last.
std::vector<double> advances(std::vector<double> chords, const Circle& circle) {
  const auto longest = std::max_element(chords.begin(), chords.end()) - chords.begin();
  std::vector<double> angles(chords.size());
  for (std::size_t k = 0; k < chords.size(); ++k) {
    angles[k] = 2.0 * std::asin(std::min(1.0, chords[k] / (2.0 * circle.radius)));
  }
  if (circle.longest_spans_the_rest) {
    angles[longest] = two_pi - angles[longest];
  }
  return angles;
}

/// Where each ring node goes: on the circle through the closing pair (which
/// stays put), on the side the loop is on now, in the direction it runs now.
std::vector<std::pair<double, double>> ring_positions(const Ring& ring, const Coords& coords,
                                                      const std::vector<double>& chords) {
  std::vector<double> all = chords;
  all.push_back(ring.closing_length);
  const Circle circle = circle_through(all);
  const std::vector<double> angles = advances(all, circle);
  const int open = ring.nodes.front();
  const int close = ring.nodes.back();
  const double mid_x = 0.5 * (coords.x[open] + coords.x[close]);
  const double mid_y = 0.5 * (coords.y[open] + coords.y[close]);
  const double normal_x = -(coords.y[close] - coords.y[open]) / ring.closing_length;
  const double normal_y = (coords.x[close] - coords.x[open]) / ring.closing_length;
  const auto [body_x, body_y] = st::loop_center(ring.nodes, coords.x, coords.y);
  const double body_side =
      (body_x - mid_x) * normal_x + (body_y - mid_y) * normal_y < 0 ? -1.0 : 1.0;
  // The centre is on the loop's side unless the closing pair spans more than half the circle.
  const double centre_side = angles.back() > two_pi / 2.0 ? -body_side : body_side;
  const double height = std::sqrt(std::max(
      0.0, circle.radius * circle.radius - 0.25 * ring.closing_length * ring.closing_length));
  const double centre_x = mid_x + centre_side * height * normal_x;
  const double centre_y = mid_y + centre_side * height * normal_y;
  const double start = std::atan2(coords.y[open] - centre_y, coords.x[open] - centre_x);
  // With `normal` the chord turned a quarter turn left, a body on the left runs clockwise.
  const double turn = -body_side;
  std::vector<std::pair<double, double>> positions;
  double angle = start;
  for (std::size_t k = 0; k < ring.nodes.size(); ++k) {
    positions.emplace_back(centre_x + circle.radius * std::cos(angle),
                           centre_y + circle.radius * std::sin(angle));
    angle += turn * angles[std::min(k, angles.size() - 1)];
  }
  return positions;
}

/// Move the ring's unpaired nodes to @p positions and each child branch
/// rigidly with its two ends.
void place_ring(Coords& coords, const Ring& ring, const std::vector<int>& pair_map,
                const std::vector<std::pair<double, double>>& positions) {
  for (std::size_t k = 1; k + 1 < ring.nodes.size(); ++k) {
    const int node = ring.nodes[k];
    if (pair_map[node] == -1) {
      coords.x[node] = positions[k].first;
      coords.y[node] = positions[k].second;
      continue;
    }
    const int partner = ring.nodes[k + 1];
    const double now =
        std::atan2(coords.y[partner] - coords.y[node], coords.x[partner] - coords.x[node]);
    const double then = std::atan2(positions[k + 1].second - positions[k].second,
                                   positions[k + 1].first - positions[k].first);
    const IndexRange branch{node, partner};
    const std::pair<double, double> pivot{coords.x[node], coords.y[node]};
    rotate_range(coords, branch, pivot, then - now);
    translate_range(coords, branch,
                    {positions[k].first - pivot.first, positions[k].second - pivot.second});
    ++k;
  }
}

/// @p coords with @p ring shortened by @p fraction of its excess (1 = even spacing).
Coords tightened(const Coords& coords, const Ring& ring, const std::vector<int>& pair_map,
                 double fraction) {
  std::vector<double> chords(ring.lengths.size());
  for (std::size_t k = 0; k < chords.size(); ++k) {
    chords[k] = ring.lengths[k] + fraction * (ring.targets[k] - ring.lengths[k]);
  }
  Coords result = coords;
  place_ring(result, ring, pair_map, ring_positions(ring, coords, chords));
  return result;
}

/// The most-tightened version of @p ring that @p base (the checked layout
/// @p coords) still finds clean, or nothing.
std::optional<Coords> tightest_clean(const Coords& coords, const Ring& ring,
                                     const std::vector<int>& pair_map,
                                     const overlap::OverlapTracker& base) {
  const auto is_clean = [&](const Coords& candidate) {
    return base.check_moved(candidate.x, candidate.y).passed();
  };
  Coords full = tightened(coords, ring, pair_map, 1.0);
  if (is_clean(full)) {
    return full;
  }
  std::optional<Coords> best;
  double low = 0.0;
  double high = 1.0;
  for (int round = 0; round < bisection_rounds; ++round) {
    const double middle = 0.5 * (low + high);
    Coords candidate = tightened(coords, ring, pair_map, middle);
    if (is_clean(candidate)) {
      low = middle;
      best = std::move(candidate);
    } else {
      high = middle;
    }
  }
  return best;
}

/// The closed loops of @p tree stretched by more than `min_excess_steps`,
/// most stretched first, so a time budget spends itself on the biggest gains.
std::vector<const st::Loop*> stretched_loops(const st::StructureTree& tree, const Coords& coords,
                                             const std::vector<int>& pair_map, double step) {
  std::vector<std::pair<double, const st::Loop*>> found;
  for (const st::Loop& loop : tree.loops) {
    if (!loop.closing_pair) {
      continue;
    }
    const double excess = ring_of(loop, coords, pair_map, step).excess;
    if (excess > min_excess_steps * step) {
      found.emplace_back(excess, &loop);
    }
  }
  std::stable_sort(found.begin(), found.end(),
                   [](const auto& a, const auto& b) { return a.first > b.first; });
  std::vector<const st::Loop*> loops;
  for (const auto& entry : found) {
    loops.push_back(entry.second);
  }
  return loops;
}

}  // namespace

Coords tighten_loops(Coords coords, const std::vector<int>& pair_map,
                     const overlap::OverlapParams& params, std::optional<double> time_budget_s) {
  if (coords.x.size() < 2) {
    return coords;
  }
  // Trial layouts differ from the accepted one in one loop's branches, so
  // only those are re-checked; the tracker is rebuilt when a trial is kept.
  overlap::OverlapTracker base(coords.x, coords.y, pair_map, params);
  if (!base.report().passed()) {
    return coords;
  }
  const double step = median_backbone_step(coords);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const auto start = Clock::now();
  const auto is_out_of_time = [&] {
    return time_budget_s &&
           std::chrono::duration<double>(Clock::now() - start).count() >= *time_budget_s;
  };
  // One pass: a second one (loops unblocked by the first) gained 2% on the hard set.
  for (const st::Loop* loop : stretched_loops(tree, coords, pair_map, step)) {
    if (is_out_of_time()) {
      break;
    }
    // Measured now: tightening an outer loop moved (rigidly) the loops inside it.
    const Ring ring = ring_of(*loop, coords, pair_map, step);
    if (std::optional<Coords> better = tightest_clean(coords, ring, pair_map, base)) {
      coords = std::move(*better);
      base = overlap::OverlapTracker(coords.x, coords.y, pair_map, params);
    }
  }
  return coords;
}

}  // namespace rna_layout::postpass
