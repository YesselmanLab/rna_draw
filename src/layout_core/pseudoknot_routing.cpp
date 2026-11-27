/**
 * @file pseudoknot_routing.cpp
 * @brief Implements `pseudoknot_routing.hpp`, following
 *        `rna_draw/layout/pseudoknot/routing.py` operation for operation.
 */

#include "rna_layout/pseudoknot_routing.hpp"

#include <algorithm>
#include <cmath>

#include "rna_layout/geometry.hpp"
#include "rna_layout/pseudoknot_validate.hpp"

namespace rna_layout::pseudoknot {

namespace {

/// `_nearest_cardinal`.
Direction nearest_cardinal(double dx, double dy) {
  if (dx == 0.0 && dy == 0.0) {
    return Direction::up;
  }
  if (std::abs(dx) >= std::abs(dy)) {
    return dx >= 0 ? Direction::right : Direction::left;
  }
  return dy >= 0 ? Direction::up : Direction::down;
}

/// `_direction_order`: the nearest cardinal to "away from the centre" first.
std::vector<Direction> direction_order(Vec2 center, Vec2 p_i, Vec2 p_j) {
  const Vec2 mid{(p_i.x + p_j.x) / 2, (p_i.y + p_j.y) / 2};
  const Direction primary = nearest_cardinal(mid.x - center.x, mid.y - center.y);
  std::vector<Direction> order{primary};
  for (const Direction direction : directions) {
    if (direction != primary) {
      order.push_back(direction);
    }
  }
  return order;
}

/// `_rail`: @p offset past the far side of the two coordinates.
double rail(double coord_i, double coord_j, bool positive_side, double offset) {
  if (positive_side) {
    return std::max(coord_i, coord_j) + offset;
  }
  return std::min(coord_i, coord_j) - offset;
}

bool is_vertical_leg(Direction direction) {
  return direction == Direction::up || direction == Direction::down;
}

/// `_staple_points`: the 4 vertices of an orthogonal staple.
std::vector<Vec2> staple_points(Vec2 p_i, Vec2 p_j, Direction direction, double offset) {
  if (is_vertical_leg(direction)) {
    const double rail_y = rail(p_i.y, p_j.y, direction == Direction::up, offset);
    return {p_i, {p_i.x, rail_y}, {p_j.x, rail_y}, p_j};
  }
  const double rail_x = rail(p_i.x, p_j.x, direction == Direction::right, offset);
  return {p_i, {rail_x, p_i.y}, {rail_x, p_j.y}, p_j};
}

/// The two sideways jogs of an offset staple.
struct Jogs {
  double at_i = 0.0;
  double at_j = 0.0;
};

/// `_offset_staple_points`: the 6 vertices of a staggered staple.
std::vector<Vec2> offset_staple_points(const RouteRequest& request, Direction direction,
                                       double offset, Jogs jogs) {
  const Vec2 p_i = request.p_i;
  const Vec2 p_j = request.p_j;
  if (is_vertical_leg(direction)) {
    const double rail_y = rail(p_i.y, p_j.y, direction == Direction::up, offset);
    const Vec2 start_i{p_i.x + jogs.at_i, p_i.y};
    const Vec2 start_j{p_j.x + jogs.at_j, p_j.y};
    return {p_i, start_i, {start_i.x, rail_y}, {start_j.x, rail_y}, start_j, p_j};
  }
  const double rail_x = rail(p_i.x, p_j.x, direction == Direction::right, offset);
  const Vec2 start_i{p_i.x, p_i.y + jogs.at_i};
  const Vec2 start_j{p_j.x, p_j.y + jogs.at_j};
  return {p_i, start_i, {rail_x, start_i.y}, {rail_x, start_j.y}, start_j, p_j};
}

/// `_accept_if_clean`: @p points as a line if its capsules clear everything.
std::optional<RoutedLine> accept_if_clean(const RouteRequest& request, std::vector<Vec2> points,
                                          const RouteContext& context) {
  RoutedLine line{request.i, request.j, std::move(points)};
  const std::vector<overlap::Capsule> segments =
      polyline_capsules(line, context.params.pair_half_width, 0);
  const Obstacles obstacles{context.base_primitives, context.committed_lines, context.pair_map,
                            context.params.tol};
  if (polyline_is_clean(segments, obstacles)) {
    return line;
  }
  return std::nullopt;
}

}  // namespace

const std::vector<double>& offset_factors() {
  // `_geometric_ladder(0.05, 1.2, 12.8)`: up to and including the stop.
  static const std::vector<double> factors = [] {
    constexpr double ratio = 1.2;
    constexpr double stop = 12.8;
    std::vector<double> ladder{0.05};
    while (ladder.back() < stop) {
      ladder.push_back(std::min(ladder.back() * ratio, stop));
    }
    return ladder;
  }();
  return factors;
}

void check_deadline(const constructive::Deadline* deadline) {
  if (deadline != nullptr && deadline->hit()) {
    throw EngineError("pseudoknot layout exceeded its time budget");
  }
}

EnclosingCircle enclosing_circle(const Coords& coords, const overlap::OverlapParams& params) {
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  const Vec2 center{(*max_x + *min_x) / 2, (*max_y + *min_y) / 2};
  const double half_diag = geom::python_hypot(*max_x - center.x, *max_y - center.y);
  const double margin = outer_margin_factor * (params.node_r + std::max(params.backbone_half_width,
                                                                        params.pair_half_width));
  return {center, std::max(half_diag + margin, params.node_r)};
}

std::optional<RoutedLine> find_direct_route(const RouteRequest& request,
                                            const RouteContext& context) {
  if (std::abs(request.p_i.x - request.p_j.x) > axis_align_tol &&
      std::abs(request.p_i.y - request.p_j.y) > axis_align_tol) {
    return std::nullopt;
  }
  return accept_if_clean(request, {request.p_i, request.p_j}, context);
}

std::optional<RoutedLine> find_staple_route(const RouteRequest& request,
                                            const RouteContext& context) {
  for (const Direction direction : direction_order(context.center, request.p_i, request.p_j)) {
    for (const double factor : offset_factors()) {
      check_deadline(context.deadline);
      std::optional<RoutedLine> line = accept_if_clean(
          request, staple_points(request.p_i, request.p_j, direction, factor * context.extent),
          context);
      if (line) {
        return line;
      }
    }
  }
  return std::nullopt;
}

std::optional<RoutedLine> find_offset_staple_route(const RouteRequest& request,
                                                   const RouteContext& context) {
  // Python's `[sign * factor * extent for factor in ... for sign in (1, -1)]`.
  std::vector<double> jogs;
  for (const double factor : jog_factors) {
    for (const double sign : {1.0, -1.0}) {
      jogs.push_back(sign * factor * context.extent);
    }
  }
  for (const Direction direction : direction_order(context.center, request.p_i, request.p_j)) {
    for (const double factor : offset_factors()) {
      check_deadline(context.deadline);
      const double offset = factor * context.extent;
      for (const double jog_i : jogs) {
        for (const double jog_j : jogs) {
          std::optional<RoutedLine> line = accept_if_clean(
              request, offset_staple_points(request, direction, offset, {jog_i, jog_j}), context);
          if (line) {
            return line;
          }
        }
      }
    }
  }
  return std::nullopt;
}

}  // namespace rna_layout::pseudoknot
