/**
 * @file edit.cpp
 * @brief Implements the editor's hand edits (`edit.hpp`).
 */

#include "rna_layout/edit.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "rna_layout/postpass.hpp"

namespace rna_layout::edit {

namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double two_pi = 2.0 * pi;
/// A helix may swing at most this far from where it was picked (a half turn is barred).
constexpr double max_swing = 120.0 * pi / 180.0;
/// Gap kept between a turning helix and the next helix on its loop.
constexpr double neighbor_margin = 8.0 * pi / 180.0;
/// Below this share of the total spread a drawing has no long axis (a circle).
constexpr double isotropy_tolerance = 1e-9;
/// A moved piece snaps when it lands within this share of a backbone step of one step away.
constexpr double snap_window = 0.35;

int size_of(const std::vector<int>& pair_map) { return static_cast<int>(pair_map.size()); }

void require_inside(const std::vector<int>& pair_map, int index, const char* what) {
  if (index < 0 || index >= size_of(pair_map)) {
    throw std::out_of_range(what);
  }
}

/// The 5' end of a pair, checked.
void require_opener(const std::vector<int>& pair_map, int start, const char* what) {
  require_inside(pair_map, start, what);
  if (pair_map[start] <= start) {
    throw std::out_of_range(what);
  }
}

Vec2 at(const Coords& coords, int index) { return {coords.x[index], coords.y[index]}; }

/// Wrap an angle to `(-pi, pi]`.
double normalized(double angle) {
  const double wrapped = std::fmod(angle, two_pi);
  if (wrapped <= -pi) {
    return wrapped + two_pi;
  }
  return wrapped > pi ? wrapped - two_pi : wrapped;
}

double direction_from(Vec2 pivot, Vec2 point) {
  return std::atan2(point.y - pivot.y, point.x - pivot.x);
}

Vec2 centroid(const Coords& coords) {
  const std::size_t n = coords.x.size();
  if (n == 0) {
    return {};
  }
  Vec2 sum;
  for (std::size_t i = 0; i < n; ++i) {
    sum.x += coords.x[i];
    sum.y += coords.y[i];
  }
  return {sum.x / static_cast<double>(n), sum.y / static_cast<double>(n)};
}

/// Middle of the outermost pair of the helix starting at @p start.
Vec2 helix_base(const Coords& coords, const std::vector<int>& pair_map, int start) {
  const int end = pair_map[start];
  return {0.5 * (coords.x[start] + coords.x[end]), 0.5 * (coords.y[start] + coords.y[end])};
}

/// The stem ends on the ring of the loop closed at @p opener.
std::vector<int> anchors_of(const std::vector<int>& pair_map, int opener) {
  std::vector<int> anchors;
  for (const int node : loop_ring(pair_map, opener)) {
    if (pair_map[node] != -1) {
      anchors.push_back(node);
    }
  }
  return anchors;
}

/// Counter-clockwise (+1) or clockwise (-1): the way the ring's anchors run round the loop.
/// The sign of the area they enclose, which holds however wide the gap between two of them is.
double winding(const Coords& coords, const std::vector<int>& anchors) {
  double doubled_area = 0.0;
  for (std::size_t k = 0; k < anchors.size(); ++k) {
    const Vec2 here = at(coords, anchors[k]);
    const Vec2 next = at(coords, anchors[(k + 1) % anchors.size()]);
    doubled_area += here.x * next.y - next.x * here.y;
  }
  return doubled_area < 0.0 ? -1.0 : 1.0;
}

/// One loop's circle, as `respace_loop` draws on it.
struct LoopCircle {
  Vec2 center;
  double radius = 0.0;
  double winding = 1.0;
};

/// Spread the unpaired nucleotides `ring[first..last)` evenly on @p circle
/// between the anchors just before and just after them.
void spread_run(Coords& coords, const std::vector<int>& ring, std::size_t first, std::size_t last,
                const LoopCircle& circle) {
  const double from = direction_from(circle.center, at(coords, ring[first - 1]));
  const double to = direction_from(circle.center, at(coords, ring[last]));
  double sweep = std::fmod((to - from) * circle.winding, two_pi);
  if (sweep <= 0.0) {
    sweep += two_pi;
  }
  const double count = static_cast<double>(last - first);
  for (std::size_t k = first; k < last; ++k) {
    const double share = static_cast<double>(k - first + 1) / (count + 1.0);
    const double angle = from + circle.winding * sweep * share;
    coords.x[ring[k]] = circle.center.x + circle.radius * std::cos(angle);
    coords.y[ring[k]] = circle.center.y + circle.radius * std::sin(angle);
  }
}

/// Mirror `coords[range]` across the line through @p point along @p along.
void reflect_range(Coords& coords, postpass::IndexRange range, Vec2 point, Vec2 along) {
  const double norm = std::hypot(along.x, along.y);
  if (norm == 0.0) {
    return;
  }
  const Vec2 unit{along.x / norm, along.y / norm};
  for (int i = range.start; i <= range.end; ++i) {
    const double dx = coords.x[i] - point.x;
    const double dy = coords.y[i] - point.y;
    const double along_line = dx * unit.x + dy * unit.y;
    coords.x[i] = point.x + 2.0 * along_line * unit.x - dx;
    coords.y[i] = point.y + 2.0 * along_line * unit.y - dy;
  }
}

/// The unpaired run on one side of a moved helix: ring positions
/// `[first, last)`, and the ring position of the neighbour stem end it
/// reaches (`-1` for a free tail).
struct Connector {
  int first = 0;
  int last = 0;
  int far = -1;
};

/// The connector reaching back (@p step -1) or forward (+1) from ring position @p from.
Connector connector_from(const std::vector<int>& ring, const std::vector<int>& pair_map, int from,
                         int step) {
  int cursor = from + step;
  while (cursor >= 0 && cursor < static_cast<int>(ring.size()) && pair_map[ring[cursor]] == -1) {
    cursor += step;
  }
  const bool reaches_a_stem = cursor >= 0 && cursor < static_cast<int>(ring.size());
  const int far = reaches_a_stem ? cursor : -1;
  return step < 0 ? Connector{cursor + 1, from, far} : Connector{from + 1, cursor, far};
}

/// Carry a connector along with its near end, which went from @p before to
/// @p after: turned and stretched about its far end, or shifted when it has none.
void follow(Coords& coords, const std::vector<int>& ring, const Connector& run, Vec2 before,
            Vec2 after) {
  const Vec2 fixed = run.far < 0 ? Vec2{} : at(coords, ring[run.far]);
  const Vec2 old_span{before.x - fixed.x, before.y - fixed.y};
  const Vec2 new_span{after.x - fixed.x, after.y - fixed.y};
  const double scale = old_span.x * old_span.x + old_span.y * old_span.y;
  const bool shifts = run.far < 0 || scale == 0.0;
  // The complex ratio new_span / old_span: one turn-and-stretch about `fixed`.
  const Vec2 ratio{(new_span.x * old_span.x + new_span.y * old_span.y) / (shifts ? 1.0 : scale),
                   (new_span.y * old_span.x - new_span.x * old_span.y) / (shifts ? 1.0 : scale)};
  for (int k = run.first; k < run.last; ++k) {
    const int node = ring[k];
    if (shifts) {
      coords.x[node] += after.x - before.x;
      coords.y[node] += after.y - before.y;
      continue;
    }
    const Vec2 arm{coords.x[node] - fixed.x, coords.y[node] - fixed.y};
    coords.x[node] = fixed.x + arm.x * ratio.x - arm.y * ratio.y;
    coords.y[node] = fixed.y + arm.x * ratio.y + arm.y * ratio.x;
  }
}

/// The vector from the moved piece (shifted by @p offset) to the nearest
/// nucleotide that is not @p held_out, if one lies within @p reach.
std::optional<Vec2> nearest_gap(const Coords& coords, const std::vector<char>& held_out,
                                postpass::IndexRange piece, Vec2 offset, double reach) {
  const auto [low_x, high_x] =
      std::minmax_element(coords.x.begin() + piece.start, coords.x.begin() + piece.end + 1);
  const auto [low_y, high_y] =
      std::minmax_element(coords.y.begin() + piece.start, coords.y.begin() + piece.end + 1);
  double best = reach * reach;
  std::optional<Vec2> gap;
  for (int other = 0; other < static_cast<int>(coords.x.size()); ++other) {
    const double x = coords.x[other] - offset.x;
    const double y = coords.y[other] - offset.y;
    const bool is_far =
        x < *low_x - reach || x > *high_x + reach || y < *low_y - reach || y > *high_y + reach;
    if (held_out[other] != 0 || is_far) {
      continue;
    }
    for (int own = piece.start; own <= piece.end; ++own) {
      const double dx = x - coords.x[own];
      const double dy = y - coords.y[own];
      if (dx * dx + dy * dy < best) {
        best = dx * dx + dy * dy;
        gap = Vec2{dx, dy};
      }
    }
  }
  return gap;
}

/// @p offset, adjusted so a piece that arrives about one backbone step from
/// another nucleotide rests at exactly one step. A piece that began that
/// close is not snapped: it would stick to where it started.
Vec2 snapped(const Coords& coords, const std::vector<char>& held_out, postpass::IndexRange piece,
             Vec2 offset) {
  const double step = postpass::median_backbone_step(coords);
  const double reach = (1.0 + snap_window) * step;
  if (step <= 0.0 || nearest_gap(coords, held_out, piece, {}, reach)) {
    return offset;
  }
  const std::optional<Vec2> gap = nearest_gap(coords, held_out, piece, offset, reach);
  const double distance = gap ? std::hypot(gap->x, gap->y) : 0.0;
  if (distance < (1.0 - snap_window) * step) {
    return offset;
  }
  const double closing = (distance - step) / distance;
  return {offset.x + gap->x * closing, offset.y + gap->y * closing};
}

}  // namespace

int parent_opener(const std::vector<int>& pair_map, int index) {
  require_inside(pair_map, index, "parent_opener: index outside the structure");
  const int partner = pair_map[index];
  int cursor = (partner == -1 ? index : std::min(index, partner)) - 1;
  while (cursor >= 0) {
    const int other = pair_map[cursor];
    if (other > cursor) {
      return cursor;
    }
    // A 3' end to the left closes a sibling: skip that whole stem.
    cursor = other == -1 ? cursor - 1 : other - 1;
  }
  return exterior;
}

std::vector<int> loop_ring(const std::vector<int>& pair_map, int opener) {
  if (opener != exterior) {
    require_opener(pair_map, opener, "loop_ring: not the 5' end of a pair");
  }
  const int last = opener == exterior ? size_of(pair_map) - 1 : pair_map[opener] - 1;
  std::vector<int> ring;
  if (opener != exterior) {
    ring.push_back(opener);
  }
  for (int i = opener + 1; i <= last; ++i) {
    ring.push_back(i);
    if (pair_map[i] > i) {
      i = pair_map[i];
      ring.push_back(i);
    }
  }
  if (opener != exterior) {
    ring.push_back(pair_map[opener]);
  }
  return ring;
}

Vec2 loop_center(const Coords& coords, const std::vector<int>& pair_map, int opener) {
  Vec2 sum;
  int count = 0;
  for (const int node : loop_ring(pair_map, opener)) {
    const bool is_child_end = pair_map[node] != -1 && pair_map[node] < node &&
                              (opener == exterior || node != pair_map[opener]);
    if (is_child_end) {
      continue;
    }
    sum.x += coords.x[node];
    sum.y += coords.y[node];
    ++count;
  }
  if (count == 0) {
    throw std::invalid_argument("loop_center: empty loop");
  }
  return {sum.x / count, sum.y / count};
}

Swing swing_limits(const Coords& coords, const std::vector<int>& pair_map, const Hinge& hinge) {
  require_opener(pair_map, hinge.start, "swing_limits: not the 5' end of a pair");
  Swing swing{direction_from(hinge.pivot, helix_base(coords, pair_map, hinge.start)), -max_swing,
              max_swing};
  const int opener = parent_opener(pair_map, hinge.start);
  if (opener == exterior) {
    // No circle to go round: each other stem end bounds the swing by its direction from the pivot.
    for (const int anchor : anchors_of(pair_map, exterior)) {
      const double deviation =
          normalized(direction_from(hinge.pivot, at(coords, anchor)) - swing.reference);
      if (anchor == hinge.start || anchor == pair_map[hinge.start]) {
        continue;
      }
      if (deviation > 0.0) {
        swing.highest = std::min(swing.highest, std::max(0.0, deviation - neighbor_margin));
      } else if (deviation < 0.0) {
        swing.lowest = std::max(swing.lowest, std::min(0.0, deviation + neighbor_margin));
      }
    }
    return swing;
  }
  const std::vector<int> ring = loop_ring(pair_map, opener);
  const double way = winding(coords, anchors_of(pair_map, opener));
  const int position =
      static_cast<int>(std::find(ring.begin(), ring.end(), hinge.start) - ring.begin());
  // The helix turns toward the stem end each connector reaches until the arc between the two
  // facing ends is down to the margin for each bond along it, so the ends never cross.
  const auto room = [&](const Connector& run, int own, double side) {
    const double arc = std::fmod(side * way *
                                     (direction_from(hinge.pivot, at(coords, ring[run.far])) -
                                      direction_from(hinge.pivot, at(coords, ring[own]))),
                                 two_pi);
    const double kept = neighbor_margin * static_cast<double>(run.last - run.first + 1);
    return std::max(0.0, (arc < 0.0 ? arc + two_pi : arc) - kept);
  };
  const double back = room(connector_from(ring, pair_map, position, -1), position, -1.0);
  const double ahead = room(connector_from(ring, pair_map, position + 1, +1), position + 1, +1.0);
  swing.lowest = std::max(swing.lowest, way > 0.0 ? -back : -ahead);
  swing.highest = std::min(swing.highest, way > 0.0 ? ahead : back);
  return swing;
}

void rotate_helix(Coords& coords, const std::vector<int>& pair_map, const Hinge& hinge,
                  const Swing& swing, double angle) {
  require_opener(pair_map, hinge.start, "rotate_helix: not the 5' end of a pair");
  const double current = normalized(
      direction_from(hinge.pivot, helix_base(coords, pair_map, hinge.start)) - swing.reference);
  const double allowed = std::clamp(current + angle, swing.lowest, swing.highest) - current;
  postpass::rotate_range(coords, {hinge.start, pair_map[hinge.start]},
                         {hinge.pivot.x, hinge.pivot.y}, allowed);
}

void respace_loop(Coords& coords, const std::vector<int>& pair_map, int opener, Vec2 center) {
  if (opener == exterior) {
    return;
  }
  const std::vector<int> ring = loop_ring(pair_map, opener);
  const std::vector<int> anchors = anchors_of(pair_map, opener);
  LoopCircle circle{center, 0.0, winding(coords, anchors)};
  for (const int anchor : anchors) {
    circle.radius += std::hypot(coords.x[anchor] - center.x, coords.y[anchor] - center.y);
  }
  circle.radius /= static_cast<double>(anchors.size());
  if (circle.radius <= 0.0) {
    return;
  }
  // The ring starts and ends on the closing pair, so every run has an anchor on both sides.
  for (std::size_t k = 1; k < ring.size(); ++k) {
    if (pair_map[ring[k]] != -1) {
      continue;
    }
    const std::size_t first = k;
    while (pair_map[ring[k]] == -1) {
      ++k;
    }
    spread_run(coords, ring, first, k, circle);
  }
}

void flip_helix(Coords& coords, const std::vector<int>& pair_map, const Hinge& hinge) {
  require_opener(pair_map, hinge.start, "flip_helix: not the 5' end of a pair");
  const Vec2 base = helix_base(coords, pair_map, hinge.start);
  reflect_range(coords, {hinge.start, pair_map[hinge.start]}, hinge.pivot,
                {base.x - hinge.pivot.x, base.y - hinge.pivot.y});
}

void move_branch(Coords& coords, const std::vector<int>& pair_map, int start, Vec2 offset,
                 bool snaps_to_neighbors) {
  require_opener(pair_map, start, "move_branch: not the 5' end of a pair");
  const postpass::IndexRange piece{start, pair_map[start]};
  const std::vector<int> ring = loop_ring(pair_map, parent_opener(pair_map, start));
  const int position = static_cast<int>(std::find(ring.begin(), ring.end(), start) - ring.begin());
  const Connector before = connector_from(ring, pair_map, position, -1);
  const Connector after = connector_from(ring, pair_map, position + 1, +1);
  if (snaps_to_neighbors) {
    // The connectors bend with the move, and the stem ends they reach are bonded to them.
    std::vector<char> held_out(coords.x.size(), 0);
    std::fill(held_out.begin() + piece.start, held_out.begin() + piece.end + 1, 1);
    for (const Connector& run : {before, after}) {
      for (int k = run.first; k < run.last; ++k) {
        held_out[ring[k]] = 1;
      }
      if (run.far >= 0) {
        held_out[ring[run.far]] = 1;
      }
    }
    offset = snapped(coords, held_out, piece, offset);
  }
  const Vec2 old_start = at(coords, piece.start);
  const Vec2 old_end = at(coords, piece.end);
  postpass::translate_range(coords, piece, {offset.x, offset.y});
  follow(coords, ring, before, old_start, at(coords, piece.start));
  follow(coords, ring, after, old_end, at(coords, piece.end));
}

void translate(Coords& coords, const std::vector<int>& indices, Vec2 offset) {
  for (const int index : indices) {
    coords.x.at(static_cast<std::size_t>(index)) += offset.x;
    coords.y.at(static_cast<std::size_t>(index)) += offset.y;
  }
}

void flip_drawing(Coords& coords) {
  const double center_x = centroid(coords).x;
  for (double& x : coords.x) {
    x = 2.0 * center_x - x;
  }
}

void scale_drawing(Coords& coords, double factor) {
  const Vec2 center = centroid(coords);
  for (std::size_t i = 0; i < coords.x.size(); ++i) {
    coords.x[i] = center.x + (coords.x[i] - center.x) * factor;
    coords.y[i] = center.y + (coords.y[i] - center.y) * factor;
  }
}

std::optional<double> principal_angle(const Coords& coords) {
  const Vec2 center = centroid(coords);
  double spread_x = 0.0;
  double spread_y = 0.0;
  double shared = 0.0;
  for (std::size_t i = 0; i < coords.x.size(); ++i) {
    const double dx = coords.x[i] - center.x;
    const double dy = coords.y[i] - center.y;
    spread_x += dx * dx;
    spread_y += dy * dy;
    shared += dx * dy;
  }
  const double total = spread_x + spread_y;
  const bool is_round = std::hypot(spread_x - spread_y, 2.0 * shared) < isotropy_tolerance * total;
  if (total <= 0.0 || is_round) {
    return std::nullopt;
  }
  const double angle = std::fmod(0.5 * std::atan2(2.0 * shared, spread_x - spread_y), pi);
  return angle < 0.0 ? angle + pi : angle;
}

void orient_drawing(Coords& coords, double target_angle) {
  const std::optional<double> current = principal_angle(coords);
  if (!current || coords.x.empty()) {
    return;
  }
  const Vec2 center = centroid(coords);
  postpass::rotate_range(coords, {0, static_cast<int>(coords.x.size()) - 1}, {center.x, center.y},
                         target_angle - *current);
}

}  // namespace rna_layout::edit
