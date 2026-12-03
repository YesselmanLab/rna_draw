/**
 * @file pseudoknot_docking.cpp
 * @brief Implements `pseudoknot_docking.hpp`.
 */

#include "rna_layout/pseudoknot_docking.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>

namespace rna_layout::pseudoknot {

namespace {

/// How far a linker's curve holds its end directions, as a fraction of the
/// distance it spans: longer handles swing wider around what is in the way.
constexpr std::array<double, 5> handles{0.4, 0.6, 0.8, 1.2, 1.8};
/// How far a free end turns off the way its run was heading, in radians. Straight first.
constexpr std::array<double, 5> turns{0.0, 0.35, -0.35, 0.7, -0.7};

/// One way to dock a stem: which run moves, to which side, how its flanks bend.
struct Choice {
  bool move_five = false;     ///< Move the 5' run (else the 3' run).
  double side = 1.0;          ///< Which side of the staying run the mover lands on.
  double shape_before = 0.0;  ///< A handle (anchored flank) or a turn (free end).
  double shape_after = 0.0;
};

/// What docking reads and does not change while it tries one stem.
struct Drawing {
  const Coords& coords;
  const std::vector<char>& held;  ///< Nucleotides that may not give way.
  double step;                    ///< Backbone bond length.
  double rung;                    ///< Distance across a pair.
};

Vec2 at(const Coords& coords, int i) {
  return {coords.x[static_cast<std::size_t>(i)], coords.y[static_cast<std::size_t>(i)]};
}

void put(Coords& coords, int i, const Vec2& point) {
  coords.x[static_cast<std::size_t>(i)] = point.x;
  coords.y[static_cast<std::size_t>(i)] = point.y;
}

double distance(const Vec2& a, const Vec2& b) { return std::hypot(b.x - a.x, b.y - a.y); }

Vec2 unit(const Vec2& from, const Vec2& to) {
  const double length = distance(from, to);
  return length < 1e-9 ? Vec2{} : Vec2{(to.x - from.x) / length, (to.y - from.y) / length};
}

Vec2 turned(const Vec2& v, double angle) {
  return {v.x * std::cos(angle) - v.y * std::sin(angle),
          v.x * std::sin(angle) + v.y * std::cos(angle)};
}

/// Normal of the backbone at nucleotide @p i (its neighbours give the tangent).
Vec2 backbone_normal(const Coords& coords, int i) {
  const int last = static_cast<int>(coords.x.size()) - 1;
  const Vec2 tangent = unit(at(coords, std::max(i - 1, 0)), at(coords, std::min(i + 1, last)));
  return {-tangent.y, tangent.x};
}

/// Mean distance across the pairs of @p pair_map, or @p fallback without any.
double mean_rung(const Coords& coords, const std::vector<int>& pair_map, double fallback) {
  double total = 0.0;
  int count = 0;
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    const int j = pair_map[static_cast<std::size_t>(i)];
    if (j > i) {
      total += distance(at(coords, i), at(coords, j));
      ++count;
    }
  }
  return count == 0 ? fallback : total / count;
}

/// Mean backbone bond length.
double mean_step(const Coords& coords) {
  const int n = static_cast<int>(coords.x.size());
  double total = 0.0;
  for (int i = 0; i + 1 < n; ++i) {
    total += distance(at(coords, i), at(coords, i + 1));
  }
  return n < 2 ? 1.0 : total / (n - 1);
}

/// One end of a linker: where it is and which way the chain leaves it.
struct LinkerEnd {
  Vec2 point;
  Vec2 heading;
};

/**
 * Spread the nucleotides strictly between @p from and @p to along a cubic
 * curve that leaves each end the way @p start and @p end head. A bond that
 * left a helix along its strand would run into it, so the curve leaves a
 * staying nucleotide the way the nested layout did.
 */
void spread_linker(Coords& coords, std::pair<int, int> span, const LinkerEnd& start,
                   const LinkerEnd& end, double handle) {
  const double reach = handle * distance(start.point, end.point);
  const Vec2 c1{start.point.x + start.heading.x * reach, start.point.y + start.heading.y * reach};
  const Vec2 c2{end.point.x + end.heading.x * reach, end.point.y + end.heading.y * reach};
  const int gaps = span.second - span.first;
  for (int k = 1; k < gaps; ++k) {
    const double t = static_cast<double>(k) / gaps;
    const double u = 1 - t;
    const std::array<double, 4> w{u * u * u, 3 * u * u * t, 3 * u * t * t, t * t * t};
    put(coords, span.first + k,
        {w[0] * start.point.x + w[1] * c1.x + w[2] * c2.x + w[3] * end.point.x,
         w[0] * start.point.y + w[1] * c1.y + w[2] * c2.y + w[3] * end.point.y});
  }
}

/// Lay the free end beyond @p from out straight, one step apart, heading @p heading.
void lay_free_end(Coords& coords, int from, int toward, const Vec2& heading, double step) {
  const int direction = toward > from ? 1 : -1;
  for (int k = 1; from + direction * (k - 1) != toward; ++k) {
    const Vec2 start = at(coords, from);
    put(coords, from + direction * k,
        {start.x + heading.x * step * k, start.y + heading.y * step * k});
  }
}

/// The nearest nucleotide before @p first (after @p last) that stays put, or
/// one past the chain's end when the flank is a free end.
int anchor_from(const std::vector<char>& held, int start, int direction) {
  int i = start + direction;
  while (i >= 0 && i < static_cast<int>(held.size()) && held[static_cast<std::size_t>(i)] == 0) {
    i += direction;
  }
  return i;
}

/// Longest backbone bond among nucleotides `[lo, hi]`.
double longest_bond(const Coords& coords, int lo, int hi) {
  double longest = 0.0;
  for (int i = std::max(lo, 0); i < hi && i + 1 < static_cast<int>(coords.x.size()); ++i) {
    longest = std::max(longest, distance(at(coords, i), at(coords, i + 1)));
  }
  return longest;
}

/// A stem docked one way: the new coordinates and the stretch it costs.
struct Docked {
  Coords coords;
  double longest_bond = 0.0;
};

/**
 * The layout with one run of @p stem moved beside the other as @p choice
 * says. The moved run mirrors the staying one across the rung; the flank
 * with a staying nucleotide beyond it is spread back to that nucleotide, a
 * free end runs on straight.
 */
Docked docked(const Drawing& drawing, const Stem& stem, const Choice& choice) {
  Coords coords = drawing.coords;
  const int n = static_cast<int>(coords.x.size());
  for (int k = 0; k < stem.length; ++k) {
    const int stays = choice.move_five ? stem.j - k : stem.i + k;
    const int moves = choice.move_five ? stem.i + k : stem.j - k;
    const Vec2 normal = backbone_normal(drawing.coords, stays);
    const Vec2 base = at(drawing.coords, stays);
    put(coords, moves,
        {base.x + normal.x * choice.side * drawing.rung,
         base.y + normal.y * choice.side * drawing.rung});
  }
  const int first = choice.move_five ? stem.i : stem.j - stem.length + 1;
  const int last = first + stem.length - 1;
  const int before = anchor_from(drawing.held, first, -1);
  const int after = anchor_from(drawing.held, last, 1);
  // A free end heads on the way its run was going; a run of one heads away from its partner.
  const Vec2 away = unit(at(drawing.coords, choice.move_five ? stem.j : stem.i), at(coords, first));
  const Vec2 forward = stem.length > 1 ? unit(at(coords, last - 1), at(coords, last)) : away;
  const Vec2 backward = stem.length > 1 ? unit(at(coords, first + 1), at(coords, first)) : away;
  if (before >= 0) {
    const Vec2 leaves = unit(at(drawing.coords, before), at(drawing.coords, before + 1));
    spread_linker(coords, {before, first}, {at(coords, before), leaves},
                  {at(coords, first), backward}, choice.shape_before);
  } else {
    lay_free_end(coords, first, 0, turned(backward, choice.shape_before), drawing.step);
  }
  if (after < n) {
    const Vec2 leaves = unit(at(drawing.coords, after), at(drawing.coords, after - 1));
    spread_linker(coords, {last, after}, {at(coords, last), forward}, {at(coords, after), leaves},
                  choice.shape_after);
  } else {
    lay_free_end(coords, last, n - 1, turned(forward, choice.shape_after), drawing.step);
  }
  return {coords, longest_bond(coords, before, after)};
}

/// Every way to dock with the given run moving: both sides, every pair of flank shapes.
std::vector<Choice> choices(bool move_five, const std::vector<double>& before,
                            const std::vector<double>& after) {
  std::vector<Choice> all;
  for (const double side : {1.0, -1.0}) {
    for (const double shape_before : before) {
      for (const double shape_after : after) {
        all.push_back({move_five, side, shape_before, shape_after});
      }
    }
  }
  return all;
}

/// The shapes to try for the flank that ends at @p anchor: handles when a
/// nucleotide stays there, turns when it is a free end.
std::vector<double> shapes_for(int anchor, int n) {
  return anchor >= 0 && anchor < n ? std::vector<double>(handles.begin(), handles.end())
                                   : std::vector<double>(turns.begin(), turns.end());
}

/// The best clean way to dock @p stem, or nothing: least stretched wins.
std::optional<Docked> best_docking(const Drawing& drawing, const Stem& stem,
                                   const overlap::OverlapTracker& tracker, int allowed_overlaps) {
  const int n = static_cast<int>(drawing.coords.x.size());
  std::optional<Docked> best;
  for (const bool move_five : {false, true}) {
    const int first = move_five ? stem.i : stem.j - stem.length + 1;
    const std::vector<double> before = shapes_for(anchor_from(drawing.held, first, -1), n);
    const std::vector<double> after =
        shapes_for(anchor_from(drawing.held, first + stem.length - 1, 1), n);
    for (const Choice& choice : choices(move_five, before, after)) {
      Docked candidate = docked(drawing, stem, choice);
      if (candidate.longest_bond > max_bond_stretch * drawing.step ||
          (best && candidate.longest_bond >= best->longest_bond - 1e-9)) {
        continue;
      }
      if (tracker.check_moved(candidate.coords.x, candidate.coords.y).num_overlaps() <=
          allowed_overlaps) {
        best = std::move(candidate);
      }
    }
  }
  return best;
}

/// Nucleotides that do not give way when a run moves: paired ones and those of every crossing stem.
std::vector<char> held_nucleotides(const std::vector<int>& pair_map,
                                   const std::vector<Stem>& crossing) {
  std::vector<char> held(pair_map.size(), 0);
  for (std::size_t i = 0; i < pair_map.size(); ++i) {
    held[i] = pair_map[i] >= 0 ? 1 : 0;
  }
  for (const Stem& stem : crossing) {
    for (const auto& [i, j] : stem.pairs()) {
      held[static_cast<std::size_t>(i)] = held[static_cast<std::size_t>(j)] = 1;
    }
  }
  return held;
}

}  // namespace

DockingResult dock_crossings(const Coords& coords, const std::vector<int>& base_pair_map,
                             const std::vector<Stem>& crossing,
                             const overlap::OverlapParams& params) {
  DockingResult result{coords, base_pair_map, {}, {}};
  if (crossing.empty() || coords.x.size() < 2) {
    result.remaining = crossing;
    return result;
  }
  const double step = mean_step(coords);
  const double rung = mean_rung(coords, base_pair_map, step);
  const int allowed =
      overlap::check_overlaps(coords.x, coords.y, base_pair_map, params).num_overlaps();
  std::vector<Stem> order = crossing;
  std::stable_sort(order.begin(), order.end(),
                   [](const Stem& a, const Stem& b) { return a.length > b.length; });
  for (const Stem& stem : order) {
    std::vector<int> with_stem = result.pair_map;
    for (const auto& [i, j] : stem.pairs()) {
      with_stem[static_cast<std::size_t>(i)] = j;
      with_stem[static_cast<std::size_t>(j)] = i;
    }
    const std::vector<char> held = held_nucleotides(result.pair_map, crossing);
    const overlap::OverlapTracker tracker(result.coords.x, result.coords.y, with_stem, params);
    std::optional<Docked> best =
        best_docking({result.coords, held, step, rung}, stem, tracker, allowed);
    if (!best) {
      result.remaining.push_back(stem);
      continue;
    }
    result.coords = std::move(best->coords);
    result.pair_map = std::move(with_stem);
    for (const Pair& pair : stem.pairs()) {
      result.docked_pairs.push_back(pair);
    }
  }
  return result;
}

}  // namespace rna_layout::pseudoknot
