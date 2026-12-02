/**
 * @file postpass.cpp
 * @brief Implements `postpass.hpp`, following `rna_draw/layout/postpass.py`
 *        top to bottom. Floating-point expressions keep Python's operation
 *        order (`std::hypot` for `math.hypot`, `pi / 180` for
 *        `math.radians`) so coordinates agree to 1e-9.
 */

#include "rna_layout/postpass.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>

namespace rna_layout::postpass {

namespace st = structure_tree;
using overlap::OverlapKind;
using overlap::PrimId;
using overlap::PrimKind;
using overlap::Witness;

double median_backbone_step(const Coords& coords) {
  const std::size_t n = coords.x.size();
  if (n < 2) {
    return 0.0;
  }
  std::vector<double> steps(n - 1);
  for (std::size_t i = 0; i + 1 < n; ++i) {
    steps[i] = std::hypot(coords.x[i + 1] - coords.x[i], coords.y[i + 1] - coords.y[i]);
  }
  std::sort(steps.begin(), steps.end());
  const std::size_t middle = steps.size() / 2;
  if (steps.size() % 2 == 1) {
    return steps[middle];
  }
  return (steps[middle - 1] + steps[middle]) / 2;
}

namespace {

/// CPython's `math.radians` multiplies by this exact constant.
constexpr double deg_to_rad = 3.14159265358979323846 / 180.0;

/*===========================================================================
 *  Geometry helpers
 *==========================================================================*/

/// `_end_indices`: both nucleotides a primitive touches, lower first.
std::pair<int, int> end_indices(const PrimId& pid, const std::vector<int>& pair_map) {
  switch (pid.kind) {
    case PrimKind::nt:
      return {pid.index, pid.index};
    case PrimKind::bb:
      return {pid.index, pid.index + 1};
    case PrimKind::pair: {
      const int partner = pair_map[pid.index];
      return pid.index < partner ? std::pair{pid.index, partner} : std::pair{partner, pid.index};
    }
    case PrimKind::pkbrung:
    case PrimKind::pkline:
      break;  // pseudoknot-tier labels; never in a checker witness
  }
  throw std::invalid_argument("unknown witness primitive kind");
}

/// `_alt_witness_nucleotides`: upper-index nucleotide of each side.
std::pair<int, int> alt_witness_nucleotides(const Witness& witness,
                                            const std::vector<int>& pair_map) {
  return {end_indices(witness.id_a, pair_map).second, end_indices(witness.id_b, pair_map).second};
}

/// `_loop_radius`: mean member-to-center distance.
double loop_radius(const std::vector<int>& members, const Coords& coords,
                   std::pair<double, double> center) {
  if (members.empty()) {
    return 0.0;
  }
  double total = 0.0;
  for (const int m : members) {
    total += std::hypot(coords.x[m] - center.first, coords.y[m] - center.second);
  }
  return total / static_cast<double>(members.size());
}

/// Centroid of a contiguous range (`loop_center(list(range(start, end + 1)))`).
std::pair<double, double> range_center(IndexRange range, const Coords& coords) {
  double sum_x = 0.0;
  double sum_y = 0.0;
  for (int i = range.start; i <= range.end; ++i) {
    sum_x += coords.x[i];
  }
  for (int i = range.start; i <= range.end; ++i) {
    sum_y += coords.y[i];
  }
  const auto count = static_cast<double>(range.end - range.start + 1);
  return {sum_x / count, sum_y / count};
}

IndexRange range_of(const st::Branch& branch) { return {branch.start, branch.end}; }

bool all_finite(const Coords& coords) {
  const auto is_finite = [](double v) { return std::isfinite(v); };
  return std::all_of(coords.x.begin(), coords.x.end(), is_finite) &&
         std::all_of(coords.y.begin(), coords.y.end(), is_finite);
}

/// Python's `OverlapKind` sorts by STRING value: capsule_capsule <
/// disk_capsule < disk_disk -- the reverse of the pinned integer values.
int python_kind_rank(OverlapKind kind) {
  switch (kind) {
    case OverlapKind::capsule_capsule:
      return 0;
    case OverlapKind::disk_capsule:
      return 1;
    case OverlapKind::disk_disk:
      return 2;
  }
  return 3;
}

/*===========================================================================
 *  Candidate generators (`_branch_candidates`, `_inflate_candidates`)
 *==========================================================================*/

bool has_member(const st::Loop& loop, int k) {
  return std::find(loop.members.begin(), loop.members.end(), k) != loop.members.end();
}

/// Appends one witness's candidate moves to `out`, at fixed `coords`.
struct CandidateBuilder {
  const SearchContext& context;
  const Coords& coords;
  std::vector<Move>& out;

  /// `_branch_candidates`: nothing for a bare member, else exterior or interior moves.
  void add_branch_moves(const st::Loop& loop, const std::optional<st::Branch>& branch,
                        int other_k) {
    if (!branch) {
      return;
    }
    if (!loop.closing_pair) {
      add_exterior_moves(range_of(*branch), other_k);
      return;
    }
    add_interior_moves(loop, range_of(*branch));
  }

  /// `_rotate_candidates` then `_translate_candidates` about an interior loop.
  void add_interior_moves(const st::Loop& loop, IndexRange branch) {
    const std::pair<double, double> center = st::loop_center(loop.members, coords.x, coords.y);
    for (const double degrees : context.config.angle_steps_deg) {
      out.emplace_back(RotateMove{branch, center, degrees});
    }
    const auto [bx, by] = range_center(branch, coords);
    const double dx = bx - center.first;
    const double dy = by - center.second;
    const double distance = std::hypot(dx, dy);
    if (distance == 0.0) {
      return;  // branch sits on the loop center: no outward direction
    }
    const double ux = dx / distance;
    const double uy = dy / distance;
    const double radius = loop_radius(loop.members, coords, center);
    for (const double fraction : context.config.translate_fractions) {
      const double step = fraction * radius;
      out.emplace_back(
          TranslateMove{branch, {ux * step, uy * step}, fraction, TranslateSource::loop_radius});
    }
  }

  /// `_exterior_translate_candidates`: push a top-level branch away from @p other_k.
  void add_exterior_moves(IndexRange branch, int other_k) {
    const auto [bx, by] = range_center(branch, coords);
    const double dx = bx - coords.x[other_k];
    const double dy = by - coords.y[other_k];
    const double distance = std::hypot(dx, dy);
    if (distance == 0.0) {
      return;
    }
    const double ux = dx / distance;
    const double uy = dy / distance;
    const double unit_step = median_backbone_step(coords);
    for (const double fraction : context.config.exterior_translate_steps) {
      const double step = fraction * unit_step;
      out.emplace_back(
          TranslateMove{branch, {ux * step, uy * step}, fraction, TranslateSource::exterior_step});
    }
  }

  /// `_inflate_candidates`: every loop with `ka` or `kb` on its boundary, tree order.
  void add_inflate_moves(const Witness& witness) {
    const auto [ka, kb] = witness_nucleotides(witness, context.pair_map);
    for (const st::Loop& loop : context.tree.loops) {
      if (!has_member(loop, ka) && !has_member(loop, kb)) {
        continue;
      }
      for (const double factor : context.config.inflate_factors) {
        out.emplace_back(InflateMove{&loop, factor});
      }
    }
  }
};

using Clock = std::chrono::steady_clock;

/// When `config.time_budget_s` (counted from now) runs out; `nullopt` = never.
std::optional<Clock::time_point> deadline_of(const PostPassConfig& config) {
  if (!config.time_budget_s) {
    return std::nullopt;
  }
  return Clock::now() + std::chrono::duration_cast<Clock::duration>(
                            std::chrono::duration<double>(*config.time_budget_s));
}

/// `_budget_exceeded`, but polled before every candidate evaluation.
bool is_past(const std::optional<Clock::time_point>& deadline) {
  return deadline && Clock::now() >= *deadline;
}

/*===========================================================================
 *  Move search (`_apply_first_improving`, `_try_witnesses`)
 *==========================================================================*/

/// `_try_witnesses` / `_apply_first_improving`, with scratch buffers reused
/// across the whole pass. Each candidate is judged by `tracker`, which
/// re-tests only the primitives the move displaced (same report as a full
/// check, at a fraction of the cost on a large structure). Unlike Python, the time budget is
/// checked before every candidate, not only between accepted moves: one sweep over a large
/// structure's candidates can take over a second (WP1 finding 4).
struct MoveSearch {
  const SearchContext& context;
  std::optional<Clock::time_point> deadline;
  overlap::OverlapTracker tracker;  ///< Of the layout the moves start from.
  std::vector<Move> moves;
  Coords trial;

  /// Each witness's candidates in turn until one strictly improves (or the
  /// budget runs out: nothing). Returns the accepted move's label; its
  /// coordinates are left in `trial`.
  std::optional<std::string> try_witnesses(const std::vector<Witness>& witnesses,
                                           const Coords& current,
                                           decltype(candidate_moves)* generate) {
    for (const Witness& witness : witnesses) {
      if (is_past(deadline)) {
        return std::nullopt;
      }
      generate(context, witness, current, moves);
      std::optional<std::string> applied = first_improving(current);
      if (applied) {
        return applied;
      }
    }
    return std::nullopt;
  }

  /// First of `moves` that strictly lowers the overlap count.
  std::optional<std::string> first_improving(const Coords& current) {
    for (const Move& move : moves) {
      if (is_past(deadline)) {
        return std::nullopt;
      }
      trial.x.assign(current.x.begin(), current.x.end());
      trial.y.assign(current.y.begin(), current.y.end());
      apply_move(move, trial, context.pair_map);
      if (!all_finite(trial)) {
        continue;
      }
      if (tracker.check_moved(trial.x, trial.y).num_overlaps() < tracker.report().num_overlaps()) {
        return move_label(move);
      }
    }
    return std::nullopt;
  }
};

/// `printf`-style label over an index range and one `%g` config value
/// (Python's `f"{value:g}"` formats identically).
std::string format_label(const char* format, IndexRange range, double value) {
  std::array<char, 96> buffer{};
  std::snprintf(buffer.data(), buffer.size(), format, range.start, range.end, value);
  return buffer.data();
}

}  // namespace

/*===========================================================================
 *  Public building blocks
 *==========================================================================*/

void rotate_range(Coords& coords, IndexRange range, std::pair<double, double> pivot,
                  double angle_rad) {
  const double cos_a = std::cos(angle_rad);
  const double sin_a = std::sin(angle_rad);
  const auto [cx, cy] = pivot;
  for (int i = range.start; i <= range.end; ++i) {
    const double dx = coords.x[i] - cx;
    const double dy = coords.y[i] - cy;
    coords.x[i] = cx + dx * cos_a - dy * sin_a;
    coords.y[i] = cy + dx * sin_a + dy * cos_a;
  }
}

void translate_range(Coords& coords, IndexRange range, std::pair<double, double> offset) {
  for (int i = range.start; i <= range.end; ++i) {
    coords.x[i] = coords.x[i] + offset.first;
    coords.y[i] = coords.y[i] + offset.second;
  }
}

void inflate_loop(Coords& coords, const st::Loop& loop, const std::vector<int>& pair_map,
                  double factor) {
  const auto [cx, cy] = st::loop_center(loop.members, coords.x, coords.y);
  // `_spread_unpaired_members`: the loop's own (paired) closing pair stays put.
  for (const int m : loop.members) {
    if (pair_map[m] != -1) {
      continue;
    }
    coords.x[m] = cx + factor * (coords.x[m] - cx);
    coords.y[m] = cy + factor * (coords.y[m] - cy);
  }
  // `_translate_branch_for_inflation`: move each branch by its attachment
  // midpoint's radial displacement so the stem-base chord stays rigid.
  for (const st::Branch& branch : loop.children) {
    const auto [i, j] = branch.closing_pair;
    const double mid_x = (coords.x[i] + coords.x[j]) / 2.0;
    const double mid_y = (coords.y[i] + coords.y[j]) / 2.0;
    const double scaled_x = cx + factor * (mid_x - cx);
    const double scaled_y = cy + factor * (mid_y - cy);
    translate_range(coords, range_of(branch), {scaled_x - mid_x, scaled_y - mid_y});
  }
}

std::pair<int, int> witness_nucleotides(const Witness& witness, const std::vector<int>& pair_map) {
  return {end_indices(witness.id_a, pair_map).first, end_indices(witness.id_b, pair_map).first};
}

ResolvedWitness resolve_witness(const st::StructureTree& tree, const Witness& witness,
                                const std::vector<int>& pair_map) {
  const auto [ka, kb] = witness_nucleotides(witness, pair_map);
  const st::LcaResult lca = st::lca_loop_and_branches(tree, ka, kb);
  const ResolvedWitness first{lca.loop, lca.branch_a, ka, lca.branch_b, kb};
  if (lca.branch_a || lca.branch_b) {
    return first;
  }
  const auto [alt_ka, alt_kb] = alt_witness_nucleotides(witness, pair_map);
  if (alt_ka == ka && alt_kb == kb) {
    return first;
  }
  const st::LcaResult alt = st::lca_loop_and_branches(tree, alt_ka, alt_kb);
  if (alt.branch_a || alt.branch_b) {
    return {alt.loop, alt.branch_a, alt_ka, alt.branch_b, alt_kb};
  }
  return first;
}

std::vector<Witness> sorted_like_python(std::vector<Witness> witnesses) {
  std::sort(witnesses.begin(), witnesses.end(), [](const Witness& lhs, const Witness& rhs) {
    const int lhs_rank = python_kind_rank(lhs.kind);
    const int rhs_rank = python_kind_rank(rhs.kind);
    if (lhs_rank != rhs_rank) {
      return lhs_rank < rhs_rank;
    }
    if (!(lhs.id_a == rhs.id_a)) {
      return lhs.id_a < rhs.id_a;
    }
    return lhs.id_b < rhs.id_b;
  });
  return witnesses;
}

void candidate_moves(const SearchContext& context, const Witness& witness, const Coords& coords,
                     std::vector<Move>& out) {
  out.clear();
  const ResolvedWitness resolved = resolve_witness(context.tree, witness, context.pair_map);
  CandidateBuilder builder{context, coords, out};
  builder.add_branch_moves(*resolved.loop, resolved.branch_a, resolved.kb);
  builder.add_branch_moves(*resolved.loop, resolved.branch_b, resolved.ka);
  builder.add_inflate_moves(witness);
}

void nudge_moves(const SearchContext& context, const Witness& witness, const Coords& coords,
                 std::vector<Move>& out) {
  out.clear();
  const std::array<std::pair<int, int>, 2> sides{end_indices(witness.id_a, context.pair_map),
                                                 end_indices(witness.id_b, context.pair_map)};
  for (std::size_t side = 0; side < 2; ++side) {
    const auto [other_a, other_b] = sides[1 - side];
    const double other_x = (coords.x[other_a] + coords.x[other_b]) / 2.0;
    const double other_y = (coords.y[other_a] + coords.y[other_b]) / 2.0;
    const auto [first, second] = sides[side];
    // A disk names its one nucleotide twice.
    for (const int k :
         first == second ? std::vector<int>{first} : std::vector<int>{first, second}) {
      const double dx = coords.x[k] - other_x;
      const double dy = coords.y[k] - other_y;
      const double distance = std::hypot(dx, dy);
      if (context.pair_map[k] != -1 || distance == 0.0) {
        continue;
      }
      for (const double multiple : context.config.nudge_depth_multiples) {
        const double step = multiple * witness.overlap_depth / distance;
        out.emplace_back(
            TranslateMove{{k, k}, {dx * step, dy * step}, multiple, TranslateSource::nudge});
      }
    }
  }
}

void apply_move(const Move& move, Coords& coords, const std::vector<int>& pair_map) {
  if (const auto* rotate = std::get_if<RotateMove>(&move)) {
    rotate_range(coords, rotate->range, rotate->pivot, rotate->degrees * deg_to_rad);
  } else if (const auto* translate = std::get_if<TranslateMove>(&move)) {
    translate_range(coords, translate->range, translate->offset);
  } else {
    const auto& inflate = std::get<InflateMove>(move);
    inflate_loop(coords, *inflate.loop, pair_map, inflate.factor);
  }
}

std::string move_label(const Move& move) {
  if (const auto* rotate = std::get_if<RotateMove>(&move)) {
    return format_label("rotate %d-%d by %gdeg", rotate->range, rotate->degrees);
  }
  if (const auto* translate = std::get_if<TranslateMove>(&move)) {
    static constexpr std::array<const char*, 3> formats{
        "translate %d-%d by %gr", "exterior %d-%d by %gstep", "nudge %d-%d by %gdepth"};
    return format_label(formats[static_cast<std::size_t>(translate->source)], translate->range,
                        translate->fraction);
  }
  const auto& inflate = std::get<InflateMove>(move);
  const std::optional<st::Pair>& closing = inflate.loop->closing_pair;
  if (!closing) {
    std::array<char, 64> buffer{};
    std::snprintf(buffer.data(), buffer.size(), "inflate exterior by %g", inflate.factor);
    return buffer.data();
  }
  return format_label("inflate %d-%d by %g", {closing->first, closing->second}, inflate.factor);
}

/*===========================================================================
 *  Entry point
 *==========================================================================*/

PostPassResult remove_overlaps(const Coords& coords, const std::vector<int>& pair_map,
                               const PostPassConfig& config) {
  PostPassResult result;
  result.coords = coords;
  if (coords.x.empty()) {
    return result;  // `_degenerate_report`: the checker rejects length 0
  }
  overlap::OverlapTracker tracker(coords.x, coords.y, pair_map, config.params);
  result.overlaps_before = tracker.report().num_overlaps();
  result.overlaps_after = result.overlaps_before;
  if (coords.x.size() < 2 || tracker.report().passed()) {
    return result;
  }

  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const SearchContext context{tree, pair_map, config};
  MoveSearch search{context, deadline_of(config), std::move(tracker), {}, {}};
  while (!search.tracker.report().passed() && result.moves_applied < config.max_moves) {
    const std::vector<Witness> witnesses = sorted_like_python(search.tracker.report().witnesses);
    std::optional<std::string> applied =
        search.try_witnesses(witnesses, result.coords, candidate_moves);
    if (!applied && !config.nudge_depth_multiples.empty()) {
      applied = search.try_witnesses(witnesses, result.coords, nudge_moves);
    }
    if (!applied) {
      break;
    }
    std::swap(result.coords, search.trial);
    search.tracker =
        overlap::OverlapTracker(result.coords.x, result.coords.y, pair_map, config.params);
    result.trace.push_back(std::move(*applied));
    ++result.moves_applied;
  }
  result.overlaps_after = search.tracker.report().num_overlaps();
  return result;
}

}  // namespace rna_layout::postpass
