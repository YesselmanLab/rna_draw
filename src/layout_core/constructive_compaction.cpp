/**
 * @file constructive_compaction.cpp
 * @brief Implements `constructive_compaction.hpp`, following
 *        `rna_draw/layout/constructive/compaction.py` operation for operation.
 */

#include "rna_layout/constructive_compaction.hpp"

#include <algorithm>
#include <cmath>

#include "rna_layout/overlap_check.hpp"

namespace rna_layout::constructive {

namespace st = structure_tree;

namespace {

/// `_TANGENTIAL_MARGIN`: clearance added to a measured tangential half
/// width (matches the checker's disk-to-capsule margin at node_r 10).
constexpr double tangential_margin = 20.0;

/// `_RADIUS_STEP` / `_RADIUS_SEARCH_SLACK` of the repack.
constexpr double radius_step = 1.0;
constexpr double radius_search_slack = 1.0;

/// `_CompactionState`: the layout being compacted and what judges it.
struct PassState {
  Coords coords;
  const std::vector<int>* pair_map = nullptr;  ///< Non-owning.
  const Envelope* envelope = nullptr;          ///< Non-owning.
  Deadline deadline;
  std::vector<PassStep>* trace = nullptr;
};

Vec2 point_at(const Coords& coords, int k) { return {coords.x[k], coords.y[k]}; }

void record(const PassState& state, int opener, double value, bool accepted) {
  if (state.trace != nullptr) {
    state.trace->push_back({opener, value, accepted});
  }
}

/// A branch's stem axis: the line through `anchor` along `dir`.
struct StemAxis {
  Vec2 anchor;
  Vec2 dir;
};

/// `_tangential_half_width`: the subtree `[lo, hi]`'s largest distance from
/// the stem axis, plus a disk and the margin.
double tangential_half_width(const PassState& state, StemAxis axis, st::Pair range) {
  const Vec2 anchor = axis.anchor;
  const Vec2 perp = rotate90_ccw(axis.dir);
  double max_perp = 0.0;
  for (int k = range.first; k <= range.second; ++k) {
    const double rel_x = state.coords.x[k] - anchor.x;
    const double rel_y = state.coords.y[k] - anchor.y;
    const double proj = std::abs(rel_x * perp.x + rel_y * perp.y);
    if (proj > max_perp) {
      max_perp = proj;
    }
  }
  return max_perp + state.envelope->spacing().node_r +
         tangential_margin * state.envelope->margin_scale();
}

/// `_local_clean`: check @p local (the slice `[lo, lo + size)`) on its own.
bool local_clean(const PassState& state, const Coords& local, int lo) {
  std::vector<int> local_pair_map;
  local_pair_map.reserve(local.x.size());
  for (std::size_t k = 0; k < local.x.size(); ++k) {
    const int partner = (*state.pair_map)[lo + k];
    local_pair_map.push_back(partner != -1 ? partner - lo : -1);
  }
  return overlap::check_overlaps(local.x, local.y, local_pair_map, overlap::OverlapParams{})
      .passed();
}

/// The slice `coords[lo..hi]` as its own layout.
Coords slice_of(const Coords& coords, int lo, int hi) {
  return {{coords.x.begin() + lo, coords.x.begin() + hi + 1},
          {coords.y.begin() + lo, coords.y.begin() + hi + 1}};
}

/// The child of @p loop starting at @p member, or `nullptr`.
const st::Branch* child_starting_at(const st::Loop& loop, int member) {
  for (const st::Branch& child : loop.children) {
    if (child.start == member) {
      return &child;
    }
  }
  return nullptr;
}

Vec2 child_axis(const PassState& state, const st::Branch& child) {
  return axis_dir_from_rung(point_at(state.coords, child.closing_pair.first),
                            point_at(state.coords, child.closing_pair.second),
                            state.envelope->spacing().pair_space);
}

/*---------------------------------------------------------------------------
 *  Multiloops
 *--------------------------------------------------------------------------*/

/// `_RepackPlan`: a loop's new packing and the frame it is laid out in.
struct RepackPlan {
  const st::Loop* loop = nullptr;
  Vec2 center;
  Vec2 axis_dir;
  LoopPacking packing;
};

/// `_multiloop_half_widths`: measured slot widths of the loop's interior.
std::vector<double> multiloop_half_widths(const PassState& state, const st::Loop& loop) {
  std::vector<double> half_widths;
  for (std::size_t m = 1; m + 1 < loop.members.size(); ++m) {
    const st::Branch* child = child_starting_at(loop, loop.members[m]);
    if (child == nullptr) {
      half_widths.push_back(
          unpaired_half_width(state.envelope->spacing(), state.envelope->margin_scale()));
      continue;
    }
    half_widths.push_back(tangential_half_width(
        state, {point_at(state.coords, child->start), child_axis(state, *child)},
        {child->start, child->end}));
  }
  return half_widths;
}

/// `_apply_multiloop_packing`: move members and rigid child subtrees onto
/// the new circle; keep the move only if the loop's subtree stays clean.
void apply_multiloop_packing(PassState& state, const RepackPlan& plan) {
  const auto [lo, hi] = *plan.loop->closing_pair;
  Coords trial = slice_of(state.coords, lo, hi);
  const Vec2 new_center = translate(plan.center, plan.axis_dir, plan.packing.radius);
  const Vec2 zero_dir{-plan.axis_dir.x, -plan.axis_dir.y};
  for (std::size_t m = 1; m + 1 < plan.loop->members.size(); ++m) {
    const int member = plan.loop->members[m];
    const double angle = plan.packing.angles[m - 1];
    const Vec2 new_anchor = loop_member_point(new_center, zero_dir, plan.packing.radius, angle);
    const st::Branch* child = child_starting_at(*plan.loop, member);
    if (child == nullptr) {
      trial.x[member - lo] = new_anchor.x;
      trial.y[member - lo] = new_anchor.y;
      continue;
    }
    const RigidMove move{point_at(state.coords, child->start), child_axis(state, *child),
                         new_anchor, rotate(zero_dir, angle)};
    rigid_transform_range(trial, {child->start - lo, child->end - lo}, move);
  }
  const bool clean = local_clean(state, trial, lo);
  record(state, lo, plan.packing.radius, clean);
  if (clean) {
    std::copy(trial.x.begin(), trial.x.end(), state.coords.x.begin() + lo);
    std::copy(trial.y.begin(), trial.y.end(), state.coords.y.begin() + lo);
  }
}

/// `_compact_multiloop`: repack with measured widths if that shrinks the circle.
void compact_multiloop(PassState& state, const st::Loop& loop) {
  const LoopPacking* old_packing = state.envelope->loop_packing(*loop.closing_pair);
  if (old_packing == nullptr) {
    return;
  }
  const auto [i, j] = *loop.closing_pair;
  const Vec2 tip_a = point_at(state.coords, i);
  const Vec2 tip_b = point_at(state.coords, j);
  const DrawSpacing& spacing = state.envelope->spacing();
  const double reserved = stem_rung_half_width(spacing, state.envelope->margin_scale());
  const std::vector<double> half_widths = multiloop_half_widths(state, loop);
  double radius_floor = std::max(reserved, spacing.node_r);
  for (const double half_width : half_widths) {
    radius_floor = std::max(radius_floor, half_width);
  }
  LoopPacking packing = pack_loop_angles(
      half_widths, reserved, RadiusSearch{radius_floor + radius_search_slack, radius_step});
  if (packing.radius >= old_packing->radius) {
    return;
  }
  const RepackPlan plan{&loop, midpoint(tip_a, tip_b),
                        axis_dir_from_rung(tip_a, tip_b, spacing.pair_space), std::move(packing)};
  apply_multiloop_packing(state, plan);
}

/// Whether `_compact_branch` repacks @p loop: 3+ children, or an unpinned degree-2 loop.
bool repackable(const Envelope& envelope, const st::Loop& loop) {
  const std::size_t nch = loop.children.size();
  const bool pinned = loop.closing_pair && envelope.degree2_pinned(*loop.closing_pair);
  return nch >= 3 || (nch == 2 && !pinned);
}

/// `_compact_branch`, post-order over an explicit stack. Returns `false`
/// once the deadline is hit (every later check would hit too, so the
/// caller stops exactly where Python's unwinding stops changing anything).
bool compact_branch(PassState& state, const st::Branch& branch) {
  struct Frame {
    const st::Loop* loop;
    std::size_t next_child;
  };
  if (state.deadline.hit()) {
    return false;
  }
  const st::StructureTree& tree = state.envelope->tree();
  std::vector<Frame> stack{{st::collapse_stem(tree, branch.closing_pair).second, 0}};
  while (!stack.empty()) {
    Frame& top = stack.back();
    if (top.next_child < top.loop->children.size()) {
      const st::Branch& child = top.loop->children[top.next_child++];
      if (state.deadline.hit()) {
        return false;
      }
      stack.push_back({st::collapse_stem(tree, child.closing_pair).second, 0});
      continue;
    }
    const st::Loop& loop = *top.loop;
    stack.pop_back();
    if (state.deadline.hit()) {
      return false;
    }
    if (repackable(*state.envelope, loop)) {
      compact_multiloop(state, loop);
    }
  }
  return true;
}

/*---------------------------------------------------------------------------
 *  Exterior line
 *--------------------------------------------------------------------------*/

/// `_exterior_extents`: measured half widths along the exterior line.
std::vector<double> exterior_extents(const PassState& state, const st::Loop& exterior) {
  std::vector<double> extents;
  for (const int member : exterior.members) {
    const st::Branch* branch = child_starting_at(exterior, member);
    if (branch == nullptr) {
      extents.push_back(
          unpaired_half_width(state.envelope->spacing(), state.envelope->margin_scale()));
      continue;
    }
    extents.push_back(tangential_half_width(state,
                                            {point_at(state.coords, branch->start), exterior_axis},
                                            {branch->start, branch->end}));
  }
  return extents;
}

/// `_member_span`: the exterior members' x extent.
double member_span(const Coords& coords, const std::vector<int>& members) {
  if (members.empty()) {
    return 0.0;
  }
  double lo = coords.x[members[0]];
  double hi = lo;
  for (const int member : members) {
    lo = std::min(lo, coords.x[member]);
    hi = std::max(hi, coords.x[member]);
  }
  return hi - lo;
}

/// `_apply_exterior_positions`: slide members and rigid branches to the
/// new line positions; keep the move only if the whole layout stays clean.
void apply_exterior_positions(PassState& state, const st::Loop& exterior,
                              const std::vector<double>& positions) {
  Coords trial = state.coords;
  for (std::size_t m = 0; m < exterior.members.size(); ++m) {
    const int member = exterior.members[m];
    const Vec2 new_anchor{positions[m], 0.0};
    const st::Branch* branch = child_starting_at(exterior, member);
    if (branch == nullptr) {
      trial.x[member] = new_anchor.x;
      trial.y[member] = new_anchor.y;
      continue;
    }
    const RigidMove move{point_at(state.coords, branch->start), exterior_axis, new_anchor,
                         exterior_axis};
    rigid_transform_range(trial, {branch->start, branch->end}, move);
  }
  const bool clean = local_clean(state, trial, 0);
  record(state, -1, positions.back() - positions.front(), clean);
  if (clean) {
    state.coords = std::move(trial);
  }
}

/// `_compact_exterior_spacing`.
void compact_exterior_spacing(PassState& state) {
  const st::Loop& exterior = state.envelope->tree().exterior();
  if (exterior.children.empty()) {
    return;
  }
  const std::vector<double> positions = pack_line_positions(
      exterior_extents(state, exterior), state.envelope->spacing().primary_space);
  const double new_span = positions.empty() ? 0.0 : positions.back() - positions.front();
  if (new_span >= member_span(state.coords, exterior.members)) {
    return;
  }
  apply_exterior_positions(state, exterior, positions);
}

}  // namespace

/*===========================================================================
 *  Public helpers
 *==========================================================================*/

Deadline::Deadline(double budget_s) {
  if (budget_s > 0.0) {
    deadline_ = std::chrono::steady_clock::now() +
                std::chrono::duration_cast<std::chrono::steady_clock::duration>(
                    std::chrono::duration<double>(budget_s));
  }
}

bool Deadline::hit() const { return deadline_ && std::chrono::steady_clock::now() > *deadline_; }

Vec2 axis_dir_from_rung(Vec2 tip_a, Vec2 tip_b, double pair_space) {
  const Vec2 perp{(tip_b.x - tip_a.x) / pair_space, (tip_b.y - tip_a.y) / pair_space};
  return {perp.y, -perp.x};
}

void rigid_transform_range(Coords& coords, std::pair<int, int> range, const RigidMove& move) {
  const auto [lo, hi] = range;
  const double cos_t = move.old_dir.x * move.new_dir.x + move.old_dir.y * move.new_dir.y;
  const double sin_t = move.old_dir.x * move.new_dir.y - move.old_dir.y * move.new_dir.x;
  for (int k = lo; k <= hi; ++k) {
    const double rel_x = coords.x[k] - move.old_anchor.x;
    const double rel_y = coords.y[k] - move.old_anchor.y;
    coords.x[k] = move.new_anchor.x + rel_x * cos_t - rel_y * sin_t;
    coords.y[k] = move.new_anchor.y + rel_x * sin_t + rel_y * cos_t;
  }
}

Coords compact_layout(const Coords& coords, const std::vector<int>& pair_map,
                      const Envelope& envelope, const PassOptions& options) {
  PassState state{coords, &pair_map, &envelope, Deadline(options.time_budget_s), options.trace};
  const st::Loop& exterior = envelope.tree().exterior();
  for (const int member : exterior.members) {
    if (state.deadline.hit()) {
      return std::move(state.coords);
    }
    const st::Branch* branch = child_starting_at(exterior, member);
    if (branch != nullptr && !compact_branch(state, *branch)) {
      return std::move(state.coords);
    }
  }
  if (!state.deadline.hit()) {
    compact_exterior_spacing(state);
  }
  return std::move(state.coords);
}

}  // namespace rna_layout::constructive
