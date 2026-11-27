/**
 * @file constructive_area_min.cpp
 * @brief Implements `constructive_area_min.hpp`, following
 *        `rna_draw/layout/constructive/area_min.py` operation for operation.
 */

#include "rna_layout/constructive_area_min.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "rna_layout/geometry.hpp"
#include "rna_layout/overlap_check.hpp"

namespace rna_layout::constructive {

namespace st = structure_tree;

namespace {

/// `_ROTATION_SWEEP`: candidate rotations `2 pi k / 6`, `k = 1..5`.
constexpr int rotation_sweep = 6;
/// `_AREA_EPS`: a candidate must beat the current area by more than this.
constexpr double area_eps = 1e-9;

constexpr double inf = std::numeric_limits<double>::infinity();

/// `Extent`: `(minx, maxx, miny, maxy)`.
struct Extent {
  double minx = inf;
  double maxx = -inf;
  double miny = inf;
  double maxy = -inf;
};

/// `_AreaMinState`.
struct PassState {
  Coords coords;
  const std::vector<int>* pair_map = nullptr;  ///< Non-owning.
  const Envelope* envelope = nullptr;          ///< Non-owning.
  Deadline deadline;
  std::vector<PassStep>* trace = nullptr;
};

/// A branch being rotated: its range, pivot and current axis.
struct BranchFrame {
  int lo;
  int hi;
  int j_b;
  Vec2 pivot;
  Vec2 old_dir;
};

/// `_outside_extent`: the box of every nucleotide outside `[lo, hi]`.
Extent outside_extent(const Coords& coords, int lo, int hi) {
  const int n = static_cast<int>(coords.x.size());
  if (lo == 0 && hi == n - 1) {
    return {};
  }
  Extent extent;
  bool first = true;
  for (int k = 0; k < n; ++k) {
    if (k >= lo && k <= hi) {
      continue;
    }
    if (first) {
      extent = {coords.x[k], coords.x[k], coords.y[k], coords.y[k]};
      first = false;
      continue;
    }
    // Python's min()/max() over a list keep the first extreme; values tie exactly.
    extent.minx = std::min(extent.minx, coords.x[k]);
    extent.maxx = std::max(extent.maxx, coords.x[k]);
    extent.miny = std::min(extent.miny, coords.y[k]);
    extent.maxy = std::max(extent.maxy, coords.y[k]);
  }
  return extent;
}

/// `_subtree_extent_at`: the box of `[lo, hi]` rotated about the pivot.
Extent subtree_extent_at(const Coords& coords, const BranchFrame& frame, Vec2 new_dir) {
  const Vec2 old_dir = frame.old_dir;
  const double cos_t = old_dir.x * new_dir.x + old_dir.y * new_dir.y;
  const double sin_t = old_dir.x * new_dir.y - old_dir.y * new_dir.x;
  Extent extent;
  for (int k = frame.lo; k <= frame.hi; ++k) {
    const double rel_x = coords.x[k] - frame.pivot.x;
    const double rel_y = coords.y[k] - frame.pivot.y;
    const double nx = frame.pivot.x + rel_x * cos_t - rel_y * sin_t;
    const double ny = frame.pivot.y + rel_x * sin_t + rel_y * cos_t;
    extent.minx = std::min(extent.minx, nx);
    extent.maxx = std::max(extent.maxx, nx);
    extent.miny = std::min(extent.miny, ny);
    extent.maxy = std::max(extent.maxy, ny);
  }
  return extent;
}

/// `_combine_extent` then `_extent_area`.
double combined_area(const Extent& a, const Extent& b) {
  const double minx = std::min(a.minx, b.minx);
  const double maxx = std::max(a.maxx, b.maxx);
  const double miny = std::min(a.miny, b.miny);
  const double maxy = std::max(a.maxy, b.maxy);
  return std::max(maxx - minx, 1e-9) * std::max(maxy - miny, 1e-9);
}

/// `_farthest_point_dir`: unit direction to the subtree point farthest from
/// the pivot (first on ties), or `nullopt` if every point is the pivot.
std::optional<Vec2> farthest_point_dir(const Coords& coords, const BranchFrame& frame) {
  double best_d2 = 0.0;
  std::optional<Vec2> best;
  for (int k = frame.lo; k <= frame.hi; ++k) {
    const double dx = coords.x[k] - frame.pivot.x;
    const double dy = coords.y[k] - frame.pivot.y;
    const double d2 = dx * dx + dy * dy;
    if (d2 > best_d2) {
      best_d2 = d2;
      best = Vec2{dx, dy};
    }
  }
  if (!best) {
    return std::nullopt;
  }
  const double length = std::sqrt(best_d2);
  return Vec2{best->x / length, best->y / length};
}

/// `_candidate_axis_dirs`: the rotation sweep, then toward/away from the farthest point.
std::vector<Vec2> candidate_axis_dirs(const Coords& coords, const BranchFrame& frame) {
  std::vector<Vec2> dirs;
  for (int k = 1; k < rotation_sweep; ++k) {
    dirs.push_back(rotate(frame.old_dir, 2.0 * geom::kPi * k / rotation_sweep));
  }
  if (const std::optional<Vec2> far_dir = farthest_point_dir(coords, frame)) {
    dirs.push_back(*far_dir);
    dirs.push_back({-far_dir->x, -far_dir->y});
  }
  return dirs;
}

/// `_capsule_clear`: backbone capsule @p k touches nothing it should not.
bool capsule_clear(const PassState& state, int k) {
  const overlap::OverlapParams params{};
  const std::vector<overlap::Primitive> primitives =
      overlap::build_primitives(state.coords.x, state.coords.y, *state.pair_map, params);
  const std::size_t target_index = state.coords.x.size() + static_cast<std::size_t>(k);
  const overlap::Primitive& target = primitives[target_index];
  for (std::size_t index = 0; index < primitives.size(); ++index) {
    if (index == target_index || overlap::is_excluded(target, primitives[index], *state.pair_map)) {
      continue;
    }
    if (overlap::test_pair(target, primitives[index], params.tol)) {
      return false;
    }
  }
  return true;
}

/// `_boundary_capsules_clear`: the capsules into and out of the branch.
bool boundary_capsules_clear(const PassState& state, const BranchFrame& frame) {
  const int n = static_cast<int>(state.coords.x.size());
  const bool incoming_clear = frame.lo == 0 || capsule_clear(state, frame.lo - 1);
  const bool departing_clear = frame.j_b + 1 >= n || capsule_clear(state, frame.j_b);
  return incoming_clear && departing_clear;
}

/// `_apply_and_verify_rotation`: rotate in place; undo unless the boundary is clear.
bool apply_and_verify_rotation(PassState& state, const BranchFrame& frame, Vec2 new_dir) {
  const Coords saved = {{state.coords.x.begin() + frame.lo, state.coords.x.begin() + frame.hi + 1},
                        {state.coords.y.begin() + frame.lo, state.coords.y.begin() + frame.hi + 1}};
  rigid_transform_range(state.coords, {frame.lo, frame.hi},
                        RigidMove{frame.pivot, frame.old_dir, frame.pivot, new_dir});
  if (boundary_capsules_clear(state, frame)) {
    return true;
  }
  std::copy(saved.x.begin(), saved.x.end(), state.coords.x.begin() + frame.lo);
  std::copy(saved.y.begin(), saved.y.end(), state.coords.y.begin() + frame.lo);
  return false;
}

/// `_try_rotate_branch`: candidates best-area first; stop at the first
/// kept rotation or the first one that no longer beats the current area.
void try_rotate_branch(PassState& state, const st::Branch& branch) {
  if (state.deadline.hit()) {
    return;
  }
  const auto [i_b, j_b] = branch.closing_pair;
  const Vec2 pivot{state.coords.x[i_b], state.coords.y[i_b]};
  const Vec2 old_dir = axis_dir_from_rung(pivot, {state.coords.x[j_b], state.coords.y[j_b]},
                                          state.envelope->spacing().pair_space);
  const BranchFrame frame{branch.start, branch.end, j_b, pivot, old_dir};
  const Extent outside = outside_extent(state.coords, frame.lo, frame.hi);
  BranchFrame identity = frame;  // `_subtree_extent`: the identity rotation (1, 0) -> (1, 0)
  identity.old_dir = {1.0, 0.0};
  const double current_area =
      combined_area(outside, subtree_extent_at(state.coords, identity, {1.0, 0.0}));
  const std::vector<Vec2> candidates = candidate_axis_dirs(state.coords, frame);
  std::vector<std::pair<double, Vec2>> ranked;
  ranked.reserve(candidates.size());
  for (const Vec2 dir : candidates) {
    ranked.emplace_back(combined_area(outside, subtree_extent_at(state.coords, frame, dir)), dir);
  }
  std::stable_sort(ranked.begin(), ranked.end(),
                   [](const auto& a, const auto& b) { return a.first < b.first; });
  for (const auto& [area, new_dir] : ranked) {
    if (state.deadline.hit() || area >= current_area - area_eps) {
      return;
    }
    const bool kept = apply_and_verify_rotation(state, frame, new_dir);
    if (state.trace != nullptr) {
      state.trace->push_back({frame.lo, area, kept});
    }
    if (kept) {
      return;
    }
  }
}

/// `_loop_allows_rotation`: the exterior, 3+-way junctions, unpinned degree-2 loops.
bool loop_allows_rotation(const Envelope& envelope, const st::Loop& loop) {
  if (!loop.closing_pair) {
    return true;
  }
  const std::size_t nch = loop.children.size();
  if (nch == 1) {
    return false;
  }
  if (nch == 2) {
    return !envelope.degree2_pinned(*loop.closing_pair);
  }
  return true;
}

}  // namespace

Coords rotate_branches(const Coords& coords, const std::vector<int>& pair_map,
                       const Envelope& envelope, const PassOptions& options) {
  struct Frame {
    const st::Loop* loop;
    std::size_t next_child;
  };
  PassState state{coords, &pair_map, &envelope, Deadline(options.time_budget_s), options.trace};
  const st::StructureTree& tree = envelope.tree();
  std::vector<Frame> stack{{&tree.exterior(), 0}};
  while (!stack.empty()) {
    Frame& top = stack.back();
    if (top.next_child < top.loop->children.size()) {
      const st::Branch& child = top.loop->children[top.next_child++];
      if (state.deadline.hit()) {
        break;  // every later check hits too: Python changes nothing more
      }
      stack.push_back({st::collapse_stem(tree, child.closing_pair).second, 0});
      continue;
    }
    const st::Loop& loop = *top.loop;
    stack.pop_back();
    if (loop_allows_rotation(envelope, loop)) {
      for (const st::Branch& child : loop.children) {
        try_rotate_branch(state, child);
      }
    }
  }
  return std::move(state.coords);
}

}  // namespace rna_layout::constructive
