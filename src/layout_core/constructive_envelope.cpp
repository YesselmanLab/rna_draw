/**
 * @file constructive_envelope.cpp
 * @brief Implements `constructive_envelope.hpp`, following
 *        `rna_draw/layout/constructive/envelope.py` operation for operation.
 */

#include "rna_layout/constructive_envelope.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace rna_layout::constructive {

namespace st = structure_tree;

namespace {

/// `_UNPAIRED_MARGIN` / `_STEM_RUNG_MARGIN`: clear float noise and a stem
/// rung's disk offset from its anchor.
constexpr double unpaired_margin = 0.5;
constexpr double stem_rung_margin = 9.0;

/// `_RADIUS_STEP` / `_RADIUS_SEARCH_SLACK` of the loop packers.
constexpr double radius_step = 1.0;
constexpr double radius_search_slack = 1.0;

/// `_DEGREE2_CHAIN_LENGTH_FLOOR`: pin a degree-2 loop's dominant child only
/// in runs at least this long (measured on the hard set: clean structures
/// top out at 5, the smallest exponential-blowup reject reaches 6).
constexpr int degree2_chain_length_floor = 6;

/// A pure stacked-pair continuation (`collapse_stem` walks through it).
bool is_stack_continuation(const st::Loop& loop) {
  return loop.children.size() == 1 && loop.members.size() == 3;
}

/// The interior members `loop.members[1:-1]`.
std::vector<int> interior_members(const st::Loop& loop) {
  if (loop.members.size() < 2) {
    return {};
  }
  return {loop.members.begin() + 1, loop.members.end() - 1};
}

/// Index of @p member in @p interior (Python's `list.index`).
int index_in(const std::vector<int>& interior, int member) {
  const auto found = std::find(interior.begin(), interior.end(), member);
  if (found == interior.end()) {
    throw std::invalid_argument("member is not in the loop interior");
  }
  return static_cast<int>(found - interior.begin());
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

template <typename Value>
const Value& cached_or_throw(const std::vector<std::optional<Value>>& cache, st::Pair pair,
                             const char* what) {
  const auto& entry = cache.at(pair.first);
  if (!entry) {
    throw std::out_of_range(std::string(what) + " was never computed for (" +
                            std::to_string(pair.first) + ", " + std::to_string(pair.second) + ")");
  }
  return *entry;
}

}  // namespace

double stem_rung_half_width(const DrawSpacing& spacing, double margin_scale) {
  return spacing.pair_space / 2.0 + spacing.node_r + stem_rung_margin * margin_scale;
}

double unpaired_half_width(const DrawSpacing& spacing, double margin_scale) {
  return spacing.node_r + unpaired_margin * margin_scale;
}

std::pair<int, int> bulge_split(const st::Loop& loop, const st::Branch& child) {
  const std::vector<int> interior = interior_members(loop);
  const int index = index_in(interior, child.start);
  return {index, static_cast<int>(interior.size()) - index - 1};
}

/*===========================================================================
 *  Construction: fill every cache bottom-up
 *==========================================================================*/

Envelope::Envelope(const st::StructureTree& tree, const DrawSpacing& spacing, double margin_scale)
    : tree_(&tree), spacing_(spacing), margin_scale_(margin_scale) {
  const std::size_t n = tree.enclosing_pairs.size();
  branch_reach_.resize(n);
  lateral_reach_.resize(n);
  loop_packing_.resize(n);
  degree2_pinned_.resize(n);
  degree2_chain_length_.resize(n);

  // `tree.loops` is post-order (children close before parents), so every
  // memoized call below finds the deeper loops it needs already cached.
  for (const st::Loop& loop : tree.loops) {
    if (loop.closing_pair) {
      degree2_chain_length(loop);
    }
  }
  for (const st::Loop& loop : tree.loops) {
    if (loop.closing_pair && is_stack_continuation(loop)) {
      continue;  // Python never asks for the reach of a pair inside a stem
    }
    for (const st::Branch& child : loop.children) {
      compute_branch_reach(child.closing_pair);
    }
    for (const st::Branch& child : loop.children) {
      compute_lateral_reach(child.closing_pair);
    }
  }
}

/*===========================================================================
 *  Lookups
 *==========================================================================*/

double Envelope::branch_reach(st::Pair closing_pair) const {
  return cached_or_throw(branch_reach_, closing_pair, "branch_reach");
}

double Envelope::lateral_reach(st::Pair closing_pair) const {
  return cached_or_throw(lateral_reach_, closing_pair, "lateral_reach");
}

const LoopPacking* Envelope::loop_packing(st::Pair closing_pair) const {
  const auto& entry = loop_packing_.at(closing_pair.first);
  return entry ? &*entry : nullptr;
}

bool Envelope::degree2_pinned(st::Pair closing_pair) const {
  return degree2_pinned_.at(closing_pair.first).value_or(false);
}

bool Envelope::has_branch_reach(st::Pair closing_pair) const {
  return branch_reach_.at(closing_pair.first).has_value();
}

bool Envelope::has_degree2_entry(st::Pair closing_pair) const {
  return degree2_pinned_.at(closing_pair.first).has_value();
}

/*===========================================================================
 *  branch_reach
 *==========================================================================*/

double Envelope::compute_branch_reach(st::Pair closing_pair) {
  std::optional<double>& cached = branch_reach_[closing_pair.first];
  if (cached) {
    return *cached;
  }
  const auto [depth, loop] = st::collapse_stem(*tree_, closing_pair);
  const double reach = loop->children.size() == 1 ? bulge_branch_reach(*loop, depth)
                                                  : loop_branch_reach(*loop, depth);
  branch_reach_[closing_pair.first] = reach;
  return reach;
}

/// `_loop_branch_reach`: a multiloop or hairpin on its packing circle.
double Envelope::loop_branch_reach(const st::Loop& loop, int depth) {
  const LoopPacking& packing = compute_loop_packing(loop);
  const double radius = packing.radius;  // `packing` may move when children compute
  double child_reach = 0.0;
  bool first = true;
  for (const st::Branch& child : loop.children) {
    const double reach = compute_branch_reach(child.closing_pair);
    if (first || reach > child_reach) {
      child_reach = reach;
      first = false;
    }
  }
  return static_cast<double>(depth - 1) * spacing_.primary_space + spacing_.pair_space / 2.0 +
         2.0 * radius + child_reach + rho_margin * margin_scale_;
}

/// `_bulge_branch_reach`: the straight-continuation (linear) bound.
double Envelope::bulge_branch_reach(const st::Loop& loop, int depth) {
  const st::Branch& child = loop.children[0];
  const auto [n_before, n_after] = bulge_split(loop, child);
  const BulgePacking packing = pack_bulge_linear(n_before, n_after);
  const double child_reach = compute_branch_reach(child.closing_pair);
  return static_cast<double>(depth - 1) * spacing_.primary_space + spacing_.pair_space / 2.0 +
         static_cast<double>(packing.steps) * spacing_.primary_space + spacing_.pair_space / 2.0 +
         child_reach + rho_margin * margin_scale_;
}

/*===========================================================================
 *  lateral_reach
 *==========================================================================*/

double Envelope::compute_lateral_reach(st::Pair closing_pair) {
  std::optional<double>& cached = lateral_reach_[closing_pair.first];
  if (cached) {
    return *cached;
  }
  const st::Loop& loop = *st::collapse_stem(*tree_, closing_pair).second;
  double result = 0.0;
  if (loop.children.size() == 1) {
    // `_bulge_lateral_reach`: a straight rail, widened only by the child.
    const double rail_half_width = stem_rung_half_width(spacing_, margin_scale_);
    result = std::max(rail_half_width, compute_lateral_reach(loop.children[0].closing_pair));
  } else if (loop.children.size() == 2) {
    result = degree2_lateral_reach(closing_pair, loop);
  } else {
    result = compute_branch_reach(closing_pair);
  }
  lateral_reach_[closing_pair.first] = result;
  return result;
}

/// `_degree2_lateral_reach`: sound only if the dominant child was pinned.
double Envelope::degree2_lateral_reach(st::Pair closing_pair, const st::Loop& loop) {
  const double radius = compute_loop_packing(loop).radius;
  if (!degree2_pinned(*loop.closing_pair)) {
    return compute_branch_reach(closing_pair);
  }
  const auto [dom, side] = dominant_and_side(loop);
  const double dom_lateral = compute_lateral_reach(dom.closing_pair);
  const double side_reach = compute_branch_reach(side.closing_pair);
  return std::max(dom_lateral, radius + side_reach + rho_margin * margin_scale_);
}

/// `_dominant_and_side`: the larger-reach child first (ties: the first child).
std::pair<st::Branch, st::Branch> Envelope::dominant_and_side(const st::Loop& loop) {
  const st::Branch& first = loop.children[0];
  const st::Branch& second = loop.children[1];
  const double first_reach = compute_branch_reach(first.closing_pair);
  const double second_reach = compute_branch_reach(second.closing_pair);
  if (first_reach >= second_reach) {
    return {first, second};
  }
  return {second, first};
}

/*===========================================================================
 *  loop_packing
 *==========================================================================*/

const LoopPacking& Envelope::compute_loop_packing(const st::Loop& loop) {
  if (!loop.closing_pair) {
    throw std::invalid_argument(
        "loop_packing needs a closing pair; pack the exterior loop separately");
  }
  const int key = loop.closing_pair->first;
  if (!loop_packing_[key]) {
    LoopPacking packing =
        loop.children.size() == 2 ? degree2_packing(loop) : full_circle_packing(loop);
    loop_packing_[key] = std::move(packing);
  }
  return *loop_packing_[key];
}

/// `_full_circle_packing`: every interior slot isotropic.
LoopPacking Envelope::full_circle_packing(const st::Loop& loop) {
  const double reserved = stem_rung_half_width(spacing_, margin_scale_);
  const std::vector<double> slots = loop_slots(loop);
  double radius_floor = std::max(reserved, spacing_.node_r);
  for (const double slot : slots) {
    radius_floor = std::max(radius_floor, slot);
  }
  return pack_loop_angles(slots, reserved,
                          RadiusSearch{radius_floor + radius_search_slack, radius_step});
}

/// `_two_seam_packing`: the dominant child pinned collinear at `pi`.
LoopPacking Envelope::two_seam_packing(const st::Loop& loop, const st::Branch& dom) {
  TwoSeamSlots slots;
  slots.reserved_half_width = stem_rung_half_width(spacing_, margin_scale_);
  const std::vector<double> all_slots = loop_slots(loop);
  const int dom_index = index_in(interior_members(loop), dom.start);
  slots.before.assign(all_slots.begin(), all_slots.begin() + dom_index);
  slots.after.assign(all_slots.begin() + dom_index + 1, all_slots.end());
  slots.dom_half_width = compute_lateral_reach(dom.closing_pair);
  double radius_floor =
      std::max({slots.reserved_half_width, spacing_.node_r, slots.dom_half_width});
  for (const double slot : slots.before) {
    radius_floor = std::max(radius_floor, slot);
  }
  for (const double slot : slots.after) {
    radius_floor = std::max(radius_floor, slot);
  }
  return pack_two_seam_angles(slots, RadiusSearch{radius_floor + radius_search_slack, radius_step});
}

/// `_degree2_packing`: pin only in a long enough run, and only if pinning
/// does not enlarge the loop.
LoopPacking Envelope::degree2_packing(const st::Loop& loop) {
  const int key = loop.closing_pair->first;
  LoopPacking full_packing = full_circle_packing(loop);
  if (degree2_chain_length(degree2_run_top(loop)) < degree2_chain_length_floor) {
    degree2_pinned_[key] = false;
    return full_packing;
  }
  const st::Branch dom = dominant_and_side(loop).first;
  LoopPacking pinned_packing = two_seam_packing(loop, dom);
  const bool pinned = pinned_packing.radius <= full_packing.radius;
  degree2_pinned_[key] = pinned;
  return pinned ? pinned_packing : full_packing;
}

/// `_loop_slots`: each interior member's chord half width.
std::vector<double> Envelope::loop_slots(const st::Loop& loop) {
  std::vector<double> slots;
  for (const int member : interior_members(loop)) {
    const st::Branch* branch = child_starting_at(loop, member);
    slots.push_back(branch == nullptr ? unpaired_half_width(spacing_, margin_scale_)
                                      : compute_branch_reach(branch->closing_pair));
  }
  return slots;
}

/*===========================================================================
 *  Degree-2 runs (purely topological)
 *==========================================================================*/

/// `_degree2_chain_length`: the longest degree-2 run from @p loop down; a
/// bulge continues a run, a hairpin or 3+-way junction ends it.
int Envelope::degree2_chain_length(const st::Loop& loop) {
  if (!loop.closing_pair) {
    return 0;
  }
  std::optional<int>& cached = degree2_chain_length_[loop.closing_pair->first];
  if (cached) {
    return *cached;
  }
  int result = 0;
  if (loop.children.size() == 1) {
    result = degree2_chain_length(*st::collapse_stem(*tree_, loop.children[0].closing_pair).second);
  } else if (loop.children.size() == 2) {
    int longest = 0;
    for (const st::Branch& child : loop.children) {
      longest = std::max(
          longest, degree2_chain_length(*st::collapse_stem(*tree_, child.closing_pair).second));
    }
    result = 1 + longest;
  }
  degree2_chain_length_[loop.closing_pair->first] = result;
  return result;
}

/// `_degree2_run_top`: walk up while the parent loop has 1 or 2 children
/// (Python's tail recursion, as a loop).
const st::Loop& Envelope::degree2_run_top(const st::Loop& loop) const {
  const st::Loop* current = &loop;
  while (current->closing_pair) {
    const std::vector<st::Pair>& stack = tree_->enclosing_pairs[current->closing_pair->first];
    if (stack.size() < 2) {
      break;
    }
    const st::Loop& parent = tree_->loop_for(stack[stack.size() - 2]);
    if (parent.children.size() != 1 && parent.children.size() != 2) {
      break;
    }
    current = &parent;
  }
  return *current;
}

}  // namespace rna_layout::constructive
