/**
 * @file constructive_engine.cpp
 * @brief Implements `constructive_engine.hpp`, following
 *        `rna_draw/layout/constructive/engine.py` operation for operation.
 */

#include "rna_layout/constructive_engine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <utility>

#include "rna_layout/geometry.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/pipeline.hpp"

namespace rna_layout::constructive {

namespace st = structure_tree;

namespace {

/// Python's `repr(secstruct)` for a dot-bracket string.
std::string quoted(const std::string& structure) { return "'" + structure + "'"; }

/// Python's `f"{value:.3g}"`.
std::string format_3g(double value) {
  std::array<char, 32> buffer{};
  std::snprintf(buffer.data(), buffer.size(), "%.3g", value);
  return buffer.data();
}

bool is_clean(const Coords& coords, const std::vector<int>& pair_map) {
  return overlap::check_overlaps(coords.x, coords.y, pair_map, overlap::OverlapParams{}).passed();
}

/*---------------------------------------------------------------------------
 *  Placement (_place_exterior and the functions it recurses through)
 *--------------------------------------------------------------------------*/

/// A branch waiting to be placed (one frame of Python's `_place_branch`).
struct BranchTask {
  const st::Branch* branch;
  Vec2 attachment;
  Vec2 axis_dir;
};

/// Placement of one build attempt (`_LayoutState`).
struct Placement {
  const Envelope* envelope;  ///< Non-owning.
  Coords coords;
  std::vector<BranchTask> pending;
};

void set_point(Coords& coords, int k, Vec2 point) {
  coords.x[k] = point.x;
  coords.y[k] = point.y;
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

/// `_radial_dir`: unit direction from the loop centre to a member's anchor.
/// `math.hypot` is CPython's own algorithm: libm `hypot` drifted the
/// 3,000-nt rows by up to 1.4e-8 (`geom::python_hypot`).
Vec2 radial_dir(Vec2 center, Vec2 point) {
  const double dx = point.x - center.x;
  const double dy = point.y - center.y;
  const double length = geom::python_hypot(dx, dy);
  if (length == 0.0) {
    throw EngineError("degenerate loop: a member's anchor coincides with the loop center");
  }
  return {dx / length, dy / length};
}

/// `_place_circular_loop_members`: members on the loop's packing circle.
void place_circular_members(Placement& placement, const st::Loop& loop, const Rung& tips,
                            Vec2 axis_dir) {
  const LoopPacking* packing = placement.envelope->loop_packing(*loop.closing_pair);
  if (packing == nullptr) {
    throw std::logic_error("constructive placement reached a loop the envelope never packed");
  }
  const Vec2 center = midpoint(tips.tip_a, tips.tip_b);
  const Vec2 loop_center{center.x + packing->radius * axis_dir.x,
                         center.y + packing->radius * axis_dir.y};
  const Vec2 zero_dir{-axis_dir.x, -axis_dir.y};
  for (std::size_t m = 1; m + 1 < loop.members.size(); ++m) {
    const int member = loop.members[m];
    const Vec2 anchor =
        loop_member_point(loop_center, zero_dir, packing->radius, packing->angles[m - 1]);
    if (const st::Branch* branch = child_starting_at(loop, member)) {
      placement.pending.push_back({branch, anchor, radial_dir(loop_center, anchor)});
    } else {
      set_point(placement.coords, member, anchor);
    }
  }
}

/// `_place_bulge`: unpaired members on straight rails, the child continuing the axis.
void place_bulge(Placement& placement, const st::Loop& loop, const Rung& tips, Vec2 axis_dir) {
  const st::Branch& child = loop.children[0];
  const auto [n_before, n_after] = bulge_split(loop, child);
  const BulgePlacement geometry = place_bulge_geometry(
      tips, axis_dir, pack_bulge_linear(n_before, n_after), placement.envelope->spacing());
  // interior = members[1:-1]; before = interior[:n_before], after = interior[n_before + 1:].
  for (int k = 0; k < n_before; ++k) {
    set_point(placement.coords, loop.members[1 + k], geometry.near_points[k]);
  }
  for (int k = 0; k < n_after; ++k) {
    set_point(placement.coords, loop.members[n_before + 2 + k], geometry.far_points[k]);
  }
  placement.pending.push_back({&child, geometry.attachment, axis_dir});
}

/// `_place_branch`: the collapsed stem as a ladder, then its loop's members.
void place_branch(Placement& placement, const BranchTask& task) {
  const auto [i, j] = task.branch->closing_pair;
  const auto [depth, loop] = st::collapse_stem(placement.envelope->tree(), {i, j});
  const DrawSpacing& spacing = placement.envelope->spacing();
  const Vec2 base_point =
      stem_base_for_attachment(task.attachment, task.axis_dir, spacing.pair_space);
  const StemLadder ladder = place_stem(depth, base_point, task.axis_dir, spacing);
  for (int k = 0; k < depth; ++k) {
    set_point(placement.coords, i + k, ladder.strand_a[k]);
    set_point(placement.coords, j - k, ladder.strand_b[k]);
  }
  const Rung tips{ladder.strand_a.back(), ladder.strand_b.back()};
  if (loop->children.size() == 1) {
    place_bulge(placement, *loop, tips, task.axis_dir);
  } else {
    place_circular_members(placement, *loop, tips, task.axis_dir);
  }
}

/// `_check_reach_bounded`.
void check_reach_bounded(const std::vector<double>& extents) {
  double worst = 0.0;
  for (std::size_t k = 0; k < extents.size(); ++k) {
    worst = k == 0 ? extents[k] : std::max(worst, extents[k]);
  }
  if (worst > max_reach) {
    throw EngineError(
        "ConstructiveEngine envelope reach " + format_3g(worst) + " exceeds the " +
        format_3g(max_reach) +
        " sanity cap (likely a giant isotropic (3+-way) junction compounding the envelope "
        "bound -- see _MAX_REACH's docstring); route to a fallback engine instead");
  }
}

/// `_place_exterior`: the exterior line, then every branch (any order:
/// each nucleotide is written exactly once).
Coords place_exterior(const Envelope& envelope, int n) {
  const st::Loop& exterior = envelope.tree().exterior();
  std::vector<double> extents;
  for (const int member : exterior.members) {
    const st::Branch* branch = child_starting_at(exterior, member);
    extents.push_back(branch == nullptr
                          ? unpaired_half_width(envelope.spacing(), envelope.margin_scale())
                          : envelope.branch_reach(branch->closing_pair));
  }
  check_reach_bounded(extents);
  const std::vector<double> positions =
      pack_line_positions(extents, envelope.spacing().primary_space);
  Placement placement{&envelope, {std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)}, {}};
  for (std::size_t m = 0; m < exterior.members.size(); ++m) {
    const Vec2 anchor{positions[m], 0.0};
    if (const st::Branch* branch = child_starting_at(exterior, exterior.members[m])) {
      placement.pending.push_back({branch, anchor, exterior_axis});
    } else {
      set_point(placement.coords, exterior.members[m], anchor);
    }
  }
  while (!placement.pending.empty()) {
    const BranchTask task = placement.pending.back();
    placement.pending.pop_back();
    place_branch(placement, task);
  }
  return std::move(placement.coords);
}

/*---------------------------------------------------------------------------
 *  Shrinking and rescaling
 *--------------------------------------------------------------------------*/

/// `_keep_if_clean`.
const Coords& keep_if_clean(const Coords& candidate, const std::vector<int>& pair_map,
                            const Coords& fallback) {
  return is_clean(candidate, pair_map) ? candidate : fallback;
}

/// `_rescaled_bbox_area`: bounding-box area after rescaling (raw if rescaling throws).
double rescaled_bbox_area(const Coords& candidate) {
  Coords rescaled;
  try {
    rescaled = rescale_coords(candidate, DrawSpacing{}.primary_space);
  } catch (const std::invalid_argument&) {
    rescaled = candidate;
  }
  const auto [min_x, max_x] = std::minmax_element(rescaled.x.begin(), rescaled.x.end());
  const auto [min_y, max_y] = std::minmax_element(rescaled.y.begin(), rescaled.y.end());
  return (*max_x - *min_x) * (*max_y - *min_y);
}

/// `_rescale_or_keep_clean`.
Coords rescale_or_keep_clean(const Coords& coords, const std::vector<int>& pair_map) {
  Coords rescaled = rescale_coords(coords, DrawSpacing{}.primary_space);
  return is_clean(rescaled, pair_map) ? rescaled : coords;
}

}  // namespace

/*===========================================================================
 *  Public API
 *==========================================================================*/

SoundLayout build_verified(const st::StructureTree& tree, const std::vector<int>& pair_map,
                           const std::string& structure, const DrawSpacing& spacing) {
  const int n = static_cast<int>(pair_map.size());
  int last_overlaps = 0;
  for (const double margin_scale : margin_scales) {
    try {
      Envelope envelope(tree, spacing, margin_scale);
      Coords coords = place_exterior(envelope, n);
      const overlap::OverlapResult report =
          overlap::check_overlaps(coords.x, coords.y, pair_map, overlap::OverlapParams{});
      if (report.passed()) {
        return {std::move(envelope), std::move(coords)};
      }
      last_overlaps = report.num_overlaps();
    } catch (const PackerNoFit& exc) {
      throw EngineError("ConstructiveEngine's angular packer gave up on " + quoted(structure) +
                        " (" + exc.what() +
                        ") -- refusing to crash; route to a fallback engine instead");
    }
  }
  throw EngineError("ConstructiveEngine produced a dirty layout for " + quoted(structure) +
                    " after " + std::to_string(margin_scales.size()) + " attempt(s) (" +
                    std::to_string(last_overlaps) +
                    " overlaps on the last) -- refusing to return it silently");
}

Coords compact_or_keep(const SoundLayout& sound, const std::vector<int>& pair_map,
                       const ConstructiveBudgets& budgets, ShrinkTrace* trace) {
  const auto sink = [trace](std::vector<PassStep> ShrinkTrace::* member) {
    return trace != nullptr ? &(trace->*member) : nullptr;
  };
  const Envelope& envelope = sound.envelope;
  // `_rotate_then_compact`.
  const Coords rotated = rotate_branches(sound.coords, pair_map, envelope,
                                         {budgets.area_min_s, sink(&ShrinkTrace::area_min)});
  const Coords& rotated_base = keep_if_clean(rotated, pair_map, sound.coords);
  const Coords rotated_compact =
      compact_layout(rotated_base, pair_map, envelope,
                     {budgets.compaction_s, sink(&ShrinkTrace::rotated_compaction)});
  const Coords& rotated_result = keep_if_clean(rotated_compact, pair_map, rotated_base);
  // `_compact_only` from the sound layout.
  const Coords plain_compact =
      compact_layout(sound.coords, pair_map, envelope,
                     {budgets.compaction_s, sink(&ShrinkTrace::plain_compaction)});
  const Coords& plain_result = keep_if_clean(plain_compact, pair_map, sound.coords);
  if (trace != nullptr) {
    trace->rotated = rotated;
    trace->rotated_compacted = rotated_result;
    trace->plain_compacted = plain_result;
  }
  // `_smaller_bbox`.
  return rescaled_bbox_area(rotated_result) <= rescaled_bbox_area(plain_result) ? rotated_result
                                                                                : plain_result;
}

Coords layout(const std::string& structure, const ConstructiveBudgets& budgets,
              double helix_width) {
  const int n = static_cast<int>(structure.size());
  if (n > max_nucleotides) {
    throw EngineError("ConstructiveEngine declines structures over " +
                      std::to_string(max_nucleotides) + " nt (got " + std::to_string(n) +
                      " nt); route to a faster fallback engine instead");
  }
  if (n < 2) {
    return {std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
  }
  if (!is_pseudoknot_free(structure)) {
    throw EngineError("ConstructiveEngine cannot lay out a pseudoknot: " + quoted(structure));
  }
  const std::vector<int> pair_map = make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  DrawSpacing spacing;
  spacing.pair_space *= helix_width;
  const SoundLayout sound = build_verified(tree, pair_map, structure, spacing);
  return rescale_or_keep_clean(compact_or_keep(sound, pair_map, budgets), pair_map);
}

}  // namespace rna_layout::constructive
