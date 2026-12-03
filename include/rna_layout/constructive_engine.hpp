#pragma once

/**
 * @file constructive_engine.hpp
 * @brief The constructive layout engine: overlap-free by construction, the
 *        pipeline's tier 2. Port of
 *        `rna_draw/layout/constructive/engine.py::ConstructiveEngine`.
 *
 * Each top-level branch is placed straight down from the exterior line
 * (`pack_line_positions` spaced by subtree reach), each stem as a rigid
 * ladder, each loop on its envelope packing circle, each bulge on straight
 * rails. The result is checker-verified at every margin scale of the
 * re-inflation schedule; the first clean one is shrunk (area-min rotation,
 * then compaction, against compaction alone, smaller box wins), rescaled
 * to the median backbone step and returned. It never returns a dirty
 * layout: it throws `EngineError` instead.
 *
 * Recursion is bounded by construction, which replaces Python's
 * `_ensure_recursion_headroom` (Python recurses one frame per nesting level
 * and raises `sys.setrecursionlimit`): the envelope fills its caches
 * bottom-up in post-order, placement walks an explicit work stack, and the
 * compaction and area-min passes walk their post-orders with explicit
 * stacks. The C++ call depth is therefore constant in the structure's
 * nesting depth, so a 4,000-nt chain cannot overflow the native stack or
 * WASM's 64 KB default. Python's `RecursionError` branch has no analogue.
 */

#include <array>
#include <string>
#include <vector>

#include "rna_layout/constructive_area_min.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::constructive {

/// `_MAX_NUCLEOTIDES`: longer structures go to a faster fallback.
inline constexpr int max_nucleotides = 4000;
/// `_MAX_REACH`: sanity cap on an exterior branch's envelope reach.
inline constexpr double max_reach = 5e6;
/// `_MARGIN_SCALES`: the re-inflation schedule of the build attempts.
inline constexpr std::array<double, 5> margin_scales{1.0, 1.5, 2.0, 3.0, 5.0};

/// Wall-clock budgets of the two shrink passes; `<= 0` = unbounded and
/// deterministic (the parity tests). Defaults are Python's.
struct ConstructiveBudgets {
  double compaction_s = compaction_time_budget_s;
  double area_min_s = area_min_time_budget_s;
};

/// The first clean placement of the margin schedule (`_build_verified`).
struct SoundLayout {
  Envelope envelope;  ///< The envelope it was placed with.
  Coords coords;      ///< Unscaled placement, checker-clean.
};

/// Every intermediate of `_compact_or_keep` (parity dumps only).
struct ShrinkTrace {
  std::vector<PassStep> area_min;            ///< `rotate_branches` candidates applied.
  std::vector<PassStep> rotated_compaction;  ///< `compact_layout` after the rotation.
  std::vector<PassStep> plain_compaction;    ///< `compact_layout` from the sound layout.
  Coords rotated;            ///< `rotate_branches` output (before `_keep_if_clean`).
  Coords rotated_compacted;  ///< `_rotate_then_compact` result.
  Coords plain_compacted;    ///< `_compact_only` result.
};

/**
 * Place @p tree at each margin scale until the checker passes. Mirrors
 * `_build_verified`.
 *
 * @param tree      Structure tree of @p structure; must outlive the result.
 * @param pair_map  Partner per nucleotide.
 * @param structure Dot-bracket, quoted in error messages.
 * @param spacing   Distances the drawing is built with.
 * @throws EngineError On the reach cap, a packer giving up, a degenerate
 *     loop, or a dirty layout at every margin scale.
 */
[[nodiscard]] SoundLayout build_verified(const structure_tree::StructureTree& tree,
                                         const std::vector<int>& pair_map,
                                         const std::string& structure,
                                         const DrawSpacing& spacing = {});

/**
 * Shrink a sound layout: rotate-then-compact against compact-only, the
 * smaller rescaled bounding box wins (ties: rotate-then-compact). Mirrors
 * `_compact_or_keep`.
 *
 * @param trace Optional sink for every intermediate.
 */
[[nodiscard]] Coords compact_or_keep(const SoundLayout& sound, const std::vector<int>& pair_map,
                                     const ConstructiveBudgets& budgets,
                                     ShrinkTrace* trace = nullptr);

/**
 * `ConstructiveEngine().layout(structure)`: a clean layout at the median
 * backbone step `PRIMARY_SPACE` (unscaled if rescaling would make it dirty).
 *
 * @return Empty for `""`, all zeros below 2 nucleotides.
 * @throws EngineError Over 4,000 nt, on a pseudoknot, and wherever
 *     `build_verified` throws; never returns a dirty layout.
 */
[[nodiscard]] Coords layout(const std::string& structure, const ConstructiveBudgets& budgets = {},
                            double helix_width = 1.0);

}  // namespace rna_layout::constructive
