#pragma once

/**
 * @file constructive_area_min.hpp
 * @brief Bounding-box-area minimization by rigid branch rotation. Port of
 *        `rna_draw/layout/constructive/area_min.py`.
 *
 * Bottom-up, every branch of a rotatable loop (the exterior, a 3+-way
 * junction, an unpinned degree-2 loop) is tried at a few rigid rotations
 * about its attachment point: a sweep of `2 pi k / 6` plus the directions
 * toward and away from its farthest point, best bounding-box area first.
 * The first candidate that shrinks the whole drawing's box and keeps the two
 * backbone capsules entering and leaving the branch clear is kept. The pass
 * only checks those boundary capsules; the engine re-checks the whole layout
 * and drops the pass's result if it is dirty.
 *
 * Recursion: Python's `_process_loop` recurses one frame per nesting
 * level; this port walks the same post-order with an explicit stack.
 */

#include "rna_layout/constructive_compaction.hpp"

namespace rna_layout::constructive {

/// `AREA_MIN_TIME_BUDGET_S`: wall-clock cap on one area-min pass.
inline constexpr double area_min_time_budget_s = 4.0;

/**
 * Rotate branches to shrink the drawing's bounding box. Mirrors
 * `rotate_branches` with the default `OverlapParams`.
 *
 * @param coords   A clean constructive layout.
 * @param pair_map Partner per nucleotide, `-1` unpaired.
 * @param envelope The envelope the layout was placed with (pinned loops).
 * @param options  Budget and optional trace of every candidate applied.
 * @return The rotated copy (possibly dirty: the caller re-checks it).
 */
[[nodiscard]] Coords rotate_branches(const Coords& coords, const std::vector<int>& pair_map,
                                     const Envelope& envelope, const PassOptions& options);

}  // namespace rna_layout::constructive
