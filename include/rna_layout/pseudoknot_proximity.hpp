#pragma once

/**
 * @file pseudoknot_proximity.hpp
 * @brief Reflect whole nested subtrees to bring crossing partners closer
 *        before placement. Port of `rna_draw/layout/pseudoknot/proximity.py`.
 *
 * A pure coordinate transform: each candidate is a lowest-common-ancestor
 * branch separating a crossing pair, reflected about its attachment rung;
 * a flip is adopted only if the whole layout stays checker-clean and the
 * summed crossing-pair distance strictly drops. Python measured it as a
 * no-op on the 200-structure corpus (every such flip is checker-rejected).
 */

#include <optional>
#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pseudoknot_parsing.hpp"
#include "rna_layout/structure_tree.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::pseudoknot {

/// A reflection line: a point on it and its unit direction.
struct ReflectionFrame {
  Vec2 pivot;
  Vec2 axis_dir;
};

/**
 * Summed distance between the partners of every crossing pair (the
 * objective). Mirrors `crossing_endpoint_distance` (CPython `math.hypot`).
 */
[[nodiscard]] double crossing_endpoint_distance(const Coords& coords,
                                                const std::vector<Stem>& crossing_stems);

/**
 * The branch's attachment pivot (`branch.start`) and outward axis (the unit
 * rung `start -> end` rotated -90 degrees). Mirrors `_branch_frame`.
 *
 * @return `nullopt` for a zero-length rung.
 */
[[nodiscard]] std::optional<ReflectionFrame> branch_frame(const Coords& coords,
                                                          const structure_tree::Branch& branch);

/// Reflect `[lo, hi]` across @p frame's line in place. Mirrors `_reflect_range`.
void reflect_range(Coords& coords, std::pair<int, int> range, const ReflectionFrame& frame);

/// What `best_improving_flip` scores flips against.
struct FlipProblem {
  const std::vector<int>* base_pair_map = nullptr;
  const std::vector<Stem>* crossing_stems = nullptr;
  overlap::OverlapParams params;
};

/// A strictly improving, checker-clean flip.
struct ImprovingFlip {
  Coords coords;
  double objective = 0.0;
};

/**
 * The best single flip that lowers @p base_objective and stays clean.
 * Mirrors `_best_improving_flip` (degenerate frames are skipped).
 */
[[nodiscard]] std::optional<ImprovingFlip> best_improving_flip(
    const Coords& coords, const std::vector<structure_tree::Branch>& candidates,
    const FlipProblem& problem, double base_objective);

/**
 * Greedily reflect nested subtrees to shorten crossing pairs. Mirrors
 * `bias_crossing_proximity`: unchanged unless @p coords is clean and some
 * flip is clean and strictly improving; never worse, never unclean.
 *
 * @param base_pair_map The nested layout's pairs (well nested).
 */
[[nodiscard]] Coords bias_crossing_proximity(const Coords& coords,
                                             const std::vector<int>& base_pair_map,
                                             const std::vector<Stem>& crossing_stems,
                                             const overlap::OverlapParams& params);

}  // namespace rna_layout::pseudoknot
