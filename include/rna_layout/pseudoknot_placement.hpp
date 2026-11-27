#pragma once

/**
 * @file pseudoknot_placement.hpp
 * @brief Place each crossing stem as straight in-plane connectors (PK-B) or
 *        routed axis-aligned lines (PK-A), checker-gated. Port of
 *        `rna_draw/layout/pseudoknot/placement.py`.
 *
 * Crossing nucleotides are never moved: a crossing stem only adds
 * connectors between nucleotides the nested layout already placed. Stems
 * go narrowest first; a stem tries PK-B (at most `max_pk_b_length` rungs,
 * checker-clean with its pairs added, clear of committed lines), else each
 * pair, innermost first, takes the first clean route of `routing`'s ladder.
 */

#include <optional>
#include <vector>

#include "rna_layout/constructive_compaction.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pseudoknot_parsing.hpp"
#include "rna_layout/pseudoknot_routing.hpp"
#include "rna_layout/types.hpp"

namespace rna_layout::pseudoknot {

/// `MAX_PK_B_LENGTH`: longer crossing stems always route (corpus p90 length).
inline constexpr int max_pk_b_length = 6;
/// `CHEAP_ROUTING_ABOVE_NT`: above this size only the direct route is tried.
inline constexpr int cheap_routing_above_nt = 400;

/// Outcome of placing every crossing stem. Mirrors `PlacementResult`.
struct PlacementResult {
  std::vector<Pair> pk_b_pairs;        ///< Pairs drawn as straight connectors.
  std::vector<RoutedLine> pk_a_lines;  ///< One routed line per routed pair.
  std::vector<Stem> unplaced;          ///< Stems with at least one pair left out.
};

/// The layout and geometry crossing stems are placed into.
struct PlacementInput {
  const Coords* coords = nullptr;                   ///< Nested layout (never moved).
  const std::vector<int>* base_pair_map = nullptr;  ///< The nested layout's pairs.
  overlap::OverlapParams params;                    ///< The nested layout's own radius.
  /// Wall-clock budget; when it passes the remaining stems are unplaced.
  const constructive::Deadline* deadline = nullptr;
};

/// Mutable state of the escalation. Mirrors `_PlacementState`.
struct PlacementState {
  const Coords* coords = nullptr;
  overlap::OverlapParams params;
  std::vector<int> pair_map;                        ///< Grows by each PK-B stem.
  std::vector<overlap::Primitive> committed_lines;  ///< Accepted PK-A segments.
  Vec2 center;
  double extent = 1.0;
  PlacementResult result;
};

/**
 * Place every crossing stem. Mirrors `place_crossings`: a deadline hit marks
 * the stem in progress and every later one unplaced and stops.
 */
[[nodiscard]] PlacementResult place_crossings(const PlacementInput& input,
                                              const std::vector<Stem>& crossing_stems);

/**
 * PK-B test for one stem: short enough, checker-clean with its pairs added,
 * every rung clear of the committed lines. Mirrors `_try_in_plane`.
 */
[[nodiscard]] bool try_in_plane(const PlacementState& state, const Stem& stem);

/**
 * The first clean route of the ladder for pair `(i, j)`, or nothing.
 * Mirrors `_route_pair`.
 *
 * @throws EngineError When @p deadline has passed.
 */
[[nodiscard]] std::optional<RoutedLine> route_pair(
    const PlacementState& state, Pair pair, const std::vector<overlap::Primitive>& base_primitives,
    const constructive::Deadline* deadline = nullptr);

}  // namespace rna_layout::pseudoknot
