#pragma once

/**
 * @file pseudoknot_routing.hpp
 * @brief Candidate routes for a crossing pair whose straight connector was
 *        rejected (PK-A). Port of `rna_draw/layout/pseudoknot/routing.py`.
 *
 * Every route is axis-aligned (no diagonals), tried first-clean-wins:
 *  - direct: the bare chord, only when it is already horizontal or vertical;
 *  - staple: out along one axis, across, back in (3 segments), escalating
 *    the rail offset per direction;
 *  - offset staple: each end first jogs sideways (5 segments).
 * Directions are tried nearest-cardinal-to-"away from the centre" first, so
 * the pairs of one stem nest into a parallel family.
 */

#include <array>
#include <optional>
#include <vector>

#include "rna_layout/constructive_compaction.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/types.hpp"

namespace rna_layout::pseudoknot {

/// Which side of the chord a staple's rail sits on.
enum class Direction : std::uint8_t { up, down, left, right };

/// `_DIRECTIONS`, in Python's order.
inline constexpr std::array<Direction, 4> directions{Direction::up, Direction::down,
                                                     Direction::left, Direction::right};

/// `_OUTER_MARGIN_FACTOR`.
inline constexpr double outer_margin_factor = 1.5;
/// `_AXIS_ALIGN_TOL`: how far apart two coordinates may be and still count as shared.
inline constexpr double axis_align_tol = 1e-6;

/**
 * `_OFFSET_FACTORS`: rail offsets in units of the layout extent, a geometric
 * ladder from 0.05 by x1.2 up to 12.8 (fine steps hug the structure; the
 * large ones are a near-guaranteed escape).
 */
[[nodiscard]] const std::vector<double>& offset_factors();
/// `_JOG_FACTORS`: the offset staple's sideways jogs, in units of the extent.
inline constexpr std::array<double, 2> jog_factors{0.05, 0.15};

/// The pair to route and its two endpoints.
struct RouteRequest {
  int i = 0;
  int j = 0;
  Vec2 p_i;
  Vec2 p_j;
};

/// What every candidate is checked against, plus the ladder's reference frame.
struct RouteContext {
  overlap::OverlapParams params;
  const std::vector<overlap::Primitive>* base_primitives = nullptr;
  const std::vector<overlap::Primitive>* committed_lines = nullptr;
  const std::vector<int>* pair_map = nullptr;
  Vec2 center;          ///< Reference point of the direction preference.
  double extent = 1.0;  ///< Unit of the offset and jog ladders.
  /// Wall-clock budget checked once per ladder rung; `nullptr` = unbounded.
  const constructive::Deadline* deadline = nullptr;
};

/// A circle centred on the bounding-box centre enclosing every primitive.
struct EnclosingCircle {
  Vec2 center;
  double radius = 0.0;
};

/**
 * Throw if @p deadline has passed. Mirrors `check_deadline`.
 *
 * @throws EngineError `"pseudoknot layout exceeded its time budget"`.
 */
void check_deadline(const constructive::Deadline* deadline);

/// The layout's enclosing circle. Mirrors `enclosing_circle`.
[[nodiscard]] EnclosingCircle enclosing_circle(const Coords& coords,
                                               const overlap::OverlapParams& params);

/// The bare chord, only if axis-aligned and clean. Mirrors `find_direct_route`.
[[nodiscard]] std::optional<RoutedLine> find_direct_route(const RouteRequest& request,
                                                          const RouteContext& context);

/**
 * The first clean 3-segment staple over (direction, offset). Mirrors
 * `find_staple_route`.
 *
 * @throws EngineError When the deadline passes (checked per offset).
 */
[[nodiscard]] std::optional<RoutedLine> find_staple_route(const RouteRequest& request,
                                                          const RouteContext& context);

/**
 * The first clean 5-segment staggered staple over (direction, offset, jog
 * of `i`, jog of `j`). Mirrors `find_offset_staple_route`.
 *
 * @throws EngineError When the deadline passes (checked per offset).
 */
[[nodiscard]] std::optional<RoutedLine> find_offset_staple_route(const RouteRequest& request,
                                                                 const RouteContext& context);

}  // namespace rna_layout::pseudoknot
