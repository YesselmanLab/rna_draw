#pragma once

/**
 * @file constructive_geometry.hpp
 * @brief Pure geometry of the constructive layout engine. Port of
 *        `rna_draw/layout/constructive/geometry_helpers.py`.
 *
 * Two primitives compose every constructive layout: a straight-helix
 * "ladder" (`place_stem`) and a loop's exact circular member packing
 * (`pack_loop_angles`, plus the degree-2 `pack_two_seam_angles` and the
 * exterior's open-line `pack_line_positions`). No checker, no structure tree.
 * Expressions keep Python's operation order for 1e-9 parity
 * (`tests/test_constructive_parity.py`).
 */

#include <stdexcept>
#include <vector>

#include "rna_layout/types.hpp"

namespace rna_layout::constructive {

/// The layout spacings of `rna_draw.parameters.DrawParameters()`.
struct DrawSpacing {
  double node_r = 10.0;         ///< `NODE_R`
  double primary_space = 20.0;  ///< `PRIMARY_SPACE`: backbone step.
  double pair_space = 23.0;     ///< `PAIR_SPACE`: distance across a pair.
};

/// `EXTERIOR_AXIS`: every top-level branch opens straight "down" from the
/// exterior line. The sign matters: `stem_base_for_attachment` offsets a
/// branch's 3' strand toward `rotate90_ccw(axis)`, i.e. toward increasing
/// exterior position, away from the incoming backbone of earlier siblings.
inline constexpr Vec2 exterior_axis{0.0, -1.0};

/**
 * A packer found no fitting radius within its step cap (Python's bare
 * `RuntimeError`; should be unreachable). The engine converts it to
 * `EngineError` where Python does.
 */
class PackerNoFit : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

/*===========================================================================
 *  Vector helpers
 *==========================================================================*/

/// @p vec rotated 90 degrees counter-clockwise.
[[nodiscard]] Vec2 rotate90_ccw(Vec2 vec);
/// @p vec rotated by @p theta radians counter-clockwise.
[[nodiscard]] Vec2 rotate(Vec2 vec, double theta);
/// `(a + b) / 2`.
[[nodiscard]] Vec2 midpoint(Vec2 a, Vec2 b);
/// `point + distance * direction` (@p direction is not normalized here).
[[nodiscard]] Vec2 translate(Vec2 point, Vec2 direction, double distance);

/**
 * The `place_stem` base point that lands the 5' strand's outermost
 * nucleotide exactly on @p attachment (cancels `place_stem`'s half-pair
 * offset, which the envelope's soundness argument depends on).
 */
[[nodiscard]] Vec2 stem_base_for_attachment(Vec2 attachment, Vec2 axis_dir, double pair_space);

/*===========================================================================
 *  Stems
 *==========================================================================*/

/// A straight ladder: rung 0 (outermost) first on both strands.
struct StemLadder {
  std::vector<Vec2> strand_a;  ///< 5' strand of the outermost pair.
  std::vector<Vec2> strand_b;  ///< 3' strand; `strand_b[k]` pairs `strand_a[k]`.
  Vec2 axis_dir;               ///< Base toward tip.
};

/**
 * Place a @p depth -pair stem as a rigid straight ladder rising from
 * @p base_point along @p axis_dir.
 *
 * @throws std::invalid_argument If @p depth < 1 (Python's `ValueError`).
 */
[[nodiscard]] StemLadder place_stem(int depth, Vec2 base_point, Vec2 axis_dir,
                                    const DrawSpacing& spacing);

/*===========================================================================
 *  Loop packers
 *==========================================================================*/

/// A fitted loop circle: its radius and one slot angle per half width,
/// counter-clockwise from the reserved sector, strictly increasing.
struct LoopPacking {
  double radius = 0.0;
  std::vector<double> angles;
};

/// The radius grid a packer scans: `floor + n * step`, `n < max_steps`.
struct RadiusSearch {
  double floor = 0.0;
  double step = 1.0;
  int max_steps = 100'000;
};

/**
 * Exact circular angular-interval packing: the smallest grid radius at
 * which every slot (full width `2 asin(half_width / r)`) plus the reserved
 * sector fits in `2 pi`, leftover slack split before the first and after
 * the last slot. Mirrors `pack_loop_angles`.
 *
 * @throws std::invalid_argument If `search.step <= 0`.
 * @throws PackerNoFit If no radius within `search.max_steps` fits.
 */
[[nodiscard]] LoopPacking pack_loop_angles(const std::vector<double>& half_widths,
                                           double reserved_half_width, const RadiusSearch& search);

/// The slots of a degree-2 loop's two-seam packing.
struct TwoSeamSlots {
  std::vector<double> before;  ///< Interior slots before the dominant child.
  std::vector<double> after;   ///< Interior slots after it.
  double dom_half_width = 0.0;
  double reserved_half_width = 0.0;
};

/// Whether both seam-to-seam arcs fit within `pi` at @p radius (`_two_seam_fits`).
[[nodiscard]] bool two_seam_fits(const TwoSeamSlots& slots, double radius);

/**
 * Circular packing with the dominant child pinned at exactly `pi`, opposite
 * the reserved seam; angles in `before ++ [dom] ++ after` order. Mirrors
 * `pack_two_seam_angles`.
 *
 * @throws std::invalid_argument If `search.step <= 0`.
 * @throws PackerNoFit If no radius within `search.max_steps` fits.
 */
[[nodiscard]] LoopPacking pack_two_seam_angles(const TwoSeamSlots& slots,
                                               const RadiusSearch& search);

/// `center + radius * rotate(zero_dir, angle)`.
[[nodiscard]] Vec2 loop_member_point(Vec2 center, Vec2 zero_dir, double radius, double angle);

/*===========================================================================
 *  Bulges and the exterior line
 *==========================================================================*/

/// Straight-continuation plan of a single-child bulge/interior loop.
struct BulgePacking {
  int steps = 1;                 ///< Axial steps to the child's attachment.
  std::vector<int> near_axials;  ///< 5'-side members, ascending.
  std::vector<int> far_axials;   ///< 3'-side members, descending.
};

/// `pack_bulge_linear`: `steps = max(n_before, n_after) + 1`.
[[nodiscard]] BulgePacking pack_bulge_linear(int n_before, int n_after);

/// A bulge's unpaired members and its child's attachment point.
struct BulgePlacement {
  std::vector<Vec2> near_points;
  std::vector<Vec2> far_points;
  Vec2 attachment;
};

/// The closing pair of a loop being placed: its two strand coordinates.
struct Rung {
  Vec2 tip_a;  ///< 5' side.
  Vec2 tip_b;  ///< 3' side.
};

/**
 * Place a bulge's members on two rails continuing @p axis_dir past
 * @p closing. Mirrors `place_bulge_geometry`.
 */
[[nodiscard]] BulgePlacement place_bulge_geometry(const Rung& closing, Vec2 axis_dir,
                                                  const BulgePacking& packing,
                                                  const DrawSpacing& spacing);

/**
 * Slot positions along the exterior's open line: slot `k` sits
 * `max(primary_space, extents[k-1] + extents[k])` past slot `k-1`,
 * starting at 0. Mirrors `pack_line_positions`.
 */
[[nodiscard]] std::vector<double> pack_line_positions(const std::vector<double>& extents,
                                                      double primary_space);

}  // namespace rna_layout::constructive
