#pragma once

/**
 * @file edit.hpp
 * @brief The hand edits the editor offers on a finished drawing: which loop a
 *        nucleotide is on, turning or moving a helix with everything beyond
 *        it, and moves of the whole drawing.
 *
 * The web editor calls these through `bindings_wasm.cpp`, so the editor and
 * any other front end move a drawing identically and no geometry lives in
 * TypeScript. Nothing here checks overlaps: the caller re-checks the result
 * (`overlap_check.hpp`), so an edit is never reported clean while it overlaps.
 *
 * Every @p pair_map must be well nested (pseudoknot pairs removed): the loop
 * queries skip from a pair's 5' end to its 3' end.
 */

#include <optional>
#include <vector>

#include "rna_layout/turtle.hpp"
#include "rna_layout/types.hpp"

namespace rna_layout::edit {

/// The opener that stands for the exterior loop.
constexpr int exterior = -1;

/**
 * The loop a nucleotide hangs off.
 *
 * @param index An unpaired nucleotide, or either end of a pair.
 * @return The 5' index of the innermost pair around @p index (around its
 *     whole pair when it is paired), or `exterior`.
 * @throws std::out_of_range If @p index is outside the structure.
 */
[[nodiscard]] int parent_opener(const std::vector<int>& pair_map, int index);

/**
 * The ring of the loop closed by the pair opening at @p opener, in sequence
 * order: the closing pair's 5' end, each unpaired nucleotide and both ends of
 * each child stem, then the closing pair's 3' end. The exterior loop has no
 * closing pair.
 *
 * @throws std::out_of_range If @p opener is neither `exterior` nor a 5' end.
 */
[[nodiscard]] std::vector<int> loop_ring(const std::vector<int>& pair_map, int opener);

/// Centroid of the loop's ring without the 3' end of each child stem: the
/// point a helix on that loop turns about.
[[nodiscard]] Vec2 loop_center(const Coords& coords, const std::vector<int>& pair_map, int opener);

/// How far a helix may turn: the direction it had when picked, and the
/// lowest and highest deviation from that direction, in radians.
struct Swing {
  double reference = 0.0;
  double lowest = 0.0;
  double highest = 0.0;
};

/// A helix picked for turning: the 5' end of its outermost pair and the pivot.
struct Hinge {
  int start = 0;
  Vec2 pivot;
};

/**
 * The swing a helix has from where it is now: 120 degrees either way, or
 * less where the next stem end round its loop is nearer than that, so a turn
 * never carries an end of the helix across its neighbour. On the exterior
 * loop, which has no circle, the other stem ends bound it by direction.
 */
[[nodiscard]] Swing swing_limits(const Coords& coords, const std::vector<int>& pair_map,
                                 const Hinge& hinge);

/**
 * Turn a helix, with everything beyond it, about its pivot.
 *
 * @param angle Radians counter-clockwise; cut short at the ends of @p swing.
 */
void rotate_helix(Coords& coords, const std::vector<int>& pair_map, const Hinge& hinge,
                  const Swing& swing, double angle);

/**
 * Re-space a loop's unpaired nucleotides evenly on its circle about
 * @p center, between the stem ends on either side of each run, so the loop
 * stays round after one of its helices turned. The exterior loop is left alone.
 */
void respace_loop(Coords& coords, const std::vector<int>& pair_map, int opener, Vec2 center);

/// Mirror a helix, with everything beyond it, across the line from its pivot
/// through the middle of its outermost pair.
void flip_helix(Coords& coords, const std::vector<int>& pair_map, const Hinge& hinge);

/**
 * Move a helix, with everything beyond it, by @p offset.
 *
 * The unpaired nucleotides joining it to its neighbours on the loop follow:
 * each run is turned and stretched with the gap it bridges (its far end
 * stays on the neighbour), so the connector keeps its shape instead of
 * tearing. A run with no neighbour (a free 5' or 3' tail) moves along.
 *
 * @param start 5' end of the helix's outermost pair.
 * @param snaps_to_neighbors When the moved piece ends up about one backbone
 *     step from another nucleotide, settle it at exactly one step.
 */
void move_branch(Coords& coords, const std::vector<int>& pair_map, int start, Vec2 offset,
                 bool snaps_to_neighbors);

/// Shift the listed nucleotides by @p offset.
void translate(Coords& coords, const std::vector<int>& indices, Vec2 offset);

/// Mirror the drawing left to right about its centroid.
void flip_drawing(Coords& coords);

/// Scale the drawing about its centroid.
void scale_drawing(Coords& coords, double factor);

/// Angle of the drawing's long axis in `[0, pi)`, or nothing when it has
/// none (empty, a single point, or as round as a circle).
[[nodiscard]] std::optional<double> principal_angle(const Coords& coords);

/// Turn the drawing about its centroid so its long axis lies at
/// @p target_angle; unchanged when it has no long axis.
void orient_drawing(Coords& coords, double target_angle);

}  // namespace rna_layout::edit
