#pragma once

/**
 * @file pseudoknot_docking.hpp
 * @brief Move one run of a crossing stem next to its partner run, so the
 *        pseudoknot is drawn as a helix instead of a line across the drawing.
 *
 * The nested layout puts the two runs of a crossing stem wherever the tree
 * leaves them, usually far apart. Docking moves one run (and only it) to sit
 * a rung away from the other; the unpaired nucleotides either side of the
 * moved run give way, spread along a curve back to the nucleotides that
 * stay. Those backbone bonds get longer than the rest, which is the price of
 * drawing a pseudoknot in the plane. A stem is docked only if the drawing
 * gains no overlap and no bond gets longer than `max_bond_stretch` steps.
 */

#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pseudoknot_parsing.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::pseudoknot {

/// The longest a backbone bond may get, in backbone steps: beyond this a bond
/// reads as a break in the chain rather than a stretched linker.
inline constexpr double max_bond_stretch = 5.0;

/// Outcome of `dock_crossings`.
struct DockingResult {
  Coords coords;                   ///< The layout with every docked run moved.
  std::vector<int> pair_map;       ///< The nested pairs plus the docked ones.
  std::vector<Pair> docked_pairs;  ///< Pairs now drawn as rungs.
  std::vector<Stem> remaining;     ///< Crossing stems that could not be docked.
};

/**
 * Dock every crossing stem that can be, longest first.
 *
 * @param coords        The nested layout.
 * @param base_pair_map The nested layout's pairs.
 * @param crossing      The crossing stems.
 * @param params        Geometry the overlap check uses.
 */
[[nodiscard]] DockingResult dock_crossings(const Coords& coords,
                                           const std::vector<int>& base_pair_map,
                                           const std::vector<Stem>& crossing,
                                           const overlap::OverlapParams& params);

}  // namespace rna_layout::pseudoknot
