#pragma once

/**
 * @file constructive_envelope.hpp
 * @brief Bottom-up subtree envelopes ("reach") of the constructive engine.
 *        Port of `rna_draw/layout/constructive/envelope.py`.
 *
 * For every branch, a radius bounding its whole RHO-inflated subtree in a
 * disk centred at the branch's attachment point (`closing_pair.first`).
 * Feeding these as slot half widths to `pack_loop_angles` /
 * `pack_line_positions` keeps sibling subtrees disjoint by construction
 * (see the Python module docstring for the chord argument). Bulge chains
 * and long degree-2 chains get linear bounds (`lateral_reach`,
 * the two-seam packing) instead of the circular ~3x-per-level compounding.
 *
 * Recursion: Python recurses one frame per nesting level and raises its
 * recursion limit. Here the constructor fills every cache bottom-up in
 * `StructureTree::loops` order (post-order), so each memoized call finds
 * its children already computed and the call depth stays constant: no
 * stack overflow on a 4,000-nt chain, natively or in WASM's small stack.
 * The extra cache entries this fills (degree-2 run lengths and lateral
 * reaches Python computes only on demand) are pure functions of the tree
 * and never change a packing.
 */

#include <optional>
#include <utility>
#include <vector>

#include "rna_layout/constructive_geometry.hpp"
#include "rna_layout/structure_tree.hpp"

namespace rna_layout::constructive {

/// `RHO_MARGIN`: node_r + max half width at the checker's target geometry
/// (10 + 7.5), added once per branch.
inline constexpr double rho_margin = 17.5;

/// Chord half width a stem's outermost rung needs on a loop circle
/// (`stem_rung_half_width`): `pair_space / 2 + node_r + 9 * margin_scale`.
[[nodiscard]] double stem_rung_half_width(const DrawSpacing& spacing, double margin_scale);

/// Chord half width of a bare unpaired member (`unpaired_half_width`):
/// `node_r + 0.5 * margin_scale`.
[[nodiscard]] double unpaired_half_width(const DrawSpacing& spacing, double margin_scale);

/// `(n_before, n_after)`: unpaired members before/after @p child in a
/// single-child loop's interior. Mirrors `bulge_split`.
[[nodiscard]] std::pair<int, int> bulge_split(const structure_tree::Loop& loop,
                                              const structure_tree::Branch& child);

/**
 * The envelope pass for one build attempt (one margin scale). Mirrors
 * `ReachCache` plus the functions that fill it; every cache is keyed by a
 * pair's opening index (pairs never share one).
 */
class Envelope {
 public:
  /**
   * Compute every branch's reach, lateral reach and every loop's packing.
   *
   * @param tree         Structure tree; must outlive this object.
   * @param spacing      Target geometry.
   * @param margin_scale Multiplier on every additive clearance margin (the
   *                     engine's re-inflation schedule).
   * @throws PackerNoFit If a loop packer gives up (Python's `RuntimeError`).
   */
  Envelope(const structure_tree::StructureTree& tree, const DrawSpacing& spacing,
           double margin_scale);

  /// `branch_reach(closing_pair)`. @throws std::out_of_range If never computed.
  [[nodiscard]] double branch_reach(structure_tree::Pair closing_pair) const;
  /// `lateral_reach(closing_pair)`. @throws std::out_of_range If never computed.
  [[nodiscard]] double lateral_reach(structure_tree::Pair closing_pair) const;
  /// `cache.loop_packing.get(closing_pair)`, or `nullptr`.
  [[nodiscard]] const LoopPacking* loop_packing(structure_tree::Pair closing_pair) const;
  /// `cache.degree2_pinned.get(closing_pair, False)`.
  [[nodiscard]] bool degree2_pinned(structure_tree::Pair closing_pair) const;
  /// Whether `branch_reach` was computed for @p closing_pair (Python's cache key set).
  [[nodiscard]] bool has_branch_reach(structure_tree::Pair closing_pair) const;
  /// Whether `degree2_pinned` holds an entry for @p closing_pair.
  [[nodiscard]] bool has_degree2_entry(structure_tree::Pair closing_pair) const;

  [[nodiscard]] const structure_tree::StructureTree& tree() const { return *tree_; }
  [[nodiscard]] const DrawSpacing& spacing() const { return spacing_; }
  [[nodiscard]] double margin_scale() const { return margin_scale_; }

 private:
  double compute_branch_reach(structure_tree::Pair closing_pair);
  double loop_branch_reach(const structure_tree::Loop& loop, int depth);
  double bulge_branch_reach(const structure_tree::Loop& loop, int depth);
  double compute_lateral_reach(structure_tree::Pair closing_pair);
  double degree2_lateral_reach(structure_tree::Pair closing_pair, const structure_tree::Loop& loop);
  std::pair<structure_tree::Branch, structure_tree::Branch> dominant_and_side(
      const structure_tree::Loop& loop);
  const LoopPacking& compute_loop_packing(const structure_tree::Loop& loop);
  LoopPacking full_circle_packing(const structure_tree::Loop& loop);
  LoopPacking two_seam_packing(const structure_tree::Loop& loop, const structure_tree::Branch& dom);
  LoopPacking degree2_packing(const structure_tree::Loop& loop);
  std::vector<double> loop_slots(const structure_tree::Loop& loop);
  int degree2_chain_length(const structure_tree::Loop& loop);
  [[nodiscard]] const structure_tree::Loop& degree2_run_top(const structure_tree::Loop& loop) const;

  const structure_tree::StructureTree* tree_;  ///< Non-owning; outlives this object.
  DrawSpacing spacing_;
  double margin_scale_;
  std::vector<std::optional<double>> branch_reach_;
  std::vector<std::optional<double>> lateral_reach_;
  std::vector<std::optional<LoopPacking>> loop_packing_;
  std::vector<std::optional<bool>> degree2_pinned_;
  std::vector<std::optional<int>> degree2_chain_length_;
};

}  // namespace rna_layout::constructive
