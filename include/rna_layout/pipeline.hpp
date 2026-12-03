#pragma once

/**
 * @file pipeline.hpp
 * @brief `layout_guaranteed`: the checker-gated layout pipeline. Port of
 *        `rna_draw/layout/{base,production,pipeline}.py`.
 *
 * Never-silent contract: every result is either checker-clean at the
 * `node_r` it reports, or `flagged`. Tiers, each checker-gated:
 *  1. production -- escalating puzzler clearance (`escalating_layout`),
 *     the bounded post-pass gate, then the largest clean radius in
 *     `[0.8 * target, target]` (`flagged = false`);
 *  2. constructive engine (`constructive_engine.hpp`): clean by
 *     construction, at its largest clean radius, `flagged = true`;
 *  3. pseudoknot engine (`pseudoknot_engine.hpp`), only for input that is
 *     not pseudoknot-free: the nested subset through this pipeline plus
 *     crossing connectors; `flagged = false` only if every crossing stem
 *     became a clean straight connector;
 *  4. the circle fallback (`fallback.hpp`, `flagged = true`).
 * The layout options (`layout_options.hpp`, WP5) shape tier 1's exterior
 * (tiers 2 and 3 always draw an open line), replace the tiers with a circle
 * or arc plot, and orient the result (tier 3 orients its nested layout
 * before the crossings are routed, so routed lines stay axis-aligned).
 *
 * As in Python, the clearance escalation scores levels over the DEFAULT
 * radius ladder and the post-pass gate checks at `PostPassConfig`'s fixed
 * floor radius; only the final radius search and the fallback use
 * `LayoutOptions::target`. `tests/test_pipeline_parity.py` compares against
 * `tests/resources/golden_port/pipeline.json`.
 */

#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "rna_layout/layout_options.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout {

/*===========================================================================
 *  base.py helpers
 *==========================================================================*/

/// `MIN_NODE_R_FRACTION`: never shrink disks below 80% of the target radius.
constexpr double min_node_r_fraction = 0.8;
/// `NODE_R_STEP`: adaptive-radius search step.
constexpr double node_r_step = 0.25;

/// Whether @p structure uses only `"()."` and is balanced. Mirrors
/// `is_pseudoknot_free`.
[[nodiscard]] bool is_pseudoknot_free(const std::string& structure);

/// Whether @p structure contains a bare `"()"` (puzzler hangs on it).
/// Mirrors `has_empty_loop`.
[[nodiscard]] bool has_empty_loop(const std::string& structure);

/**
 * @p params rescaled to @p node_r, half widths keeping their ratio to
 * `params.node_r` (0.75 if that is zero), `tol` unchanged. Mirrors
 * `params_at_node_r`.
 */
[[nodiscard]] overlap::OverlapParams params_at_node_r(const overlap::OverlapParams& params,
                                                      double node_r);

/**
 * The descending adaptive-radius ladder from `target.node_r` down to
 * `min_node_r_fraction * target.node_r` in `node_r_step` steps (9 entries
 * for the default 10). Mirrors `iter_adaptive_params`, including its
 * repeated-subtraction radii.
 */
[[nodiscard]] std::vector<overlap::OverlapParams> adaptive_params(
    const overlap::OverlapParams& target);

/*===========================================================================
 *  Production tier (production.py)
 *==========================================================================*/

/// `PRODUCTION_CLEARANCE_LADDER`, capped at 1.5 (see production.py HANG SAFETY).
inline const std::vector<double> production_clearance_ladder{1.0, 1.25, 1.5};

/// `DrawParameters().PRIMARY_SPACE`: the median backbone step layouts use.
constexpr double primary_space = 20.0;

/**
 * Uniformly rescale @p coords so the median consecutive step equals
 * @p target_backbone_step. Mirrors `rna_draw.overlap.rescale_coords`.
 *
 * @throws std::invalid_argument Below 2 points, or a zero median step.
 */
[[nodiscard]] Coords rescale_coords(const Coords& coords, double target_backbone_step);

/**
 * Lay @p structure out at each clearance of @p ladder (cheapest first),
 * keeping the level with the fewest overlaps over the default adaptive
 * ladder and stopping at zero. Mirrors `EscalatingClearanceEngine.layout`.
 *
 * @p helix_width scales the distance across a pair (`LayoutOptions::helix_width`).
 *
 * @return Rescaled coordinates; all zeros below 2 nucleotides.
 * @throws EngineError On a pseudoknot, an empty loop (checked before any
 *     puzzler call), or a failed puzzler call.
 */
[[nodiscard]] Coords escalating_layout(
    const std::string& structure, const std::vector<double>& ladder = production_clearance_ladder,
    double helix_width = 1.0);

/*===========================================================================
 *  Pipeline (pipeline.py)
 *==========================================================================*/

/// A radius the checker passes at, with its (witness-free) report.
struct CleanRadius {
  overlap::OverlapParams params;
  overlap::OverlapResult report;
};

/**
 * The largest radius on `adaptive_params(target)` at which @p coords is
 * checker-clean. Mirrors `_largest_clean_node_r`.
 *
 * @return The first passing ladder entry, or `nullopt` if even the floor fails.
 */
[[nodiscard]] std::optional<CleanRadius> largest_clean_node_r(const Coords& coords,
                                                              const std::vector<int>& pair_map,
                                                              const overlap::OverlapParams& target);

/// Outcome of `layout_guaranteed`. Mirrors `LayoutResult`.
struct LayoutResult {
  Coords coords;
  /// The radius the report was computed at; the renderer draws at it.
  double node_r = 10.0;
  bool flagged = false;
  /// `"production"`, `"constructive"`, `"pseudoknot"`, `"fallback"`,
  /// `"empty"`, `"circle_plot"` or `"arc_plot"`.
  std::string engine_name;
  int num_overlaps = 0;
  /// The checker's witnesses at `node_r` against `pair_map`.
  std::vector<overlap::Witness> witnesses;
  /// The real pair map: matched `()` pairs for the Standard diagram (the
  /// map the report was checked against); on the pseudoknot tier the full
  /// drawn map (nested + straight crossing connectors), which can keep
  /// `[]` pairs and drop `()` ones; every bracket family for the circle and
  /// arc plots, whose report excludes pairs.
  std::vector<int> pair_map;
  /// Pseudoknot tier: the pairs of `pair_map` that are straight crossing
  /// connectors (PK-B, drawn in a distinct colour); empty elsewhere.
  std::vector<std::pair<int, int>> crossing_pairs;
  /// Pseudoknot tier: routed crossing polylines (PK-A) the renderer strokes
  /// on top; each clears the full drawing and every other line.
  std::vector<RoutedLine> crossing_lines;
  /// The exterior shape drawn (`Line` for the constructive and pseudoknot
  /// tiers, the fallback and the diagrams).
  Exterior exterior_used = Exterior::Line;
  Diagram diagram = Diagram::Standard;
  /// `bbox_aspect(coords, node_r)` of the returned (oriented) drawing
  /// (nucleotides only; routed lines are not counted).
  double aspect = 1.0;
};

/**
 * Lay out @p structure, guaranteeing a checker-clean or flagged result.
 * Mirrors `layout_guaranteed` with the production engine.
 *
 * Standard diagram: the production tier lays out the exterior per
 * `options.exterior` -- `Line` unchanged; `Arc`/`Circle` curl the escalation
 * output BEFORE the post-pass gate, then post-pass it (ungated, as WP1
 * measured) and search the radius, and an
 * explicitly requested curl that stays dirty at the floor radius comes back
 * `flagged` at that radius; `Auto` lays out Line and, when `auto_curl_order`
 * says so, the curls within `total_budget_s`, keeping the first clean one.
 * The result is then oriented. Circle/arc plots skip the tiers: their report
 * covers disks and backbone only, flagged if that is not clean.
 *
 * @param structure Dot-bracket structure; pseudoknotted or unbalanced input
 *     goes to the pseudoknot tier, and on to the fallback (reported against
 *     its matched `()` pairs) if that tier throws, e.g. on a character
 *     outside `.()[]{}<>` (the diagrams accept every bracket family).
 * @param options   Geometry, budgets, exterior, diagram and orientation.
 * @return The result; `engine_name == "empty"` for an empty structure.
 */
[[nodiscard]] LayoutResult layout_guaranteed(const std::string& structure,
                                             const LayoutOptions& options = {});

/**
 * `layout_guaranteed` for a chain of several strands.
 *
 * A hairpin needs three loop nucleotides to close. A strand break inside a
 * shorter loop -- the blunt end of a duplex, `((((+))))` -- leaves the two
 * ends the same room: the loop is laid out as if it held three, and the
 * stand-ins are dropped from the result. A break anywhere else changes
 * nothing, and neither does a circle or arc plot.
 *
 * @param structure   Dot-bracket chain without strand separators.
 * @param strand_ends Last nucleotide of every strand but the final one
 *     (0-based, ascending), as `io::split_strands` returns it.
 * @param options     As for `layout_guaranteed`.
 * @return The result for the nucleotides of @p structure only.
 */
[[nodiscard]] LayoutResult layout_strands(const std::string& structure,
                                          const std::vector<int>& strand_ends,
                                          const LayoutOptions& options = {});

}  // namespace rna_layout
