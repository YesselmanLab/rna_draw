#pragma once

/**
 * @file pseudoknot_engine.hpp
 * @brief The pseudoknot tier: parse every bracket family, keep a maximum
 *        nested subset, lay it out with `layout_guaranteed`, bias it towards
 *        the crossing partners, place the crossing stems. Port of
 *        `rna_draw/layout/pseudoknot/engine.py::layout_pseudoknot`.
 *
 * Every nucleotide is placed once, by the nested layout; crossing pairs are
 * only extra connectors (straight PK-B rungs in `pair_map`, or routed PK-A
 * lines). Never silent: `flagged = false` only if every crossing stem became
 * a clean straight connector and the full drawn `pair_map` is checker-clean.
 */

#include <string>
#include <vector>

#include "rna_layout/layout_options.hpp"
#include "rna_layout/pipeline.hpp"
#include "rna_layout/pseudoknot_parsing.hpp"
#include "rna_layout/pseudoknot_placement.hpp"

namespace rna_layout::pseudoknot {

/// Every intermediate of one `layout_pseudoknot` call (parity dumps only).
struct PseudoknotTrace {
  std::vector<Pair> pairs;     ///< `parse_all_pairs`.
  std::vector<Stem> stems;     ///< `group_stems`.
  std::vector<Stem> retained;  ///< The nested subset.
  std::vector<Stem> crossing;  ///< The crossing stems.
  std::string nested;          ///< `nested_secstruct` of the retained pairs.
  LayoutResult nested_result;  ///< `layout_guaranteed(nested)`.
  Coords biased;               ///< After `bias_crossing_proximity` (or unchanged).
  PlacementResult placement;   ///< `place_crossings`.
};

/// Result of `clean_routed_lines`.
struct CleanLines {
  std::vector<RoutedLine> lines;  ///< Lines that clear everything and each other.
  bool dropped_any = false;
};

/**
 * Lay out a (possibly pseudoknotted) structure. Mirrors `layout_pseudoknot`
 * with `params = options.target`: the nested subset goes through
 * `layout_guaranteed` with `Exterior::Line` and `Diagram::Standard` (Python
 * has no exterior option), `options.orientation` and the other budgets; the
 * placement deadline is `options.pseudoknot_budget_s` (`<= 0` = unbounded),
 * started after the nested layout and the bias, as in Python.
 *
 * @param trace Optional sink for every intermediate.
 * @return `engine_name = "pseudoknot"`, `exterior_used = Line`.
 * @throws std::invalid_argument On a character outside `.()[]{}<>`.
 * @throws EngineError If the extraction's round trip fails (an invariant).
 */
[[nodiscard]] LayoutResult layout_pseudoknot(const std::string& structure,
                                             const LayoutOptions& options,
                                             PseudoknotTrace* trace = nullptr);

/**
 * Guard the extraction -> nested layout hand-off. Mirrors `_assert_round_trip`.
 *
 * @throws EngineError If @p nested is not pseudoknot-free or does not pair
 *     exactly the retained stems' pairs.
 */
void assert_round_trip(int n, const std::vector<Stem>& retained, const std::string& nested);

/**
 * Drop any routed line that overlaps the full drawn layout or an earlier
 * kept line (a backstop: placement already validates incrementally).
 * Mirrors `_clean_routed_lines`.
 */
[[nodiscard]] CleanLines clean_routed_lines(const Coords& coords,
                                            const std::vector<int>& final_pair_map,
                                            const std::vector<RoutedLine>& lines,
                                            const overlap::OverlapParams& params);

}  // namespace rna_layout::pseudoknot
