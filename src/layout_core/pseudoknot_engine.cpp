/**
 * @file pseudoknot_engine.cpp
 * @brief Implements `pseudoknot_engine.hpp`, following
 *        `rna_draw/layout/pseudoknot/engine.py`.
 */

#include "rna_layout/pseudoknot_engine.hpp"

#include "rna_layout/constructive_compaction.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/pseudoknot_docking.hpp"
#include "rna_layout/pseudoknot_extraction.hpp"
#include "rna_layout/pseudoknot_proximity.hpp"
#include "rna_layout/pseudoknot_validate.hpp"

namespace rna_layout::pseudoknot {

using overlap::OverlapParams;

namespace {

/// Python's `repr` of a dot-bracket string (only `.()` reach it).
std::string python_str_repr(const std::string& text) { return "'" + text + "'"; }

/// `_layout_nested`: the pseudoknot-free subset through the whole pipeline,
/// on the open line (as Python, which has no exterior option).
LayoutResult layout_nested(const std::string& nested, const LayoutOptions& options) {
  LayoutOptions nested_options = options;
  nested_options.exterior = Exterior::Line;
  nested_options.diagram = Diagram::Standard;
  return layout_guaranteed(nested, nested_options);
}

/// `_bias_nested_layout`: only a clean, unflagged nested layout is biased.
Coords bias_nested_layout(const LayoutResult& nested_result, const std::vector<int>& base_pair_map,
                          const std::vector<Stem>& crossing, const OverlapParams& gate_params) {
  if (nested_result.num_overlaps > 0 || nested_result.flagged) {
    return nested_result.coords;
  }
  return bias_crossing_proximity(nested_result.coords, base_pair_map, crossing, gate_params);
}

/// `_assemble`: the full drawn pair map (nested + PK-B), its report, the
/// surviving routed lines and the honest flag.
LayoutResult assemble(Coords coords, std::vector<int> pair_map, const PlacementResult& placement,
                      const OverlapParams& gate_params) {
  for (const auto& [i, j] : placement.pk_b_pairs) {
    pair_map[i] = j;
    pair_map[j] = i;
  }
  overlap::OverlapResult report =
      overlap::check_overlaps(coords.x, coords.y, pair_map, gate_params);
  CleanLines clean = clean_routed_lines(coords, pair_map, placement.pk_a_lines, gate_params);

  LayoutResult result;
  result.flagged =
      !clean.lines.empty() || !placement.unplaced.empty() || clean.dropped_any || !report.passed();
  result.coords = std::move(coords);
  result.node_r = gate_params.node_r;
  result.engine_name = "pseudoknot";
  result.num_overlaps = report.num_overlaps();
  result.witnesses = std::move(report.witnesses);
  result.pair_map = std::move(pair_map);
  result.crossing_pairs = placement.pk_b_pairs;
  result.crossing_lines = std::move(clean.lines);
  return result;
}

}  // namespace

LayoutResult layout_pseudoknot(const std::string& structure, const LayoutOptions& options,
                               PseudoknotTrace* trace) {
  const int n = static_cast<int>(structure.size());
  std::vector<Pair> pairs = parse_all_pairs(structure);
  std::vector<Stem> stems = group_stems(pairs);
  NestedSplit split = max_nested_subset(stems);
  std::string nested = nested_secstruct(n, stem_pairs(split.retained));
  assert_round_trip(n, split.retained, nested);

  LayoutResult nested_result = layout_nested(nested, options);
  const OverlapParams gate_params = params_at_node_r(options.target, nested_result.node_r);
  const std::vector<int> base_pair_map = make_pair_map(nested);
  Coords biased = bias_nested_layout(nested_result, base_pair_map, split.crossing, gate_params);
  DockingResult docking{biased, base_pair_map, {}, split.crossing};
  if (options.dock_pseudoknots) {
    docking = dock_crossings(biased, base_pair_map, split.crossing, gate_params);
  }
  const constructive::Deadline deadline(options.pseudoknot_budget_s);
  PlacementResult placement = place_crossings(
      {&docking.coords, &docking.pair_map, gate_params, &deadline}, docking.remaining);

  LayoutResult result = assemble(docking.coords, docking.pair_map, placement, gate_params);
  result.crossing_pairs.insert(result.crossing_pairs.begin(), docking.docked_pairs.begin(),
                               docking.docked_pairs.end());
  if (trace != nullptr) {
    *trace =
        PseudoknotTrace{std::move(pairs),          std::move(stems),    std::move(split.retained),
                        std::move(split.crossing), std::move(nested),   std::move(nested_result),
                        std::move(biased),         std::move(placement)};
  }
  return result;
}

void assert_round_trip(int n, const std::vector<Stem>& retained, const std::string& nested) {
  if (!is_pseudoknot_free(nested)) {
    throw EngineError(
        "pseudoknot extraction produced a non-nested subset (internal invariant violation): " +
        python_str_repr(nested));
  }
  std::vector<int> expected(static_cast<std::size_t>(n), -1);
  for (const auto& [i, j] : stem_pairs(retained)) {
    expected[i] = j;
    expected[j] = i;
  }
  if (make_pair_map(nested) != expected) {
    throw EngineError("pseudoknot nested_secstruct round-trip mismatch (internal invariant)");
  }
}

CleanLines clean_routed_lines(const Coords& coords, const std::vector<int>& final_pair_map,
                              const std::vector<RoutedLine>& lines, const OverlapParams& params) {
  const std::vector<overlap::Primitive> base_primitives =
      overlap::build_primitives(coords.x, coords.y, final_pair_map, params);
  std::vector<overlap::Primitive> committed;
  CleanLines clean;
  int uid = 0;
  for (const RoutedLine& line : lines) {
    ++uid;
    const std::vector<overlap::Capsule> segments =
        polyline_capsules(line, params.pair_half_width, uid);
    if (polyline_is_clean(segments, {&base_primitives, &committed, &final_pair_map, params.tol})) {
      clean.lines.push_back(line);
      committed.insert(committed.end(), segments.begin(), segments.end());
    } else {
      clean.dropped_any = true;
    }
  }
  return clean;
}

}  // namespace rna_layout::pseudoknot
