/**
 * @file pipeline.cpp
 * @brief Implements `pipeline.hpp`, following `rna_draw/layout/base.py`,
 *        `production.py` and `pipeline.py`. Expressions keep Python's
 *        operation order for 1e-9 parity.
 */

#include "rna_layout/pipeline.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <stdexcept>
#include <utility>

#include "rna_layout/fallback.hpp"
#include "rna_layout/layout_options.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/postpass.hpp"
#include "rna_layout/pseudoknot_engine.hpp"
#include "rna_layout/puzzler.hpp"

namespace rna_layout {

using overlap::OverlapParams;
using overlap::OverlapResult;

/*===========================================================================
 *  base.py helpers
 *==========================================================================*/

bool is_pseudoknot_free(const std::string& structure) {
  int depth = 0;
  for (const char symbol : structure) {
    if (symbol == '(') {
      ++depth;
    } else if (symbol == ')') {
      --depth;
      if (depth < 0) {
        return false;
      }
    } else if (symbol != '.') {
      return false;
    }
  }
  return depth == 0;
}

bool has_empty_loop(const std::string& structure) {
  return structure.find("()") != std::string::npos;
}

OverlapParams params_at_node_r(const OverlapParams& params, double node_r) {
  const double target = params.node_r;
  const double backbone_ratio = target != 0.0 ? params.backbone_half_width / target : 0.75;
  const double pair_ratio = target != 0.0 ? params.pair_half_width / target : 0.75;
  return {node_r, backbone_ratio * node_r, pair_ratio * node_r, params.tol};
}

std::vector<OverlapParams> adaptive_params(const OverlapParams& target) {
  const double floor = target.node_r * min_node_r_fraction;
  std::vector<OverlapParams> ladder;
  // Repeated subtraction (not target - k * step) reproduces Python's radii bit for bit.
  for (double radius = target.node_r; radius >= floor - 1e-9; radius -= node_r_step) {
    ladder.push_back(params_at_node_r(target, radius));
  }
  return ladder;
}

/*===========================================================================
 *  Production tier (production.py)
 *==========================================================================*/

Coords rescale_coords(const Coords& coords, double target_backbone_step) {
  if (coords.x.size() < 2) {
    throw std::invalid_argument("rescale_coords requires at least 2 points");
  }
  const double median_step = postpass::median_backbone_step(coords);
  if (median_step == 0.0) {
    throw std::invalid_argument("median consecutive-nucleotide step is zero; cannot rescale");
  }
  const double scale = target_backbone_step / median_step;
  Coords scaled = coords;
  for (double& value : scaled.x) {
    value = value * scale;
  }
  for (double& value : scaled.y) {
    value = value * scale;
  }
  return scaled;
}

namespace {

/// `production._min_witnesses`: fewest overlaps over the DEFAULT radius ladder.
int min_witnesses(const Coords& coords, const std::vector<int>& pair_map) {
  int best = -1;
  for (const OverlapParams& params : adaptive_params(OverlapParams{})) {
    const int count = overlap::check_overlaps(coords.x, coords.y, pair_map, params).num_overlaps();
    best = best < 0 ? count : std::min(best, count);
    if (best == 0) {
      break;
    }
  }
  return std::max(best, 0);
}

/// `_layout_at_clearance`: the production puzzler call (no flipping, the
/// engine's default config-change cap), rescaled to `primary_space`.
Coords layout_at_clearance(const std::string& structure, double clearance) {
  PuzzlerOptions options;
  options.allow_flipping = false;
  options.max_config_changes = 0;
  options.clearance = clearance;
  Coords raw;
  try {
    raw = layout_puzzler(structure, options);
  } catch (const std::exception& error) {
    throw EngineError("escalating_clearance failed: " + std::string(error.what()));
  }
  return rescale_coords(raw, primary_space);
}

/// `PostPassEngine.layout` after the base layout: post-pass only a layout
/// that is dirty at the post-pass radius but not deep-dirty.
Coords apply_postpass_gate(Coords coords, const std::vector<int>& pair_map,
                           std::optional<double> budget_s) {
  if (coords.x.size() < 2) {
    return coords;
  }
  postpass::PostPassConfig config;
  const OverlapResult before = overlap::check_overlaps(coords.x, coords.y, pair_map, config.params);
  if (before.passed() || before.num_overlaps() > postpass_max_witnesses) {
    return coords;
  }
  config.time_budget_s = budget_s;
  return postpass::remove_overlaps(coords, pair_map, config).coords;
}

}  // namespace

Coords escalating_layout(const std::string& structure, const std::vector<double>& ladder) {
  const std::size_t n = structure.size();
  if (n < 2) {
    return Coords{std::vector<double>(n, 0.0), std::vector<double>(n, 0.0)};
  }
  if (!is_pseudoknot_free(structure)) {
    throw EngineError("escalating_clearance cannot lay out a pseudoknot");
  }
  if (has_empty_loop(structure)) {
    throw EngineError("escalating_clearance would hang puzzler on an empty loop");
  }
  if (ladder.empty()) {
    throw std::invalid_argument("escalating_layout needs at least one clearance level");
  }

  const std::vector<int> pair_map = make_pair_map(structure);
  Coords best_coords;
  int best_count = -1;
  for (const double clearance : ladder) {
    Coords coords = layout_at_clearance(structure, clearance);
    const int count = min_witnesses(coords, pair_map);
    if (best_count < 0 || count < best_count) {
      best_count = count;
      best_coords = std::move(coords);
    }
    if (best_count == 0) {
      break;
    }
  }
  return best_coords;
}

/*===========================================================================
 *  Pipeline (pipeline.py)
 *==========================================================================*/

std::optional<CleanRadius> largest_clean_node_r(const Coords& coords,
                                                const std::vector<int>& pair_map,
                                                const OverlapParams& target) {
  for (const OverlapParams& candidate : adaptive_params(target)) {
    OverlapResult report = overlap::check_overlaps(coords.x, coords.y, pair_map, candidate);
    if (report.passed()) {
      return CleanRadius{candidate, std::move(report)};
    }
  }
  return std::nullopt;
}

namespace {

using Clock = std::chrono::steady_clock;

LayoutResult make_result(Coords coords, std::vector<int> pair_map, double node_r,
                         OverlapResult report) {
  LayoutResult result;
  result.coords = std::move(coords);
  result.node_r = node_r;
  result.num_overlaps = report.num_overlaps();
  result.witnesses = std::move(report.witnesses);
  result.pair_map = std::move(pair_map);
  return result;
}

/// What the production tier's exterior variants share once the escalation ran.
struct ProductionContext {
  const std::vector<int>& pair_map;
  const LayoutOptions& options;
  Clock::time_point start;
};

/// The tail of `_try_primary`: @p coords at their largest clean radius as
/// an unflagged @p engine_name result, or nothing.
std::optional<LayoutResult> at_largest_clean_radius(Coords coords, const std::vector<int>& pair_map,
                                                    const OverlapParams& target,
                                                    const char* engine_name) {
  std::optional<CleanRadius> found = largest_clean_node_r(coords, pair_map, target);
  if (!found) {
    return std::nullopt;
  }
  LayoutResult result =
      make_result(std::move(coords), pair_map, found->params.node_r, std::move(found->report));
  result.engine_name = engine_name;
  return result;
}

/// @p repaired (post-pass already applied) at its largest clean radius: a
/// production result drawn with @p shape, or nothing.
std::optional<LayoutResult> at_largest_clean_radius(Coords repaired,
                                                    const ProductionContext& context,
                                                    Exterior shape) {
  std::optional<LayoutResult> result = at_largest_clean_radius(
      std::move(repaired), context.pair_map, context.options.target, "production");
  if (result) {
    result->exterior_used = shape;
  }
  return result;
}

/// Line: Python's production tier exactly (the gated post-pass, then the radius search).
std::optional<LayoutResult> line_production(Coords primary, const ProductionContext& context) {
  return at_largest_clean_radius(
      apply_postpass_gate(std::move(primary), context.pair_map, context.options.postpass_budget_s),
      context, Exterior::Line);
}

/// The escalation output curled onto an arc (`Arc`) or a near circle
/// (`Circle`) -- the lone-base step scales with the layout's own backbone
/// step -- then the post-pass within @p budget_s. Unlike Line's gate, the
/// post-pass runs whatever the witness count, as WP1 measured the curls:
/// skipping curls with > 20 witnesses cost 33 of 158 clean circles at
/// 300-600 nt and 30 of 143 at 600-1200 on the hard set (WP5 results).
Coords repaired_curl(const Coords& primary, const ProductionContext& context, Exterior shape,
                     std::optional<double> budget_s) {
  CurlParams params;
  params.psi_total = shape == Exterior::Circle ? circle_psi_total : arc_psi_total;
  params.base_step = base_step_factor * postpass::median_backbone_step(primary);
  postpass::PostPassConfig config;
  config.time_budget_s = budget_s;
  return postpass::remove_overlaps(curl_exterior_onto_arc(primary, context.pair_map, params),
                                   context.pair_map, config)
      .coords;
}

/// An explicitly requested curl: clean at some radius, or the repaired curl
/// reported `flagged` at the floor radius (never silent).
LayoutResult explicit_curl(const Coords& primary, const ProductionContext& context,
                           Exterior shape) {
  Coords repaired = repaired_curl(primary, context, shape, context.options.postpass_budget_s);
  if (std::optional<LayoutResult> clean = at_largest_clean_radius(repaired, context, shape)) {
    return *std::move(clean);
  }
  const OverlapParams floor = adaptive_params(context.options.target).back();
  OverlapResult report = overlap::check_overlaps(repaired.x, repaired.y, context.pair_map, floor);
  LayoutResult result =
      make_result(std::move(repaired), context.pair_map, floor.node_r, std::move(report));
  result.engine_name = "production";
  result.exterior_used = shape;
  result.flagged = true;
  return result;
}

/// The post-pass budget a curl attempt may use under `total_budget_s`
/// (`<= 0` = no time left), never more than `postpass_budget_s`.
std::optional<double> remaining_budget_s(const ProductionContext& context) {
  const LayoutOptions& options = context.options;
  if (!options.total_budget_s) {
    return options.postpass_budget_s;
  }
  const std::chrono::duration<double> elapsed = Clock::now() - context.start;
  const double remaining = *options.total_budget_s - elapsed.count();
  return options.postpass_budget_s ? std::min(*options.postpass_budget_s, remaining) : remaining;
}

/// `Exterior::Auto`: Line, then the curls `auto_curl_order` names while the
/// total budget lasts; the first clean curl wins, otherwise Line.
std::optional<LayoutResult> auto_exterior(const Coords& primary, const ProductionContext& context) {
  std::optional<LayoutResult> line = line_production(primary, context);
  if (!line) {
    return std::nullopt;
  }
  const int n_domains = static_cast<int>(top_level_domains(context.pair_map).size());
  const double line_aspect = bbox_aspect(line->coords, context.options.target.node_r);
  for (const Exterior shape : auto_curl_order(n_domains, line_aspect)) {
    const std::optional<double> budget_s = remaining_budget_s(context);
    if (budget_s && *budget_s <= 0.0) {
      break;
    }
    std::optional<LayoutResult> curled =
        at_largest_clean_radius(repaired_curl(primary, context, shape, budget_s), context, shape);
    if (curled) {
      return curled;
    }
  }
  return line;
}

/// Tier 1, `_try_primary(production_engine(), ...)`, with the exterior
/// option applied to the escalation output: a result, or nothing.
std::optional<LayoutResult> try_production(const std::string& structure,
                                           const LayoutOptions& options, Clock::time_point start) {
  if (!is_pseudoknot_free(structure)) {
    return std::nullopt;
  }
  const std::vector<int> pair_map = make_pair_map(structure);
  Coords primary;
  try {
    primary = escalating_layout(structure);
  } catch (const EngineError&) {
    return std::nullopt;
  }
  const ProductionContext context{pair_map, options, start};
  switch (options.exterior) {
    case Exterior::Line:
      return line_production(std::move(primary), context);
    case Exterior::Arc:
    case Exterior::Circle:
      return explicit_curl(primary, context, options.exterior);
    case Exterior::Auto:
      break;
  }
  return auto_exterior(primary, context);
}

/// Tier 2, `_try_constructive_fallback`: `_try_primary(ConstructiveEngine())`
/// re-wrapped as flagged (clean, but from the last-resort engine). The
/// exterior shape options do not reach this tier: it always draws its own
/// open line (`exterior_used` stays Line); orientation still applies.
std::optional<LayoutResult> try_constructive(const std::string& structure,
                                             const LayoutOptions& options) {
  if (!is_pseudoknot_free(structure)) {
    return std::nullopt;
  }
  Coords coords;
  try {
    coords = constructive::layout(structure, options.constructive_budgets);
  } catch (const EngineError&) {
    return std::nullopt;
  }
  std::optional<LayoutResult> result = at_largest_clean_radius(
      std::move(coords), make_pair_map(structure), options.target, "constructive");
  if (result) {
    result->flagged = true;
  }
  return result;
}

/// Tier 3, `_try_pseudoknot`: the pseudoknot engine, or nothing if it
/// throws `EngineError` (an invariant) or `std::invalid_argument` (Python's
/// `ValueError`: a character outside `.()[]{}<>`).
std::optional<LayoutResult> try_pseudoknot(const std::string& structure,
                                           const LayoutOptions& options) {
  try {
    return pseudoknot::layout_pseudoknot(structure, options);
  } catch (const EngineError&) {
    return std::nullopt;
  } catch (const std::invalid_argument&) {
    return std::nullopt;
  }
}

/// Tier 4, `_fallback_result`: the circle, checker-run, always flagged. A
/// pseudoknot's circle is scaled without pairs (as Python does) but
/// reported against its `()` pairs (`get_pairmap_from_secstruct`, minus its
/// legacy tied-count branch, which pairs crossing positions).
LayoutResult fallback_result(const std::string& structure, const LayoutOptions& options) {
  std::vector<int> pair_map = bracket_pair_map(structure, "()");
  const std::vector<int> scaling_pair_map =
      is_pseudoknot_free(structure) ? pair_map : std::vector<int>(structure.size(), -1);
  Coords coords = fallback::safe_fallback_layout(scaling_pair_map, options.target);
  OverlapResult report = overlap::check_overlaps(coords.x, coords.y, pair_map, options.target);
  LayoutResult result =
      make_result(std::move(coords), std::move(pair_map), options.target.node_r, std::move(report));
  result.engine_name = "fallback";
  result.flagged = true;
  return result;
}

/// The Standard diagram: the checker-gated tiers, first answer wins.
LayoutResult standard_layout(const std::string& structure, const LayoutOptions& options,
                             Clock::time_point start) {
  if (std::optional<LayoutResult> primary = try_production(structure, options, start)) {
    return *std::move(primary);
  }
  if (std::optional<LayoutResult> constructive = try_constructive(structure, options)) {
    return *std::move(constructive);
  }
  if (!is_pseudoknot_free(structure)) {
    if (std::optional<LayoutResult> pseudoknot = try_pseudoknot(structure, options)) {
      return *std::move(pseudoknot);
    }
  }
  return fallback_result(structure, options);
}

/// Circle or arc plot: fixed coordinates, checked on disks and backbone
/// only (pairs are chords/arches the renderer draws), flagged if not clean.
LayoutResult diagram_result(const std::string& structure, const LayoutOptions& options) {
  const int n = static_cast<int>(structure.size());
  const bool is_circle = options.diagram == Diagram::CirclePlot;
  Coords coords = is_circle ? circle_plot_coords(n) : arc_plot_coords(n);
  OverlapResult report =
      overlap::check_overlaps(coords.x, coords.y, std::vector<int>(n, -1), options.target);
  LayoutResult result = make_result(std::move(coords), bracket_pair_map(structure),
                                    options.target.node_r, std::move(report));
  result.engine_name = is_circle ? "circle_plot" : "arc_plot";
  result.diagram = options.diagram;
  result.flagged = result.num_overlaps > 0;
  return result;
}

}  // namespace

LayoutResult layout_guaranteed(const std::string& structure, const LayoutOptions& options) {
  const Clock::time_point start = Clock::now();
  if (structure.empty()) {
    LayoutResult empty;
    empty.node_r = options.target.node_r;
    empty.engine_name = "empty";
    empty.diagram = options.diagram;
    return empty;
  }
  if (options.diagram != Diagram::Standard) {
    LayoutResult result = diagram_result(structure, options);
    result.aspect = bbox_aspect(result.coords, result.node_r);
    return result;
  }
  LayoutResult result = standard_layout(structure, options, start);
  // The pseudoknot tier is already oriented: its nested layout was, before
  // the crossings were routed axis-aligned on it.
  if (result.engine_name != "pseudoknot") {
    result.coords = orient_coords(std::move(result.coords), options.orientation);
  }
  result.aspect = bbox_aspect(result.coords, result.node_r);
  return result;
}

}  // namespace rna_layout
