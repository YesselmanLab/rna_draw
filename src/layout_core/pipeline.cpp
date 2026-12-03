/**
 * @file pipeline.cpp
 * @brief Implements `pipeline.hpp`, following `rna_draw/layout/base.py`,
 *        `production.py` and `pipeline.py`. Expressions keep Python's
 *        operation order for 1e-9 parity.
 */

#include "rna_layout/pipeline.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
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
Coords layout_at_clearance(const std::string& structure, double clearance, double helix_width) {
  PuzzlerOptions options;
  options.paired *= helix_width;
  options.allow_flipping = false;
  options.max_config_changes = 0;
  options.clearance = clearance;
  Coords raw;
  try {
    raw = layout_puzzler(structure, options);
  } catch (const std::exception& error) {
    throw EngineError("escalating_clearance failed: " + std::string(error.what()));
  }
  // Puzzler's loop geometry has no answer for some loops around a wide pair.
  const auto finite = [](double value) { return std::isfinite(value); };
  if (!std::all_of(raw.x.begin(), raw.x.end(), finite) ||
      !std::all_of(raw.y.begin(), raw.y.end(), finite)) {
    throw EngineError("escalating_clearance placed a nucleotide nowhere");
  }
  return rescale_coords(raw, primary_space);
}

/// `PostPassEngine.layout` after the base layout: post-pass a layout that
/// is dirty at the post-pass radius. Python skipped layouts with more than
/// 20 witnesses to bound its own run time (`postpass_max_witnesses`); by
/// default the wall-clock budget does that instead, and repairing them
/// keeps large structures on the production tier (hard set 1200-4000 nt:
/// 55 -> 72 of 92 clean, median 0.3 s).
Coords apply_postpass_gate(Coords coords, const std::vector<int>& pair_map,
                           const LayoutOptions& options) {
  if (coords.x.size() < 2) {
    return coords;
  }
  postpass::PostPassConfig config;
  const OverlapResult before = overlap::check_overlaps(coords.x, coords.y, pair_map, config.params);
  if (before.passed() ||
      (options.postpass_max_witnesses && before.num_overlaps() > *options.postpass_max_witnesses)) {
    return coords;
  }
  config.time_budget_s = options.postpass_budget_s;
  if (!options.postpass_max_witnesses) {
    // Past Python's move set too: without the nudges a single bulge
    // nucleotide a few units too close sends a 4,000-nt rRNA to the
    // constructive tier, which draws it 100x larger.
    config.nudge_depth_multiples = {1.1, 1.5, 2.0, 3.0};
  }
  return postpass::remove_overlaps(coords, pair_map, config).coords;
}

}  // namespace

Coords escalating_layout(const std::string& structure, const std::vector<double>& ladder,
                         double helix_width) {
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
    Coords coords = layout_at_clearance(structure, clearance, helix_width);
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

/// Most the loop tightening may take when the call has a time budget at
/// all: on a 4,000-nt rRNA nearly every loop is blocked and a full pass
/// costs more than it gains.
constexpr double tighten_budget_s = 0.25;

/// A rung-to-rung step this many times the median reads as a broken helix.
constexpr double stretched_stem_steps = 1.5;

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
      apply_postpass_gate(std::move(primary), context.pair_map, context.options), context,
      Exterior::Line);
}

/// The escalation output curled onto an arc (`Arc`) or a near circle
/// (`Circle`) with @p domain_spreads room per side of each top-level domain (empty = the loosest);
/// the lone-base step scales with the layout's own backbone step.
Coords curl(const Coords& primary, const ProductionContext& context, Exterior shape,
            std::vector<double> domain_spreads) {
  CurlParams params;
  params.psi_total = shape == Exterior::Circle ? circle_psi_total : arc_psi_total;
  params.domain_spreads = std::move(domain_spreads);
  params.base_step = base_step_factor * postpass::median_backbone_step(primary);
  return curl_exterior_onto_arc(primary, context.pair_map, params);
}

/// @p curled after the post-pass within @p budget_s. Unlike Line's gate, the
/// post-pass runs whatever the witness count, as WP1 measured the curls:
/// skipping curls with > 20 witnesses cost 33 of 158 clean circles at
/// 300-600 nt and 30 of 143 at 600-1200 on the hard set (WP5 results).
Coords repaired(const Coords& curled, const ProductionContext& context,
                std::optional<double> budget_s) {
  postpass::PostPassConfig config;
  config.time_budget_s = budget_s;
  return postpass::remove_overlaps(curled, context.pair_map, config).coords;
}

/// The top-level domain of each nucleotide, in sequence order; -1 for a lone exterior base.
std::vector<int> domain_of_each_nucleotide(const std::vector<int>& pair_map) {
  std::vector<int> domain_of(pair_map.size(), -1);
  int domain = 0;
  for (const auto& [open, close] : top_level_domains(pair_map)) {
    std::fill(domain_of.begin() + open, domain_of.begin() + close + 1, domain);
    ++domain;
  }
  return domain_of;
}

/// Marks, in @p collides (two slots per domain: 5' side, 3' side), the
/// sides the two colliding nucleotides' domains turn to each other: the 3'
/// side of the earlier and the 5' side of the later, or their outer sides
/// when they meet across the opening of a circle. Lone bases have no slot.
void mark_facing_sides(std::pair<int, int> nucleotides, bool is_across_opening,
                       const std::vector<int>& domain_of, std::vector<char>& collides) {
  const auto [earlier, later] = std::minmax(nucleotides.first, nucleotides.second);
  if (domain_of[earlier] == domain_of[later]) {
    return;  // inside one domain (the post-pass's), or two lone bases
  }
  if (domain_of[earlier] >= 0) {
    collides[2 * domain_of[earlier] + (is_across_opening ? 0 : 1)] = 1;
  }
  if (domain_of[later] >= 0) {
    collides[2 * domain_of[later] + (is_across_opening ? 1 : 0)] = 1;
  }
}

/// The room each side of each domain needs on a curl of @p shape, and no
/// more (`CurlParams::domain_spreads`): all start at the tightest of
/// `curl_spreads`, and a side that collides with another part of the
/// exterior steps up, until none does or the colliding ones are at the loosest.
std::vector<double> fitted_domain_spreads(const Coords& primary, const ProductionContext& context,
                                          Exterior shape) {
  const std::vector<int> domain_of = domain_of_each_nucleotide(context.pair_map);
  const std::size_t n_sides = 2 * top_level_domains(context.pair_map).size();
  const int half_length = static_cast<int>(context.pair_map.size() / 2);
  std::vector<std::size_t> rung(n_sides, 0);
  std::vector<double> spreads(n_sides, curl_spreads.front());
  // Widening one side moves the other domains, so a settled pair can
  // collide again; twice the ladder is enough for the layouts measured.
  const std::size_t max_rounds = 2 * curl_spreads.size();
  for (std::size_t round = 0; round < max_rounds; ++round) {
    const Coords curled = curl(primary, context, shape, spreads);
    std::vector<char> collides(n_sides, 0);
    for (const overlap::Witness& witness :
         overlap::check_overlaps(curled.x, curled.y, context.pair_map, context.options.target)
             .witnesses) {
      const int apart = std::abs(witness.id_a.index - witness.id_b.index);
      mark_facing_sides({witness.id_a.index, witness.id_b.index},
                        shape == Exterior::Circle && apart > half_length, domain_of, collides);
    }
    bool widened = false;
    for (std::size_t side = 0; side < n_sides; ++side) {
      if (collides[side] && rung[side] + 1 < curl_spreads.size()) {
        spreads[side] = curl_spreads[++rung[side]];
        widened = true;
      }
    }
    if (!widened) {
      break;
    }
  }
  return spreads;
}

/// Whether two stacked pairs sit further apart than a helix is drawn (the
/// post-pass may slide a branch off its own stem to clear an overlap).
bool has_stretched_stem(const Coords& coords, const std::vector<int>& pair_map) {
  const double limit = stretched_stem_steps * postpass::median_backbone_step(coords);
  for (std::size_t i = 0; i + 1 < pair_map.size(); ++i) {
    const bool is_stacked = pair_map[i] > static_cast<int>(i) && pair_map[i + 1] == pair_map[i] - 1;
    if (is_stacked &&
        std::hypot(coords.x[i + 1] - coords.x[i], coords.y[i + 1] - coords.y[i]) > limit) {
      return true;
    }
  }
  return false;
}

/// The share of its bounding box that @p result's nucleotides cover: of two
/// drawings of one structure, the higher one has less empty space.
double frame_fill(const LayoutResult& result) {
  const Coords& coords = result.coords;
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  const double width = *max_x - *min_x + 2 * result.node_r;
  const double height = *max_y - *min_y + 2 * result.node_r;
  return result.node_r * result.node_r / (width * height);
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

/// @p shape with as little empty space as stays clean, while the total
/// budget lasts: each domain given only the room it needs, then every
/// domain at the loosest spread (arc_compact's layout). The first clean at
/// the full target radius wins; failing that, the clean one that fills its
/// frame best; nothing if neither is clean.
std::optional<LayoutResult> tightest_clean_curl(const Coords& primary,
                                                const ProductionContext& context, Exterior shape) {
  std::optional<LayoutResult> best;
  for (const bool is_fitted : {true, false}) {
    const std::optional<double> budget_s = remaining_budget_s(context);
    if (budget_s && *budget_s <= 0.0) {
      break;
    }
    std::vector<double> spreads =
        is_fitted ? fitted_domain_spreads(primary, context, shape) : std::vector<double>{};
    std::optional<LayoutResult> clean = at_largest_clean_radius(
        repaired(curl(primary, context, shape, std::move(spreads)), context, budget_s), context,
        shape);
    if (!clean || has_stretched_stem(clean->coords, context.pair_map)) {
      continue;  // the repair pulled a helix apart to clear an overlap: not worth it
    }
    if (clean->node_r >= context.options.target.node_r) {
      return clean;
    }
    if (!best || frame_fill(*clean) > frame_fill(*best)) {
      best = std::move(clean);
    }
  }
  return best;
}

/// An explicitly requested curl: clean at some radius, or the repaired curl
/// reported `flagged` at the floor radius (never silent).
LayoutResult explicit_curl(const Coords& primary, const ProductionContext& context,
                           Exterior shape) {
  if (std::optional<LayoutResult> clean = tightest_clean_curl(primary, context, shape)) {
    return *std::move(clean);
  }
  Coords loosest =
      repaired(curl(primary, context, shape, {}), context, context.options.postpass_budget_s);
  if (std::optional<LayoutResult> clean = at_largest_clean_radius(loosest, context, shape)) {
    return *std::move(clean);  // the total budget ran out before the attempts above
  }
  const OverlapParams floor = adaptive_params(context.options.target).back();
  OverlapResult report = overlap::check_overlaps(loosest.x, loosest.y, context.pair_map, floor);
  LayoutResult result =
      make_result(std::move(loosest), context.pair_map, floor.node_r, std::move(report));
  result.engine_name = "production";
  result.exterior_used = shape;
  result.flagged = true;
  return result;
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
    if (std::optional<LayoutResult> curled = tightest_clean_curl(primary, context, shape)) {
      return curled;
    }
  }
  return line;
}

/// The escalation output repaired, then its stretched loops pulled back in
/// (`tighten_loops`) at the radius it will be drawn with, so every exterior
/// shape starts from the compact layout.
Coords repaired_and_tightened(Coords primary, const ProductionContext& context) {
  Coords repaired = apply_postpass_gate(std::move(primary), context.pair_map, context.options);
  const std::optional<CleanRadius> drawn =
      largest_clean_node_r(repaired, context.pair_map, context.options.target);
  if (!drawn || !context.options.tighten_loops) {
    return repaired;
  }
  std::optional<double> budget_s = remaining_budget_s(context);
  if (budget_s) {
    budget_s = std::min(*budget_s, tighten_budget_s);
  }
  return postpass::tighten_loops(std::move(repaired), context.pair_map, drawn->params, budget_s);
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
    primary = escalating_layout(structure, production_clearance_ladder, options.helix_width);
  } catch (const EngineError&) {
    return std::nullopt;
  }
  const ProductionContext context{pair_map, options, start};
  primary = repaired_and_tightened(std::move(primary), context);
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
    coords = constructive::layout(structure, options.constructive_budgets, options.helix_width);
  } catch (const EngineError&) {
    return std::nullopt;
  }
  std::optional<LayoutResult> result = at_largest_clean_radius(
      std::move(coords), make_pair_map(structure), options.target, "constructive");
  if (result) {
    // At another helix width this tier is the usual one, not the last resort.
    result->flagged = options.helix_width == 1.0;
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

namespace {

/// Loop nucleotides a hairpin needs to close, and so a break inside one.
constexpr int min_hairpin_loop = 3;

/**
 * Stand-in nucleotides to add after the strand end @p end: what the hairpin
 * loop around the break lacks, or none when the break is not in a hairpin.
 */
int break_padding(const std::vector<int>& pair_map, int end) {
  const int n = static_cast<int>(pair_map.size());
  int left = end;
  while (left >= 0 && pair_map[left] < 0) {
    --left;
  }
  int right = end + 1;
  while (right < n && pair_map[right] < 0) {
    ++right;
  }
  if (left < 0 || right >= n || pair_map[left] != right) {
    return 0;
  }
  return std::max(0, min_hairpin_loop - (right - left - 1));
}

/// @p index of the padded chain in the original one, -1 for a stand-in.
struct Unpadded {
  std::vector<int> original;

  [[nodiscard]] int at(int index) const { return original[static_cast<std::size_t>(index)]; }

  /// Whether @p id is drawn from real nucleotides only.
  [[nodiscard]] bool keeps(const overlap::PrimId& id) const {
    if (id.kind == overlap::PrimKind::pkline) {
      return true;
    }
    const bool is_backbone = id.kind == overlap::PrimKind::bb;
    return at(id.index) >= 0 && (!is_backbone || at(id.index + 1) >= 0);
  }

  [[nodiscard]] overlap::PrimId renamed(overlap::PrimId id) const {
    if (id.kind != overlap::PrimKind::pkline) {
      id.index = at(id.index);
    }
    return id;
  }
};

/// @p padded without its stand-ins, every index renamed to the original chain.
LayoutResult without_padding(LayoutResult padded, const Unpadded& map) {
  LayoutResult result = std::move(padded);
  Coords coords;
  std::vector<int> pair_map;
  for (std::size_t i = 0; i < map.original.size(); ++i) {
    if (map.original[i] < 0) {
      continue;
    }
    coords.x.push_back(result.coords.x[i]);
    coords.y.push_back(result.coords.y[i]);
    const int partner = result.pair_map[i];
    pair_map.push_back(partner < 0 ? -1 : map.at(partner));
  }
  result.coords = std::move(coords);
  result.pair_map = std::move(pair_map);
  for (std::pair<int, int>& pair : result.crossing_pairs) {
    pair = {map.at(pair.first), map.at(pair.second)};
  }
  for (RoutedLine& line : result.crossing_lines) {
    line.i = map.at(line.i);
    line.j = map.at(line.j);
  }
  std::vector<overlap::Witness> witnesses;
  for (overlap::Witness& witness : result.witnesses) {
    if (map.keeps(witness.id_a) && map.keeps(witness.id_b)) {
      witness.id_a = map.renamed(witness.id_a);
      witness.id_b = map.renamed(witness.id_b);
      witnesses.push_back(witness);
    }
  }
  result.num_overlaps -= static_cast<int>(result.witnesses.size() - witnesses.size());
  result.witnesses = std::move(witnesses);
  result.aspect = bbox_aspect(result.coords, result.node_r);
  return result;
}

/// Distance between neighbours along one strand of a helix of @p result; 0 when no pairs stack.
double stacking_step(const LayoutResult& result) {
  for (std::size_t i = 0; i + 1 < result.pair_map.size(); ++i) {
    const int partner = result.pair_map[i];
    if (partner >= 0 && result.pair_map[i + 1] == partner - 1) {
      return std::hypot(result.coords.x[i + 1] - result.coords.x[i],
                        result.coords.y[i + 1] - result.coords.y[i]);
    }
  }
  return 0.0;
}

/**
 * Puts the @p count nucleotides that follow @p anchor in direction @p dir
 * @p step apart along the path they are drawn on in @p drawn, into @p packed.
 * A run already that close is left as it is.
 */
void pack_run(Coords& packed, const Coords& drawn, int anchor, int dir, int count, double step) {
  const auto at = [&](int k) { return static_cast<std::size_t>(anchor + dir * k); };
  const auto length = [&](int k) {
    return std::hypot(drawn.x[at(k + 1)] - drawn.x[at(k)], drawn.y[at(k + 1)] - drawn.y[at(k)]);
  };
  double total = 0.0;
  for (int k = 0; k < count; ++k) {
    total += length(k);
  }
  if (total <= count * step * (1.0 + 1e-9)) {
    return;
  }
  int segment = 0;
  double before = 0.0;  // path length up to the start of `segment`
  for (int k = 1; k <= count; ++k) {
    const double target = k * step;
    while (before + length(segment) < target) {
      before += length(segment);
      ++segment;
    }
    const double along = (target - before) / length(segment);
    packed.x[at(k)] = drawn.x[at(segment)] + along * (drawn.x[at(segment + 1)] - drawn.x[at(segment)]);
    packed.y[at(k)] = drawn.y[at(segment)] + along * (drawn.y[at(segment + 1)] - drawn.y[at(segment)]);
  }
}

/**
 * No backbone joins a strand that ends in the exterior loop to the next one,
 * so the unpaired nucleotides either side of the break need not span the gap
 * between their helices: each side is drawn at a helix's spacing from its own
 * helix. Applied to a clean drawing, and kept only if the checker passes it.
 */
void pack_exterior_breaks(LayoutResult& result, const std::vector<int>& strand_ends,
                          const LayoutOptions& options) {
  const double step = stacking_step(result);
  if (step <= 0.0 || result.num_overlaps != 0 || !result.crossing_pairs.empty() ||
      !result.crossing_lines.empty()) {
    return;
  }
  const std::vector<int>& pair_map = result.pair_map;
  const int n = static_cast<int>(pair_map.size());
  const auto breaks_between = [&](int from, int to) {  // strand ends in [from, to)
    return std::any_of(strand_ends.begin(), strand_ends.end(),
                       [&](int end) { return from <= end && end < to; });
  };
  Coords packed = result.coords;
  for (const int end : strand_ends) {
    const bool spanned = std::any_of(pair_map.begin(), pair_map.begin() + end + 1,
                                     [&](int partner) { return partner > end; });
    if (spanned) {
      continue;
    }
    int left = end;
    while (left >= 0 && pair_map[static_cast<std::size_t>(left)] < 0) {
      --left;
    }
    int right = end + 1;
    while (right < n && pair_map[static_cast<std::size_t>(right)] < 0) {
      ++right;
    }
    // Only the strand a helix belongs to is drawn from it; one with no pair of its own stays.
    if (left >= 0 && !breaks_between(left, end)) {
      pack_run(packed, result.coords, left, 1, end - left, step);
    }
    if (right < n && !breaks_between(end + 1, right)) {
      pack_run(packed, result.coords, right, -1, right - end - 1, step);
    }
  }
  if (packed.x == result.coords.x && packed.y == result.coords.y) {
    return;
  }
  OverlapParams params = options.target;
  params.node_r = result.node_r;
  if (overlap::check_overlaps(packed.x, packed.y, pair_map, params).passed()) {
    result.coords = std::move(packed);
    result.aspect = bbox_aspect(result.coords, result.node_r);
  }
}

}  // namespace

LayoutResult layout_strands(const std::string& structure, const std::vector<int>& strand_ends,
                            const LayoutOptions& options) {
  if (strand_ends.empty() || options.diagram != Diagram::Standard) {
    return layout_guaranteed(structure, options);
  }
  const std::vector<int> pair_map = bracket_pair_map(structure);
  std::string padded;
  Unpadded map;
  std::size_t next_end = 0;
  for (int i = 0; i < static_cast<int>(structure.size()); ++i) {
    padded += structure[static_cast<std::size_t>(i)];
    map.original.push_back(i);
    if (next_end < strand_ends.size() && strand_ends[next_end] == i) {
      const int padding = break_padding(pair_map, i);
      padded.append(static_cast<std::size_t>(padding), '.');
      map.original.insert(map.original.end(), static_cast<std::size_t>(padding), -1);
      ++next_end;
    }
  }
  LayoutResult result = padded.size() == structure.size()
                            ? layout_guaranteed(structure, options)
                            : without_padding(layout_guaranteed(padded, options), map);
  pack_exterior_breaks(result, strand_ends, options);
  return result;
}

}  // namespace rna_layout
