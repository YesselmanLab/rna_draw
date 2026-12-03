#pragma once

/**
 * @file layout_options.hpp
 * @brief The layout options `layout_guaranteed` takes (exterior shape,
 *        diagram, orientation, budgets) and the geometry behind them: the
 *        exterior curl (port of `rna_draw/layout/arc_compact.py`), the Auto
 *        exterior rule (WP1), the circle and arc plots, and the principal-axis
 *        orientation (port of `gui/model/geometry.py::principal_angle` and
 *        `gui/model/arrange.py::orient_layout`).
 *
 * `tests/test_layout_options_parity.py` compares the curl, the orientation
 * and the Auto rule against the Python originals.
 */

#include <array>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

#include "rna_layout/constructive_engine.hpp"
#include "rna_layout/geometry.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout {

/*===========================================================================
 *  Options
 *==========================================================================*/

// Enumerator names follow the Phase 2 plan's API (`Exterior::Auto`), not the
// snake_case convention: `auto` is a keyword.

/// Shape of the exterior loop (Standard diagram only).
enum class Exterior : std::uint8_t { Auto, Line, Arc, Circle };
/// What is drawn: the nested layout, or a structure-independent diagram.
enum class Diagram : std::uint8_t { Standard, CirclePlot, ArcPlot };
/// Rigid whole-drawing rotation applied last (Standard diagram only).
enum class Orientation : std::uint8_t { Auto, Wide, Tall };

/// Pipeline knobs for `layout_guaranteed`.
struct LayoutOptions {
  /// Target geometry; `target.node_r` is the adaptive search's ceiling.
  overlap::OverlapParams target{10.0, 7.5, 7.5, 1e-6};
  /// Post-pass wall-clock budget (`PRODUCTION_POSTPASS_BUDGET_S`);
  /// `nullopt` = unbounded, deterministic (parity tests).
  std::optional<double> postpass_budget_s = 2.0;
  /// Skip the Line post-pass when the layout has more witnesses than this
  /// (`nullopt` = always repair). Python's `POSTPASS_MAX_WITNESSES` was 20,
  /// which the golden parity tests pass to reproduce its output.
  std::optional<int> postpass_max_witnesses;
  /// Pull stretched loops back in after the first layout
  /// (`postpass::tighten_loops`). Not in Python: the golden parity tests
  /// turn it off to reproduce its output.
  bool tighten_loops = true;
  /// One wall-clock budget for `Exterior::Auto`'s Line + curl attempts,
  /// counted from the call's start: a curl attempt only starts while time
  /// remains and its post-pass gets at most the remainder. When it runs out
  /// Auto returns the best clean result so far (Line at minimum). `nullopt`
  /// = unbounded. WP1 found Auto's Line + Circle + Arc sequence overshooting
  /// per-attempt budgets (circle p95 > 3 s).
  std::optional<double> total_budget_s = 6.0;
  /// The constructive tier's compaction / area-min wall-clock budgets
  /// (Python's 8 s / 4 s); `<= 0` = unbounded, deterministic (parity tests).
  constructive::ConstructiveBudgets constructive_budgets{};
  /// The pseudoknot tier's crossing-placement wall-clock budget (Python's
  /// `_PK_TIME_BUDGET_S`, 2 s); `<= 0` = unbounded, deterministic. When it
  /// runs out the remaining crossing stems are left unplaced (flagged).
  double pseudoknot_budget_s = 2.0;
  /// Move one run of each crossing stem next to its partner, so the pseudoknot
  /// is drawn as a helix (`pseudoknot_docking.hpp`); otherwise nothing moves
  /// and a line joins the two runs.
  bool dock_pseudoknots = false;
  /// Distance across a pair as a multiple of the default, so pair symbols and
  /// labels get room between the strands. Standard diagram only.
  double helix_width = 1.0;
  Exterior exterior = Exterior::Auto;
  Diagram diagram = Diagram::Standard;
  Orientation orientation = Orientation::Auto;
};

/*===========================================================================
 *  Exterior curl (arc_compact.py)
 *==========================================================================*/

/// `psi_total` of `Exterior::Arc`: a half circle (arc_compact's validated default).
inline constexpr double arc_psi_total = geom::kPi;
/// `psi_total` of `Exterior::Circle`: nearly closed; the 7% gap keeps the 5'/3' ends apart.
inline constexpr double circle_psi_total = 2.0 * geom::kPi * 0.93;
/// Lone exterior base step as a multiple of the median backbone step: the
/// Python module's fixed 20 is below the 17.5 + margin clearance at node_r
/// 10; 1.2 x 20 = 24 clears it (WP1: 24.0 in all 553 measured rows).
inline constexpr double base_step_factor = 1.2;

/// Room a domain can get on a curl, tightest first: 0 spaces the backbone
/// evenly and wastes nothing; a domain that then collides with its
/// neighbours steps up, at most to arc_compact's validated 2.4.
inline constexpr std::array<double, 5> curl_spreads = {0.0, 0.3, 0.6, 1.2, 2.4};

/// Curl geometry. Defaults are `Exterior::Arc` at the production step 20.
struct CurlParams {
  double psi_total = arc_psi_total;
  /// Arc room per domain as a multiple of its own x-width; a domain always
  /// gets at least its stem plus one base step, so 0 spaces the backbone evenly.
  double domain_spread = 2.4;
  /// Two spreads per top-level domain, in sequence order, instead of
  /// `domain_spread` for all: the room on its 5' side, then on its 3' side
  /// (a domain usually collides on one side only); empty = not used.
  std::vector<double> domain_spreads;
  /// Arc length given to each lone exterior base.
  double base_step = base_step_factor * 20.0;
};

/**
 * `(open, close)` of each maximal helix rooted on the exterior loop, in
 * sequence order. Mirrors `arc_compact.top_level_domains`.
 *
 * @param pair_map Partner per nucleotide, a value `<= i` if unpaired or closing.
 */
[[nodiscard]] std::vector<std::pair<int, int>> top_level_domains(const std::vector<int>& pair_map);

/**
 * Bend the exterior loop onto a circular arc, rotating each top-level
 * domain (and each lone exterior base) rigidly so it points outward. Mirrors
 * `arc_compact.curl_exterior_onto_arc` with `_BASE_STEP = params.base_step`.
 *
 * @param coords   Layout to curl (engine space).
 * @param pair_map Well-nested pair map, same length (`-1` = unpaired).
 * @param params   Arc span, domain spread and lone-base step.
 * @return The curled coordinates; never checks overlaps (callers do).
 */
[[nodiscard]] Coords curl_exterior_onto_arc(const Coords& coords, const std::vector<int>& pair_map,
                                            const CurlParams& params = {});

/*===========================================================================
 *  Auto exterior rule (WP1)
 *==========================================================================*/

// Constants of WP1's grid winner (`benchmarks/layout_defaults.py` AUTO_*,
// chosen on `benchmarks/layout_defaults_result.json`: aspect <= 2 for 93.1%
// of 553 structures vs 43.4% for Line, clean rate unchanged at 100%).
// Decided by the user 2026-10-29: Auto optimises for a compact shape.

/// Structures with at most this many top-level domains stay Line.
inline constexpr int auto_d_min = 1;
/// Line layouts at or below this aspect stay Line.
inline constexpr double auto_a_line = 2.0;
/// Line layouts at or above this aspect try Circle before Arc.
inline constexpr double auto_a_circle = 3.0;

/**
 * Bounding-box aspect (long side / short side) of the drawn disks: the
 * centres' box padded by @p node_r on every side, as WP1 measured it.
 *
 * @return The aspect (`>= 1`), or `1.0` for an empty layout.
 */
[[nodiscard]] double bbox_aspect(const Coords& coords, double node_r);

/**
 * The curls `Exterior::Auto` tries, in order, for a CLEAN Line layout; the
 * first clean one wins and Line is kept if none is. Empty when Line stays.
 *
 * @param n_domains   `top_level_domains(pair_map).size()`.
 * @param line_aspect `bbox_aspect` of the Line layout at the target radius.
 */
[[nodiscard]] std::vector<Exterior> auto_curl_order(int n_domains, double line_aspect);

/**
 * The Auto rule as a pure decision over known outcomes (the first entry of
 * `auto_curl_order` whose curl is clean, else Line). Mirrors
 * `benchmarks.layout_defaults.choose_exterior`.
 */
[[nodiscard]] Exterior choose_exterior(int n_domains, double line_aspect, bool arc_clean,
                                       bool circle_clean);

/*===========================================================================
 *  Diagrams
 *==========================================================================*/

/// Backbone step of both diagrams (`DrawParameters().PRIMARY_SPACE`).
inline constexpr double diagram_step = 20.0;

/**
 * Circle plot: residue `i` at angle `pi/2 + 2 pi i / n` on a circle of
 * radius `n * diagram_step / (2 pi)` centred on the origin (arc length
 * `diagram_step` between neighbours; residue 0 at 12 o'clock).
 */
[[nodiscard]] Coords circle_plot_coords(int n);

/// Arc plot: residue `i` at `(diagram_step * i, 0)`; pairs are drawn as arches.
[[nodiscard]] Coords arc_plot_coords(int n);

/*===========================================================================
 *  Orientation (gui/model)
 *==========================================================================*/

/**
 * PCA major-axis angle of the point cloud, in `[0, pi)`. Mirrors
 * `gui.model.geometry.principal_angle`.
 *
 * @return The angle, or `nullopt` for an empty or isotropic cloud
 *     (eigenvalue gap below `1e-9` of the total variance).
 */
[[nodiscard]] std::optional<double> principal_angle(const Coords& coords);

/**
 * Rigidly rotate the whole drawing about its centroid so its principal axis
 * is horizontal (`Wide`) or vertical (`Tall`); `Auto`, an empty or an
 * isotropic cloud are left unchanged. Mirrors
 * `EditorModel.orient_layout("horizontal" | "vertical")`. An isometry: the
 * overlap count does not change.
 */
[[nodiscard]] Coords orient_coords(Coords coords, Orientation orientation);

}  // namespace rna_layout
