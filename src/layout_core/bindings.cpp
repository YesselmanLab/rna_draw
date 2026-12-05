/**
 * @file bindings.cpp
 * @brief pybind11 bindings for the owned `rna_layout` core, exposed to
 *        Python as `rna_draw._layout_core`.
 *
 * Mirrors `src/vienna_layout/bindings.cpp`'s shape (guard -> call -> return
 * `(x, y)`) so the two engines are drop-in comparable from Python, but this
 * module links no ViennaRNA header or symbol at all -- `rna_layout` owns
 * its own pair-table conversion (`pair_table.hpp`) and value types
 * (`types.hpp`).
 *
 * SCOPE (Milestone A step 9, COMPLETE): `layout_turtle` and the full
 * resolver-backed `layout_puzzler` (SIBLING + ANCESTOR + OPTIMIZE, gated
 * independently) are both wired up; `plot_coords_puzzler_full` is the
 * FULL production-config entry point (see its own doc comment).
 * `layout_guaranteed_native` is the shipped layout entry behind
 * `rna_draw.layout.layout_guaranteed` (Phase 2 WP8).
 *
 * `dump_tree` (Milestone A step 4) is PARITY-ONLY instrumentation: it runs
 * the turtle pass + config-tree build + `update_bounding_boxes` and returns
 * the T1 tree/box dump `tests/test_native_parity.py` compares against the
 * vendored oracle's `dump_tree` (`vendor_instrument.c`); no production path
 * calls it.
 */

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <array>
#include <memory>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "rna_layout/batch.hpp"
#include "rna_layout/config_tree.hpp"
#include "rna_layout/constructive_engine.hpp"
#include "rna_layout/debug_dump.hpp"
#include "rna_layout/intersect_tree.hpp"
#include "rna_layout/layout_options.hpp"
#include "rna_layout/overlap_batch.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/pipeline.hpp"
#include "rna_layout/postpass.hpp"
#include "rna_layout/pseudoknot_engine.hpp"
#include "rna_layout/pseudoknot_proximity.hpp"
#include "rna_layout/puzzler.hpp"
#include "rna_layout/reactivity_io.hpp"
#include "rna_layout/render_svg.hpp"
#include "rna_layout/resolve.hpp"
#include "rna_layout/structure_io.hpp"
#include "rna_layout/structure_tree.hpp"
#include "rna_layout/turtle.hpp"

namespace py = pybind11;

namespace {

using CoordVectors = std::pair<std::vector<double>, std::vector<double>>;

/// `dump_tree` calls `make_pair_table` directly (the pair-table overload of
/// the turtle pass, not `layout_turtle(const std::string&)`), so it needs
/// its own copy of the same two guards that overload applies
/// (`turtle.cpp`'s `validate_nonempty`/`validate_no_empty_loop`) -- kept
/// small and duplicated here rather than exposed from `turtle.cpp`, mirroring
/// `src/vienna_layout/bindings.cpp`'s own precedent of duplicating guards on
/// a directly-callable entry point.
void validate_dump_tree_input(const std::string& structure) {
  if (structure.empty()) {
    throw std::invalid_argument("dump_tree requires a non-empty structure");
  }
  if (structure.find("()") != std::string::npos) {
    throw std::invalid_argument(
        "structure contains an empty loop \"()\": not supported by dump_tree");
  }
}

/// Lay out `structure` with the native RNAturtle port; returns `(x, y)`.
/// `rna_layout::layout_turtle` throws `std::invalid_argument` on malformed
/// input, which pybind11 translates to a Python `ValueError` -- the same
/// failure contract `src/vienna_layout/bindings.cpp`'s `plot_coords_turtle`
/// gives (there it is `std::invalid_argument`/`std::runtime_error`, mapped
/// to `ValueError`/`RuntimeError`).
CoordVectors plot_coords_turtle(const std::string& structure) {
  rna_layout::Coords coords = rna_layout::layout_turtle(structure);
  return {std::move(coords.x), std::move(coords.y)};
}

/// `rna_layout::DumpConfigArc`/`DumpConfig`/`DumpLoopBox`/`DumpStemBox` ->
/// the same field-name `py::dict` shape the vendored oracle's
/// `vendor_instrument.c` JSON dump uses, so `test_native_parity.py`
/// compares both sides without a native/vendored-specific code path.
py::object to_python(const rna_layout::DumpTreeNode& node) {
  py::dict entry;
  entry["id"] = node.id;
  entry["parent_id"] = node.parent_id;
  entry["loop_start"] = node.loop_start;
  entry["stem_start"] = node.stem_start;

  entry["cfg"] = py::none();
  if (node.cfg.has_value()) {
    py::list arcs;
    for (const rna_layout::DumpConfigArc& arc : node.cfg->arcs) {
      py::dict arc_dict;
      arc_dict["segments"] = arc.segments;
      arc_dict["angle"] = arc.angle;
      arcs.append(std::move(arc_dict));
    }
    py::dict cfg;
    cfg["radius"] = node.cfg->radius;
    cfg["min_radius"] = node.cfg->min_radius;
    cfg["default_radius"] = node.cfg->default_radius;
    cfg["arcs"] = std::move(arcs);
    entry["cfg"] = std::move(cfg);
  }

  entry["lbox"] = py::none();
  if (node.lbox.has_value()) {
    py::dict lbox;
    lbox["cx"] = node.lbox->cx;
    lbox["cy"] = node.lbox->cy;
    lbox["r"] = node.lbox->r;
    entry["lbox"] = std::move(lbox);
  }

  entry["sbox"] = py::none();
  if (node.sbox.has_value()) {
    py::dict sbox;
    sbox["ax"] = node.sbox->ax;
    sbox["ay"] = node.sbox->ay;
    sbox["bx"] = node.sbox->bx;
    sbox["by"] = node.sbox->by;
    sbox["cx"] = node.sbox->cx;
    sbox["cy"] = node.sbox->cy;
    sbox["ex"] = node.sbox->ex;
    sbox["ey"] = node.sbox->ey;
    sbox["bulge_count"] = node.sbox->bulge_count;
    sbox["bulge_dist"] = node.sbox->bulge_dist;
    entry["sbox"] = std::move(sbox);
  }

  return std::move(entry);
}

/// Run the turtle pass + config-tree build + `update_bounding_boxes` on
/// `structure` and return the T1 tree/box dump as a `list[dict]` (see
/// `to_python`). Mirrors `RNApuzzler.c:421-476`'s setup through
/// `updateBoundingBoxes` -- everything up to (not including) the resolver.
/// Named distinctly from `rna_layout::dump_tree` (which this calls,
/// qualified) -- this one is the Python-facing entry point, registered
/// below as `_layout_core.dump_tree`.
py::list dump_config_tree_binding(const std::string& structure, double paired, double unpaired) {
  validate_dump_tree_input(structure);
  const std::vector<int> pair_table = rna_layout::make_pair_table(structure);
  const rna_layout::TurtleLayout turtle =
      rna_layout::run_turtle_layout(pair_table, paired, unpaired);
  const double bulge_dist = rna_layout::stem_bulge_distance(unpaired);

  std::unique_ptr<rna_layout::TreeNode> tree = rna_layout::build_config_tree(
      pair_table, turtle.base_info, turtle.configs, turtle.coords, bulge_dist);
  rna_layout::update_bounding_boxes(*tree, paired, unpaired);

  py::list result;
  for (const rna_layout::DumpTreeNode& node : rna_layout::dump_tree(*tree)) {
    result.append(to_python(node));
  }
  return result;
}

/// Run the turtle pass + config-tree build + `update_bounding_boxes` on
/// `structure` and return the T0 tree's full intersection detection set
/// (Milestone A step 5) as a `list[tuple[int, int, str]]`, matching the
/// vendored oracle's `dump_detections` JSON shape (`vendor_instrument.c`'s
/// `rnadraw_oracle_dump_detections`) field-for-field so
/// `tests/test_native_parity.py` can compare both sides directly.
py::list dump_detections_binding(const std::string& structure, double paired, double unpaired,
                                 double clearance) {
  validate_dump_tree_input(structure);
  const std::vector<int> pair_table = rna_layout::make_pair_table(structure);
  const rna_layout::TurtleLayout turtle =
      rna_layout::run_turtle_layout(pair_table, paired, unpaired);
  const double bulge_dist = rna_layout::stem_bulge_distance(unpaired);

  std::unique_ptr<rna_layout::TreeNode> tree = rna_layout::build_config_tree(
      pair_table, turtle.base_info, turtle.configs, turtle.coords, bulge_dist);
  rna_layout::update_bounding_boxes(*tree, paired, unpaired);

  py::list result;
  for (const rna_layout::Detection& detection :
       rna_layout::detect_intersections(*tree, clearance)) {
    result.append(py::make_tuple(detection.node1_id, detection.node2_id,
                                 rna_layout::intersection_type_to_string(detection.type)));
  }
  return result;
}

/// `layout_puzzler` with `check_sibling`/`check_ancestor`/`optimize` forced
/// false -- the Python-facing entry point for the resolver-off
/// finalization path (Milestone A step 6), so
/// `tests/test_native_parity.py` can call it without constructing a
/// `PuzzlerOptions` binding (not yet exposed; the resolver-on path is a
/// later Milestone A step). `check_exterior`/`allow_flipping`/`clearance`
/// stay at `rna_layout::PuzzlerOptions`'s own defaults, matching the
/// vendored oracle's `plot_coords_puzzler_resolver_off` counterpart
/// (`src/vienna_layout/bindings.cpp`).
CoordVectors plot_coords_puzzler_resolver_off(const std::string& structure) {
  rna_layout::PuzzlerOptions opts;
  opts.check_sibling = false;
  opts.check_ancestor = false;
  opts.optimize = false;
  rna_layout::Coords coords = rna_layout::layout_puzzler(structure, opts);
  return {std::move(coords.x), std::move(coords.y)};
}

/// `layout_puzzler` with `check_sibling` forced true and
/// `check_ancestor`/`optimize` forced false -- the Python-facing entry
/// point for the SIBLING-only resolver path (Milestone A step 7), so
/// `tests/test_native_parity.py` can call it without constructing a
/// `PuzzlerOptions` binding. `check_exterior`/`allow_flipping`/`clearance`/
/// `max_config_changes` stay at `rna_layout::PuzzlerOptions`'s own
/// defaults, matching the vendored oracle's
/// `plot_coords_puzzler_sibling_only` counterpart
/// (`src/vienna_layout/bindings.cpp`).
CoordVectors plot_coords_puzzler_sibling_only(const std::string& structure) {
  rna_layout::PuzzlerOptions opts;
  opts.check_sibling = true;
  opts.check_ancestor = false;
  opts.optimize = false;
  rna_layout::Coords coords = rna_layout::layout_puzzler(structure, opts);
  return {std::move(coords.x), std::move(coords.y)};
}

/// `layout_puzzler` with `check_sibling`/`check_ancestor` both forced true
/// and `optimize` forced false -- the Python-facing entry point for the
/// SIBLING+ANCESTOR resolver path (Milestone A step 8), so
/// `tests/test_native_parity.py` can call it without constructing a
/// `PuzzlerOptions` binding. `check_exterior`/`allow_flipping`/`clearance`/
/// `max_config_changes` stay at `rna_layout::PuzzlerOptions`'s own
/// defaults, matching the vendored oracle's
/// `plot_coords_puzzler_sibling_ancestor` counterpart
/// (`src/vienna_layout/bindings.cpp`).
CoordVectors plot_coords_puzzler_sibling_ancestor(const std::string& structure) {
  rna_layout::PuzzlerOptions opts;
  opts.check_sibling = true;
  opts.check_ancestor = true;
  opts.optimize = false;
  rna_layout::Coords coords = rna_layout::layout_puzzler(structure, opts);
  return {std::move(coords.x), std::move(coords.y)};
}

/// `layout_puzzler` with `check_sibling`/`check_ancestor`/`optimize`/
/// `check_exterior` all left at `PuzzlerOptions`'s own defaults (`true`) --
/// the Milestone A step 9 FULL production-config entry point, exposing the
/// same three resolver levers `rna_draw.layout.production` actually calls
/// on the vendored side (`_vienna_layout.plot_coords_puzzler_opts`):
/// `allow_flipping`, `max_config_changes` (`<= 0` -> the engine's own
/// 25000 default), and `clearance`. `PuzzlerOptions{}`'s defaults already
/// reproduce the vendored `vrna_plot_options_puzzler()`'s defaults
/// field-for-field (see `puzzler.hpp`'s file header), so this is the
/// native counterpart of the vendored oracle's `plot_coords_puzzler_opts`
/// -- and, transitively, of the SHIPPED production pipeline
/// (`rna_draw.layout.production`), which calls that same vendored entry
/// point at a sequence of clearance values.
CoordVectors plot_coords_puzzler_full(const std::string& structure, bool allow_flipping,
                                      int max_config_changes, double clearance) {
  rna_layout::PuzzlerOptions opts;
  opts.allow_flipping = allow_flipping;
  opts.max_config_changes = max_config_changes;
  opts.clearance = clearance;
  rna_layout::Coords coords = rna_layout::layout_puzzler(structure, opts);
  return {std::move(coords.x), std::move(coords.y)};
}

/// `(x, y, ok)` per `plot_coords_puzzler_batch` element: `ok = false` marks
/// a per-element failure (mirrors `rna_layout::BatchResult`; the error
/// message itself is not marshalled -- `NativePuzzlerEngine`'s Python-side
/// `EngineError` contract only needs the pass/fail bit, not the C++
/// exception text) -- SPEED lever B1 (`.claude/plans/current-plan-speed.md`).
using BatchResultTuple = std::tuple<std::vector<double>, std::vector<double>, bool>;

/// Parallel batch counterpart of `plot_coords_puzzler_full`: same three
/// resolver levers (`allow_flipping`/`max_config_changes`/`clearance`),
/// applied uniformly to every element of @p structures, fanned out over
/// `num_threads` worker threads (`rna_layout::layout_puzzler_batch`,
/// `batch.hpp`). Releases the GIL around the whole parallel region -- the
/// C++ work is pure and thread-safe (see that file's header); only this
/// function's own marshalling touches Python, before/after the release.
/// PER-ELEMENT failure isolation: a malformed structure's exception is
/// caught inside `layout_puzzler_batch` and reported as `ok = false` for
/// that element only, never raised here.
std::vector<BatchResultTuple> plot_coords_puzzler_batch(const std::vector<std::string>& structures,
                                                        bool allow_flipping, int max_config_changes,
                                                        double clearance, int num_threads) {
  rna_layout::PuzzlerOptions opts;
  opts.allow_flipping = allow_flipping;
  opts.max_config_changes = max_config_changes;
  opts.clearance = clearance;

  std::vector<rna_layout::BatchResult> results;
  {
    py::gil_scoped_release release_gil;
    results = rna_layout::layout_puzzler_batch(structures, opts, num_threads);
  }

  std::vector<BatchResultTuple> out;
  out.reserve(results.size());
  for (rna_layout::BatchResult& result : results) {
    out.emplace_back(std::move(result.coords.x), std::move(result.coords.y), result.ok);
  }
  return out;
}

/// `rna_layout::ChangeTraceEntry` -> the same field-name `py::dict` shape
/// the vendored oracle's `vendor_instrument.c` change-trace JSON dump uses
/// (Milestone A step 7's change-trace parity gate), so
/// `tests/test_native_parity.py` compares both sides without a
/// native/vendored-specific code path.
py::object to_python(const rna_layout::ChangeTraceEntry& entry) {
  py::dict result;
  result["node_id"] = entry.node_id;
  result["type"] = rna_layout::intersection_type_to_string(entry.type);
  result["deltas"] = entry.deltas;
  result["accepted"] = entry.accepted;
  return std::move(result);
}

/// Run the turtle pass + config-tree build + `update_bounding_boxes` +
/// `check_and_fix_intersections` (SIBLING on always; ANCESTOR on iff
/// @p check_ancestor -- Milestone A steps 7-8) on `structure`, and return
/// the ORDERED sequence of config-change decisions the resolver made (the
/// `dump_change_trace` parity seam) as a `list[dict]`. Mirrors
/// `plot_coords_puzzler_sibling_only`/`plot_coords_puzzler_sibling_ancestor`'s
/// pipeline but exposes the resolver's internal decisions rather than only
/// the final coordinates.
py::list dump_change_trace_binding(const std::string& structure, double paired, double unpaired,
                                   double clearance, int max_config_changes, bool check_ancestor) {
  validate_dump_tree_input(structure);
  const std::vector<int> pair_table = rna_layout::make_pair_table(structure);
  const rna_layout::TurtleLayout turtle =
      rna_layout::run_turtle_layout(pair_table, paired, unpaired);
  const double bulge_dist = rna_layout::stem_bulge_distance(unpaired);

  std::unique_ptr<rna_layout::TreeNode> tree = rna_layout::build_config_tree(
      pair_table, turtle.base_info, turtle.configs, turtle.coords, bulge_dist);
  rna_layout::update_bounding_boxes(*tree, paired, unpaired);

  rna_layout::PuzzlerOptions opts;
  opts.paired = paired;
  opts.unpaired = unpaired;
  opts.clearance = clearance;
  opts.check_sibling = true;
  opts.check_ancestor = check_ancestor;
  opts.optimize = false;

  rna_layout::ResolverState state;
  state.max_config_changes = max_config_changes <= 0 ? 25000 : max_config_changes;
  rna_layout::check_and_fix_intersections(tree.get(), opts, state);

  py::list result;
  for (const rna_layout::ChangeTraceEntry& entry : state.trace) {
    result.append(to_python(entry));
  }
  return result;
}

/// `(kind, kind_a, idx_a, kind_b, idx_b, separation, overlap_depth)`, all
/// string fields matching `rna_draw.overlap`'s own `OverlapKind.value` /
/// `PrimitiveId.kind` strings exactly (`kind_str`, `overlap_check.hpp`).
using WitnessTuple = std::tuple<std::string, std::string, int, std::string, int, double, double>;

/// One `WitnessTuple` per witness, in checker order.
std::vector<WitnessTuple> witnesses_to_tuples(
    const std::vector<rna_layout::overlap::Witness>& witnesses) {
  std::vector<WitnessTuple> out;
  out.reserve(witnesses.size());
  for (const rna_layout::overlap::Witness& witness : witnesses) {
    out.emplace_back(rna_layout::overlap::kind_str(witness.kind),
                     rna_layout::overlap::kind_str(witness.id_a.kind), witness.id_a.index,
                     rna_layout::overlap::kind_str(witness.id_b.kind), witness.id_b.index,
                     witness.separation, witness.overlap_depth);
  }
  return out;
}

/// Fast-path overlap-count entry point for the C++ overlap-checker twin
/// (`.claude/plans/current-plan-checker.md`): builds an `OverlapParams`
/// from the flat scalar arguments and returns only the total witness
/// count -- the differential harness's `cpp_count` (`tests/
/// test_overlap_native_parity.py`). Mirrors `rna_draw.overlap.
/// check_overlaps(...).num_overlaps`; raises `ValueError` (via pybind11's
/// `std::invalid_argument` translation) on malformed input, matching
/// `_validate_inputs`'s contract (PLAN-CRITIC R2).
int check_overlaps_count_binding(const std::vector<double>& x, const std::vector<double>& y,
                                 const std::vector<int>& pair_map, double node_r,
                                 double backbone_half_width, double pair_half_width, double tol) {
  const rna_layout::overlap::OverlapParams params{node_r, backbone_half_width, pair_half_width,
                                                  tol};
  return rna_layout::overlap::check_overlaps(x, y, pair_map, params).num_overlaps();
}

/// Full witness-report entry point: every field the differential harness
/// needs to build its witness-key set and compare separation/depth within
/// `WITNESS_TOL` (`tests/test_overlap_native_parity.py`). Returns one
/// `WitnessTuple` per witness.
std::vector<WitnessTuple> check_overlaps_report_binding(const std::vector<double>& x,
                                                        const std::vector<double>& y,
                                                        const std::vector<int>& pair_map,
                                                        double node_r, double backbone_half_width,
                                                        double pair_half_width, double tol) {
  const rna_layout::overlap::OverlapParams params{node_r, backbone_half_width, pair_half_width,
                                                  tol};
  return witnesses_to_tuples(rna_layout::overlap::check_overlaps(x, y, pair_map, params).witnesses);
}

/// Parallel batch counterpart, GIL released around the parallel region
/// (mirrors `plot_coords_puzzler_batch`'s pattern): checks every structure
/// in @p xs/@p ys/@p pair_maps for overlaps, one thread pool fanned out
/// over the whole batch -- the throughput lever `benchmarks/
/// qc_throughput.py` measures against a plain Python loop over
/// `rna_draw.overlap.check_overlaps`. `half_width_factor=0.75` reproduces
/// `pipeline_qc.py`'s `0.75 * node_r` convention.
std::vector<int> check_overlaps_batch_binding(const std::vector<std::vector<double>>& xs,
                                              const std::vector<std::vector<double>>& ys,
                                              const std::vector<std::vector<int>>& pair_maps,
                                              const std::vector<double>& node_rs,
                                              double half_width_factor, double tol,
                                              int num_threads) {
  py::gil_scoped_release release_gil;
  return rna_layout::overlap::check_overlaps_batch(xs, ys, pair_maps, node_rs, half_width_factor,
                                                   tol, num_threads);
}

/*===========================================================================
 *  structure_tree (Phase 2 WP2): dicts shaped like the golden fixture
 *  `tests/resources/golden_port/structure_tree.json`, so
 *  `tests/test_structure_tree_parity.py` compares them with `==`.
 *==========================================================================*/

namespace st = rna_layout::structure_tree;

py::object pair_to_python(const std::optional<st::Pair>& pair) {
  if (!pair) {
    return py::none();
  }
  return py::cast(std::vector<int>{pair->first, pair->second});
}

py::object branch_to_python(const std::optional<st::Branch>& branch) {
  if (!branch) {
    return py::none();
  }
  py::dict out;
  out["closing_pair"] = pair_to_python(branch->closing_pair);
  out["start"] = branch->start;
  out["end"] = branch->end;
  return out;
}

py::dict loop_to_python(const st::Loop& loop) {
  py::list children;
  for (const st::Branch& branch : loop.children) {
    children.append(branch_to_python(branch));
  }
  py::dict out;
  out["closing_pair"] = pair_to_python(loop.closing_pair);
  out["members"] = loop.members;
  out["children"] = children;
  return out;
}

/// `{"loops": [...], "enclosing_pairs": [...]}` for one structure.
py::dict structure_tree_summary_binding(const std::string& structure) {
  const st::StructureTree tree = st::build_structure_tree(rna_layout::make_pair_map(structure));
  py::list loops;
  for (const st::Loop& loop : tree.loops) {
    loops.append(loop_to_python(loop));
  }
  py::list enclosing;
  for (const std::vector<st::Pair>& stack : tree.enclosing_pairs) {
    py::list pairs;
    for (const st::Pair& pair : stack) {
      pairs.append(pair_to_python(pair));
    }
    enclosing.append(pairs);
  }
  py::dict out;
  out["loops"] = loops;
  out["enclosing_pairs"] = enclosing;
  return out;
}

/// One `lca` fixture row: `{ka, kb, loop, branch_a, branch_b}`.
py::dict lca_binding(const std::string& structure, int ka, int kb) {
  const st::StructureTree tree = st::build_structure_tree(rna_layout::make_pair_map(structure));
  const st::LcaResult lca = st::lca_loop_and_branches(tree, ka, kb);
  py::dict out;
  out["ka"] = ka;
  out["kb"] = kb;
  out["loop"] = pair_to_python(lca.loop->closing_pair);
  out["branch_a"] = branch_to_python(lca.branch_a);
  out["branch_b"] = branch_to_python(lca.branch_b);
  return out;
}

/// `(depth, loop_dict)` for the stem opening at `(i, j)`.
std::pair<int, py::dict> collapse_stem_binding(const std::string& structure, int i, int j) {
  const st::StructureTree tree = st::build_structure_tree(rna_layout::make_pair_map(structure));
  const auto [depth, bottom] = st::collapse_stem(tree, st::Pair{i, j});
  return {depth, loop_to_python(*bottom)};
}

/// `remove_overlaps` (Phase 2 WP3): flat checker scalars in, a dict out
/// shaped for `tests/test_postpass_parity.py`. GIL released: pure C++.
py::dict remove_overlaps_binding(const std::vector<double>& x, const std::vector<double>& y,
                                 const std::vector<int>& pair_map, double node_r,
                                 double backbone_half_width, double pair_half_width, double tol,
                                 int max_moves, std::optional<double> time_budget_s) {
  rna_layout::postpass::PostPassConfig config;
  config.params = {node_r, backbone_half_width, pair_half_width, tol};
  config.max_moves = max_moves;
  config.time_budget_s = time_budget_s;
  rna_layout::postpass::PostPassResult result;
  {
    py::gil_scoped_release release_gil;
    result = rna_layout::postpass::remove_overlaps(rna_layout::Coords{x, y}, pair_map, config);
  }
  py::dict out;
  out["x"] = result.coords.x;
  out["y"] = result.coords.y;
  out["before"] = result.overlaps_before;
  out["after"] = result.overlaps_after;
  out["moves"] = result.moves_applied;
  out["trace"] = result.trace;
  return out;
}

/// One option name -> enum table; the index is the enumerator's value.
template <typename Enum, std::size_t N>
Enum option_from_name(const std::string& name, const std::array<const char*, N>& names,
                      const char* option) {
  for (std::size_t index = 0; index < N; ++index) {
    if (name == names[index]) {
      return static_cast<Enum>(index);
    }
  }
  throw std::invalid_argument(std::string("unknown ") + option + ": " + name);
}

constexpr std::array<const char*, 4> exterior_names{"auto", "line", "arc", "circle"};
constexpr std::array<const char*, 3> diagram_names{"standard", "circle_plot", "arc_plot"};
constexpr std::array<const char*, 3> orientation_names{"auto", "wide", "tall"};

/// The string options `layout_guaranteed_native` takes, as enums.
struct LayoutOptionNames {
  std::string exterior;
  std::string diagram;
  std::string orientation;
};

/// The wall-clock budgets `layout_guaranteed_native` takes; `None` = unbounded.
struct BudgetArgs {
  std::optional<double> postpass_s;
  std::optional<double> total_s;
  std::optional<double> compaction_s;
  std::optional<double> area_min_s;
  std::optional<double> pseudoknot_s;
  /// Not time budgets: `LayoutOptions::postpass_max_witnesses`, `::tighten_loops`.
  std::optional<int> postpass_max_witnesses;
  bool tighten_loops = true;
};

/// Python-side constructive budgets (`None` = unbounded) as the engine's
/// `<= 0` convention.
rna_layout::constructive::ConstructiveBudgets constructive_budgets(
    std::optional<double> compaction_s, std::optional<double> area_min_s) {
  return {compaction_s.value_or(0.0), area_min_s.value_or(0.0)};
}

/// `[(i, j, points), ...]` with `points = [(x, y), ...]` (Python's `RoutedLine`).
py::list routed_lines_to_py(const std::vector<rna_layout::RoutedLine>& lines) {
  py::list out;
  for (const rna_layout::RoutedLine& line : lines) {
    py::list points;
    for (const rna_layout::Vec2& point : line.points) {
      points.append(py::make_tuple(point.x, point.y));
    }
    out.append(py::make_tuple(line.i, line.j, points));
  }
  return out;
}

/// `[(i, j, length), ...]` (Python's `Stem`).
py::list stems_to_py(const std::vector<rna_layout::pseudoknot::Stem>& stems) {
  py::list out;
  for (const rna_layout::pseudoknot::Stem& stem : stems) {
    out.append(py::make_tuple(stem.i, stem.j, stem.length));
  }
  return out;
}

std::vector<rna_layout::pseudoknot::Stem> stems_from_py(
    const std::vector<std::tuple<int, int, int>>& stems) {
  std::vector<rna_layout::pseudoknot::Stem> out;
  for (const auto& [i, j, length] : stems) {
    out.push_back({i, j, length});
  }
  return out;
}

/// The `LayoutOptions` of the `layout_guaranteed_native` arguments: target
/// geometry = the default `OverlapParams` rescaled to @p node_r (half widths
/// keep their 0.75 ratio); a budget of `None` is unbounded.
rna_layout::LayoutOptions options_from_args(double node_r, const BudgetArgs& budgets) {
  rna_layout::LayoutOptions options;
  options.target = rna_layout::params_at_node_r(rna_layout::overlap::OverlapParams{}, node_r);
  options.postpass_budget_s = budgets.postpass_s;
  options.postpass_max_witnesses = budgets.postpass_max_witnesses;
  options.tighten_loops = budgets.tighten_loops;
  options.total_budget_s = budgets.total_s;
  options.constructive_budgets = constructive_budgets(budgets.compaction_s, budgets.area_min_s);
  options.pseudoknot_budget_s = budgets.pseudoknot_s.value_or(0.0);
  return options;
}

/// `layout_guaranteed` (Phase 2 WP4-WP7). Returns the dict
/// `rna_draw.layout.layout_guaranteed` converts to its `LayoutResult`.
py::dict layout_guaranteed_binding(const std::string& structure, double node_r,
                                   const BudgetArgs& budgets, const LayoutOptionNames& names) {
  rna_layout::LayoutOptions options = options_from_args(node_r, budgets);
  options.exterior =
      option_from_name<rna_layout::Exterior>(names.exterior, exterior_names, "exterior");
  options.diagram = option_from_name<rna_layout::Diagram>(names.diagram, diagram_names, "diagram");
  options.orientation = option_from_name<rna_layout::Orientation>(names.orientation,
                                                                  orientation_names, "orientation");
  rna_layout::LayoutResult result;
  {
    py::gil_scoped_release release_gil;
    if (structure.find_first_of("+&") == std::string::npos) {
      result = rna_layout::layout_guaranteed(structure, options);
    } else {
      const rna_layout::io::Strands strands = rna_layout::io::split_strands(structure);
      result = rna_layout::layout_strands(strands.structure, strands.strand_ends, options);
    }
  }
  py::dict out;
  out["x"] = result.coords.x;
  out["y"] = result.coords.y;
  out["node_r"] = result.node_r;
  out["flagged"] = result.flagged;
  out["engine_name"] = result.engine_name;
  out["num_overlaps"] = result.num_overlaps;
  out["witnesses"] = witnesses_to_tuples(result.witnesses);
  out["pair_map"] = result.pair_map;
  out["exterior_used"] = exterior_names[static_cast<std::size_t>(result.exterior_used)];
  out["diagram"] = diagram_names[static_cast<std::size_t>(result.diagram)];
  out["aspect"] = result.aspect;
  out["crossing_pairs"] = result.crossing_pairs;
  out["crossing_lines"] = routed_lines_to_py(result.crossing_lines);
  return out;
}

/// `layout_pseudoknot` with every stage (`PseudoknotTrace`): the parsed
/// pairs and stems, the nested split, the nested layout, the biased
/// coordinates, the placement and the assembled result.
constexpr std::array<const char*, 7> color_names{"base", "paired", "element", "position",
                                                 "data", "strand", "plain"};
constexpr std::array<const char*, 4> style_names{"disks", "rings", "letters", "trace"};

/// What `render_figure` draws, as Python passes it.
struct FigureArgs {
  std::string structure;  ///< Dot-bracket; `+` or `&` separates strands.
  std::string sequence;
  std::string color;
  std::string style;
  std::vector<double> values;
  bool dark = false;
  std::string background;
  int number_every = rna_layout::render::number_by_length;
  int number_start = 1;
  bool dock_pseudoknots = false;  ///< `LayoutOptions::dock_pseudoknots`.
  double helix_width = 1.0;       ///< `LayoutOptions::helix_width`.
};

/**
 * Pseudoknot pairs the layout could not route around the drawing are still
 * pairs of the structure: they join `crossing_pairs`, drawn straight, as the
 * editor shows them.
 */
void add_left_out_pairs(rna_layout::LayoutResult& layout, const std::string& structure) {
  if (layout.engine_name != "pseudoknot") {
    return;
  }
  std::set<int> drawn;
  for (const auto& [i, j] : layout.crossing_pairs) {
    drawn.insert({i, j});
  }
  for (const rna_layout::RoutedLine& line : layout.crossing_lines) {
    drawn.insert({line.i, line.j});
  }
  const std::vector<int> pair_map = rna_layout::bracket_pair_map(structure);
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    const int j = pair_map[static_cast<std::size_t>(i)];
    if (j > i && layout.pair_map[static_cast<std::size_t>(i)] != j && drawn.count(i) == 0 &&
        drawn.count(j) == 0) {
      layout.crossing_pairs.emplace_back(i, j);
    }
  }
}

/// Lay out and draw one figure: `(svg, flagged, engine_name, num_overlaps)`.
py::tuple render_figure_binding(const FigureArgs& args, const LayoutOptionNames& names) {
  namespace render = rna_layout::render;
  const rna_layout::io::Strands strands =
      rna_layout::io::split_strands(args.structure, args.sequence);
  rna_layout::LayoutOptions layout_options;
  layout_options.exterior =
      option_from_name<rna_layout::Exterior>(names.exterior, exterior_names, "exterior");
  layout_options.diagram =
      option_from_name<rna_layout::Diagram>(names.diagram, diagram_names, "diagram");
  layout_options.orientation = option_from_name<rna_layout::Orientation>(
      names.orientation, orientation_names, "orientation");
  layout_options.dock_pseudoknots = args.dock_pseudoknots;
  layout_options.helix_width = args.helix_width;
  render::FigureOptions figure;
  figure.color = option_from_name<render::ColorMode>(args.color, color_names, "color");
  figure.style = option_from_name<render::NucleotideStyle>(args.style, style_names, "style");
  figure.dark = args.dark;
  figure.background = args.background;
  figure.values = args.values;
  figure.strand_ends = strands.strand_ends;
  figure.number_every = args.number_every;
  figure.number_start = args.number_start;
  // An unmatched bracket is refused: the layout would draw it as unpaired.
  (void)rna_layout::io::strict_pair_map(strands.structure);
  rna_layout::LayoutResult layout;
  std::string svg;
  {
    py::gil_scoped_release release_gil;
    layout = rna_layout::layout_strands(strands.structure, strands.strand_ends, layout_options);
    add_left_out_pairs(layout, strands.structure);
    svg = render::render_svg(layout, strands.sequence, figure);
  }
  return py::make_tuple(svg, layout.flagged, layout.engine_name, layout.num_overlaps);
}

py::dict pseudoknot_stages_binding(const std::string& structure, double node_r,
                                   const BudgetArgs& budgets) {
  const rna_layout::LayoutOptions options = options_from_args(node_r, budgets);
  rna_layout::pseudoknot::PseudoknotTrace trace;
  rna_layout::LayoutResult result;
  {
    py::gil_scoped_release release_gil;
    result = rna_layout::pseudoknot::layout_pseudoknot(structure, options, &trace);
  }
  py::dict out;
  out["pairs"] = trace.pairs;
  out["stems"] = stems_to_py(trace.stems);
  out["retained"] = stems_to_py(trace.retained);
  out["crossing"] = stems_to_py(trace.crossing);
  out["nested"] = trace.nested;
  out["nested_engine_name"] = trace.nested_result.engine_name;
  out["nested_x"] = trace.nested_result.coords.x;
  out["nested_y"] = trace.nested_result.coords.y;
  out["nested_node_r"] = trace.nested_result.node_r;
  out["nested_flagged"] = trace.nested_result.flagged;
  out["biased_x"] = trace.biased.x;
  out["biased_y"] = trace.biased.y;
  out["pk_b_pairs"] = trace.placement.pk_b_pairs;
  out["pk_a_lines"] = routed_lines_to_py(trace.placement.pk_a_lines);
  out["unplaced"] = stems_to_py(trace.placement.unplaced);
  out["x"] = result.coords.x;
  out["y"] = result.coords.y;
  out["node_r"] = result.node_r;
  out["flagged"] = result.flagged;
  out["num_overlaps"] = result.num_overlaps;
  out["pair_map"] = result.pair_map;
  out["crossing_pairs"] = result.crossing_pairs;
  out["crossing_lines"] = routed_lines_to_py(result.crossing_lines);
  return out;
}

/// `curl_exterior_onto_arc` with explicit geometry (parity: Python's
/// `arc_compact.curl_exterior_onto_arc` with `_BASE_STEP = base_step`).
CoordVectors curl_exterior_binding(std::vector<double> x, std::vector<double> y,
                                   const std::vector<int>& pair_map,
                                   const rna_layout::CurlParams& params) {
  if (x.size() != y.size() || x.size() != pair_map.size()) {
    throw std::invalid_argument("curl_exterior_onto_arc: x, y and pair_map lengths differ");
  }
  rna_layout::Coords curled = rna_layout::curl_exterior_onto_arc(
      rna_layout::Coords{std::move(x), std::move(y)}, pair_map, params);
  return {std::move(curled.x), std::move(curled.y)};
}

/// `orient_coords` by name (parity: `EditorModel.orient_layout`).
CoordVectors orient_binding(std::vector<double> x, std::vector<double> y,
                            const std::string& orientation) {
  if (x.size() != y.size()) {
    throw std::invalid_argument("orient_coords: x and y lengths differ");
  }
  rna_layout::Coords oriented = rna_layout::orient_coords(
      rna_layout::Coords{std::move(x), std::move(y)},
      option_from_name<rna_layout::Orientation>(orientation, orientation_names, "orientation"));
  return {std::move(oriented.x), std::move(oriented.y)};
}

/// `EscalatingClearanceEngine(levels).layout` (the post-pass fixture's input).
CoordVectors escalating_layout_binding(const std::string& structure,
                                       const std::vector<double>& levels) {
  rna_layout::Coords coords;
  {
    py::gil_scoped_release release_gil;
    coords = rna_layout::escalating_layout(structure, levels);
  }
  return {std::move(coords.x), std::move(coords.y)};
}

/*---------------------------------------------------------------------------
 *  Constructive engine dumps (WP6, tests/test_constructive_parity.py)
 *--------------------------------------------------------------------------*/

namespace cn = rna_layout::constructive;

py::tuple py_pair(st::Pair pair) { return py::make_tuple(pair.first, pair.second); }

py::tuple py_coords(const rna_layout::Coords& coords) { return py::make_tuple(coords.x, coords.y); }

py::list py_steps(const std::vector<cn::PassStep>& steps) {
  py::list out;
  for (const cn::PassStep& step : steps) {
    out.append(py::make_tuple(step.opener, step.value, step.accepted));
  }
  return out;
}

/// Every cache of one envelope pass, keyed by `(i, j)` like `ReachCache`
/// (C++ fills more lateral/degree-2 entries than Python's lazy calls: the
/// parity test compares on Python's keys).
py::dict envelope_binding(const std::string& structure, double margin_scale) {
  const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const cn::Envelope envelope(tree, cn::DrawSpacing{}, margin_scale);
  py::dict branch_reach;
  py::dict lateral_reach;
  py::dict loop_packing;
  py::dict degree2_pinned;
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    if (pair_map[i] <= i) {
      continue;
    }
    const st::Pair pair{i, pair_map[i]};
    if (envelope.has_branch_reach(pair)) {
      branch_reach[py_pair(pair)] = envelope.branch_reach(pair);
    }
    try {
      lateral_reach[py_pair(pair)] = envelope.lateral_reach(pair);
    } catch (const std::out_of_range&) {
      // Not a branch the envelope ever asked about.
    }
    if (const cn::LoopPacking* packing = envelope.loop_packing(pair)) {
      loop_packing[py_pair(pair)] = py::make_tuple(packing->radius, packing->angles);
    }
    if (envelope.has_degree2_entry(pair)) {
      degree2_pinned[py_pair(pair)] = envelope.degree2_pinned(pair);
    }
  }
  py::dict out;
  out["branch_reach"] = branch_reach;
  out["lateral_reach"] = lateral_reach;
  out["loop_packing"] = loop_packing;
  out["degree2_pinned"] = degree2_pinned;
  return out;
}

/// `_build_verified` then `_compact_or_keep` with every intermediate.
py::dict constructive_stages_binding(const std::string& structure,
                                     const cn::ConstructiveBudgets& budgets) {
  const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const cn::SoundLayout sound = cn::build_verified(tree, pair_map, structure);
  cn::ShrinkTrace trace;
  const rna_layout::Coords chosen = cn::compact_or_keep(sound, pair_map, budgets, &trace);
  py::dict out;
  out["margin_scale"] = sound.envelope.margin_scale();
  out["sound"] = py_coords(sound.coords);
  out["area_min_steps"] = py_steps(trace.area_min);
  out["rotated"] = py_coords(trace.rotated);
  out["rotated_compaction_steps"] = py_steps(trace.rotated_compaction);
  out["rotated_compacted"] = py_coords(trace.rotated_compacted);
  out["plain_compaction_steps"] = py_steps(trace.plain_compaction);
  out["plain_compacted"] = py_coords(trace.plain_compacted);
  out["chosen"] = py_coords(chosen);
  return out;
}

}  // namespace

PYBIND11_MODULE(_layout_core, m) {
  m.doc() =
      "Owned modern-C++ port of RNApuzzler/RNAturtle's layout core "
      "(rna_layout namespace). Exposes both the turtle-base engine and the "
      "full resolver-backed puzzler engine (SIBLING + ANCESTOR + OPTIMIZE); "
      "parity-only for now -- not yet wired into rna_draw's production "
      "engine selection (Milestone A step 10). No ViennaRNA header/runtime "
      "dependency.";

  m.def("plot_coords_turtle", &plot_coords_turtle, py::arg("structure"),
        "Lay out a dot-bracket structure with the native RNAturtle port; "
        "returns (x, y).");

  // Named to match the parity-oracle instrumentation seam
  // (`.claude/plans/current-plan.md`'s "Parity oracle harness"): an alias
  // of `plot_coords_turtle`, since turtle has no separate pre-tree dump
  // point -- it terminates before any tree is ever built.
  m.def("dump_turtle", &plot_coords_turtle, py::arg("structure"),
        "T0 turtle-coordinate dump for parity testing against the vendored "
        "oracle's dump_turtle; identical to plot_coords_turtle.");

  m.def("dump_tree", &dump_config_tree_binding, py::arg("structure"), py::arg("paired") = 35.0,
        py::arg("unpaired") = 25.0,
        "T1 config-tree/bounding-box dump (post update_bounding_boxes, "
        "pre-resolver) for parity testing against the vendored oracle's "
        "dump_tree; list[dict], one entry per tree node in DFS pre-order "
        "(id == its index; parent_id == -1 for the root).");

  m.def("dump_detections", &dump_detections_binding, py::arg("structure"), py::arg("paired") = 35.0,
        py::arg("unpaired") = 25.0, py::arg("clearance") = 1.0,
        "The full intersection detection set over the T0 tree (Milestone A "
        "step 5) for parity testing against the vendored oracle's "
        "dump_detections; list[tuple[int, int, str]] of (node1_id, "
        "node2_id, type).");

  m.def("plot_coords_puzzler_resolver_off", &plot_coords_puzzler_resolver_off, py::arg("structure"),
        "Lay out a dot-bracket structure with the native RNApuzzler port, "
        "resolver disabled (check_sibling/check_ancestor/optimize all "
        "false; Milestone A step 6) -- for parity testing against the "
        "vendored oracle's plot_coords_puzzler_resolver_off. Returns (x, y).");

  m.def("plot_coords_puzzler_sibling_only", &plot_coords_puzzler_sibling_only, py::arg("structure"),
        "Lay out a dot-bracket structure with the native RNApuzzler port, "
        "SIBLING intersection resolver only (check_sibling true, "
        "check_ancestor/optimize false; Milestone A step 7) -- for parity "
        "testing against the vendored oracle's "
        "plot_coords_puzzler_sibling_only. Returns (x, y).");

  m.def("plot_coords_puzzler_sibling_ancestor", &plot_coords_puzzler_sibling_ancestor,
        py::arg("structure"),
        "Lay out a dot-bracket structure with the native RNApuzzler port, "
        "SIBLING + ANCESTOR intersection resolvers (check_sibling/"
        "check_ancestor both true, optimize false; Milestone A step 8) -- "
        "for parity testing against the vendored oracle's "
        "plot_coords_puzzler_sibling_ancestor. Returns (x, y).");

  m.def("plot_coords_puzzler_full", &plot_coords_puzzler_full, py::arg("structure"),
        py::arg("allow_flipping") = false, py::arg("max_config_changes") = 0,
        py::arg("clearance") = 1.0,
        "Lay out a dot-bracket structure with the native RNApuzzler port, "
        "ALL THREE resolver stages on (SIBLING + ANCESTOR + OPTIMIZE; "
        "Milestone A step 9 -- the FULL production config, matching "
        "PuzzlerOptions{}'s own defaults) -- for parity testing against "
        "the vendored oracle's plot_coords_puzzler_opts, and transitively "
        "against the shipped production pipeline "
        "(rna_draw.layout.production). Exposes the same three resolver "
        "levers: allow_flipping, max_config_changes (<= 0 uses the "
        "engine's default), and clearance. Returns (x, y).");

  m.def("dump_change_trace", &dump_change_trace_binding, py::arg("structure"),
        py::arg("paired") = 35.0, py::arg("unpaired") = 25.0, py::arg("clearance") = 1.0,
        py::arg("max_config_changes") = 25000, py::arg("check_ancestor") = false,
        "The ordered sequence of config-change decisions the resolver made "
        "(SIBLING always on; ANCESTOR on iff check_ancestor -- Milestone A "
        "steps 7-8) for parity testing against the vendored oracle's "
        "dump_change_trace; list[dict] of (node_id, type, deltas, "
        "accepted).");

  m.def("plot_coords_puzzler_batch", &plot_coords_puzzler_batch, py::arg("structures"),
        py::arg("allow_flipping") = false, py::arg("max_config_changes") = 0,
        py::arg("clearance") = 1.0, py::arg("num_threads") = 0,
        "Parallel batch counterpart of plot_coords_puzzler_full (SPEED lever "
        "B1): lays out every structure in `structures` with the same three "
        "resolver levers, fanned out over a std::thread pool (num_threads "
        "<= 0 uses hardware_concurrency()), GIL released around the whole "
        "parallel region. Returns one (x, y, ok) tuple per input structure, "
        "same order; ok=False marks a per-element failure (e.g. a malformed "
        "structure) without aborting the rest of the batch.");

  m.def("check_overlaps_count", &check_overlaps_count_binding, py::arg("x"), py::arg("y"),
        py::arg("pair_map"), py::arg("node_r") = 10.0, py::arg("backbone_half_width") = 7.5,
        py::arg("pair_half_width") = 7.5, py::arg("tol") = 1e-6,
        "C++ overlap-checker twin (fast path): total overlap-witness count "
        "for one layout, mirroring rna_draw.overlap.check_overlaps(...)."
        "num_overlaps exactly (verified by tests/test_overlap_native_parity.py). "
        "Raises ValueError on malformed input (mismatched/empty lengths, "
        "asymmetric pair_map), matching _validate_inputs's contract.");

  m.def("check_overlaps_report", &check_overlaps_report_binding, py::arg("x"), py::arg("y"),
        py::arg("pair_map"), py::arg("node_r") = 10.0, py::arg("backbone_half_width") = 7.5,
        py::arg("pair_half_width") = 7.5, py::arg("tol") = 1e-6,
        "C++ overlap-checker twin: full witness report for one layout as "
        "list[tuple[kind, kind_a, idx_a, kind_b, idx_b, separation, "
        "overlap_depth]] -- the differential-parity harness's witness-key "
        "and coordinate comparison input (tests/test_overlap_native_parity.py). "
        "Same raise contract as check_overlaps_count.");

  m.def("check_overlaps_batch", &check_overlaps_batch_binding, py::arg("xs"), py::arg("ys"),
        py::arg("pair_maps"), py::arg("node_rs"), py::arg("half_width_factor") = 0.75,
        py::arg("tol") = 1e-6, py::arg("num_threads") = 0,
        "Parallel batch overlap-witness counts (the QC-throughput lever, "
        "benchmarks/qc_throughput.py): one count per structure, "
        "half_width_factor * node_rs[i] reproducing pipeline_qc.py's "
        "0.75 * node_r convention, fanned out over a std::thread pool with "
        "the GIL released. A malformed structure yields -1 for that "
        "element only, never raises out of the batch.");

  m.def("structure_tree_summary", &structure_tree_summary_binding, py::arg("structure"),
        "C++ port of rna_draw.layout.structure_tree.build_structure_tree: "
        "{'loops': [{closing_pair, members, children}], 'enclosing_pairs': "
        "[[pair, ...] per nucleotide]}, loops in Python creation order "
        "(exterior last). Pairs are [i, j] lists, the exterior's closing_pair "
        "is None. Raises ValueError on a malformed or pseudoknotted structure.");

  m.def("lca_loop_and_branches", &lca_binding, py::arg("structure"), py::arg("ka"), py::arg("kb"),
        "C++ port of structure_tree.lca_loop_and_branches: {ka, kb, loop "
        "(closing pair or None), branch_a, branch_b (dict or None)}.");

  m.def("collapse_stem", &collapse_stem_binding, py::arg("structure"), py::arg("i"), py::arg("j"),
        "C++ port of structure_tree.collapse_stem from the stem opening at "
        "(i, j): (depth, loop dict). Raises IndexError if (i, j) closes no loop.");

  m.def("remove_overlaps", &remove_overlaps_binding, py::arg("x"), py::arg("y"),
        py::arg("pair_map"), py::arg("node_r") = 8.0, py::arg("backbone_half_width") = 6.0,
        py::arg("pair_half_width") = 6.0, py::arg("tol") = 1e-6, py::arg("max_moves") = 40,
        py::arg("time_budget_s") = py::none(),
        "C++ port of rna_draw.layout.postpass.remove_overlaps (defaults = "
        "PostPassConfig()): dict(x, y, before, after, moves, trace), trace "
        "identical to PostPassResult.trace. Raises ValueError on malformed "
        "input (length mismatch, non-nested pair_map).");

  m.def(
      "layout_guaranteed_native",
      [](const std::string& structure, double node_r, std::optional<double> postpass_budget_s,
         std::optional<double> total_budget_s, const std::string& exterior,
         const std::string& diagram, const std::string& orientation,
         std::optional<double> compaction_budget_s, std::optional<double> area_min_budget_s,
         std::optional<double> pseudoknot_budget_s, std::optional<int> postpass_max_witnesses,
         bool tighten_loops) {
        return layout_guaranteed_binding(
            structure, node_r,
            {postpass_budget_s, total_budget_s, compaction_budget_s, area_min_budget_s,
             pseudoknot_budget_s, postpass_max_witnesses, tighten_loops},
            {exterior, diagram, orientation});
      },
      py::arg("structure"), py::arg("node_r") = 10.0, py::arg("postpass_budget_s") = 2.0,
      py::arg("total_budget_s") = 6.0, py::arg("exterior") = "auto",
      py::arg("diagram") = "standard", py::arg("orientation") = "auto",
      py::arg("compaction_budget_s") = cn::compaction_time_budget_s,
      py::arg("area_min_budget_s") = cn::area_min_time_budget_s,
      py::arg("pseudoknot_budget_s") = 2.0, py::arg("postpass_max_witnesses") = py::none(),
      py::arg("tighten_loops") = true,
      "layout_guaranteed (production, constructive, pseudoknot and "
      "circle-fallback tiers) with the WP5 "
      "layout options: exterior='auto'|'line'|'arc'|'circle', "
      "diagram='standard'|'circle_plot'|'arc_plot', orientation='auto'|'wide'|"
      "'tall'. Returns dict(x, y, node_r, flagged, engine_name, num_overlaps, "
      "witnesses=[(kind, kind_a, idx_a, kind_b, idx_b, separation, "
      "overlap_depth)], pair_map, exterior_used, diagram, aspect, crossing_pairs, "
      "crossing_lines=[(i, j, [(x, y), ...])]). A budget of None is "
      "unbounded (deterministic); total_budget_s bounds Auto's curl attempts; "
      "compaction/area_min budgets are the constructive tier's passes; "
      "pseudoknot_budget_s bounds the crossing placement; "
      "postpass_max_witnesses skips the Line post-pass on dirtier layouts "
      "(None = always repair; Python's value was 20); tighten_loops=False "
      "skips pulling stretched loops back in (Python did not).");

  m.def(
      "pseudoknot_stages",
      [](const std::string& structure, double node_r, std::optional<double> postpass_budget_s,
         std::optional<double> compaction_budget_s, std::optional<double> area_min_budget_s,
         std::optional<double> pseudoknot_budget_s) {
        return pseudoknot_stages_binding(
            structure, node_r,
            {postpass_budget_s, std::nullopt, compaction_budget_s, area_min_budget_s,
             pseudoknot_budget_s, std::nullopt, /*tighten_loops=*/false});
      },
      py::arg("structure"), py::arg("node_r") = 10.0, py::arg("postpass_budget_s") = py::none(),
      py::arg("compaction_budget_s") = py::none(), py::arg("area_min_budget_s") = py::none(),
      py::arg("pseudoknot_budget_s") = py::none(),
      "C++ port of pseudoknot.engine.layout_pseudoknot with every stage: dict("
      "pairs, stems, retained, crossing (stems as (i, j, length)), nested, "
      "nested_engine_name, nested_x/y, nested_node_r, nested_flagged, "
      "biased_x/y, pk_b_pairs, pk_a_lines, unplaced, x, y, node_r, flagged, "
      "num_overlaps, pair_map, crossing_pairs, crossing_lines). Budgets "
      "default to unbounded; loops are not tightened (as in Python). Raises ValueError on an "
      "unsupported character.");

  m.def(
      "pseudoknot_bias",
      [](std::vector<double> x, std::vector<double> y, const std::vector<int>& base_pair_map,
         const std::vector<std::tuple<int, int, int>>& crossing_stems, double node_r) {
        const rna_layout::Coords biased = rna_layout::pseudoknot::bias_crossing_proximity(
            rna_layout::Coords{std::move(x), std::move(y)}, base_pair_map,
            stems_from_py(crossing_stems),
            rna_layout::params_at_node_r(rna_layout::overlap::OverlapParams{}, node_r));
        return CoordVectors{biased.x, biased.y};
      },
      py::arg("x"), py::arg("y"), py::arg("base_pair_map"), py::arg("crossing_stems"),
      py::arg("node_r") = 10.0,
      "C++ port of pseudoknot.proximity.bias_crossing_proximity: (x, y).");

  m.def(
      "pseudoknot_place_crossings",
      [](std::vector<double> x, std::vector<double> y, const std::vector<int>& base_pair_map,
         const std::vector<std::tuple<int, int, int>>& crossing_stems, double node_r) {
        const rna_layout::Coords coords{std::move(x), std::move(y)};
        const rna_layout::pseudoknot::PlacementResult placement =
            rna_layout::pseudoknot::place_crossings(
                {&coords, &base_pair_map,
                 rna_layout::params_at_node_r(rna_layout::overlap::OverlapParams{}, node_r)},
                stems_from_py(crossing_stems));
        py::dict out;
        out["pk_b_pairs"] = placement.pk_b_pairs;
        out["pk_a_lines"] = routed_lines_to_py(placement.pk_a_lines);
        out["unplaced"] = stems_to_py(placement.unplaced);
        return out;
      },
      py::arg("x"), py::arg("y"), py::arg("base_pair_map"), py::arg("crossing_stems"),
      py::arg("node_r") = 10.0,
      "C++ port of pseudoknot.placement.place_crossings (no deadline): dict("
      "pk_b_pairs, pk_a_lines, unplaced).");

  m.def(
      "constructive_layout",
      [](const std::string& structure, std::optional<double> compaction_budget_s,
         std::optional<double> area_min_budget_s) {
        rna_layout::Coords coords;
        {
          py::gil_scoped_release release_gil;
          coords =
              cn::layout(structure, constructive_budgets(compaction_budget_s, area_min_budget_s));
        }
        return CoordVectors{std::move(coords.x), std::move(coords.y)};
      },
      py::arg("structure"), py::arg("compaction_budget_s") = cn::compaction_time_budget_s,
      py::arg("area_min_budget_s") = cn::area_min_time_budget_s,
      "C++ port of ConstructiveEngine().layout: (x, y). Raises RuntimeError "
      "(EngineError) with Python's message wherever Python raises. A budget "
      "of None is unbounded (deterministic).");

  m.def("constructive_envelope", &envelope_binding, py::arg("structure"),
        py::arg("margin_scale") = 1.0,
        "The constructive envelope's caches for one margin scale: dict("
        "branch_reach, lateral_reach, loop_packing={(i, j): (radius, angles)}, "
        "degree2_pinned), keyed by (i, j). Raises RuntimeError if a packer gives up.");

  m.def(
      "constructive_stages",
      [](const std::string& structure, std::optional<double> compaction_budget_s,
         std::optional<double> area_min_budget_s) {
        return constructive_stages_binding(
            structure, constructive_budgets(compaction_budget_s, area_min_budget_s));
      },
      py::arg("structure"), py::arg("compaction_budget_s") = py::none(),
      py::arg("area_min_budget_s") = py::none(),
      "_build_verified + _compact_or_keep with every intermediate: dict("
      "margin_scale, sound, area_min_steps, rotated, rotated_compaction_steps, "
      "rotated_compacted, plain_compaction_steps, plain_compacted, chosen); "
      "coordinates are (x, y), steps (opener, value, accepted). Unscaled.");

  m.def(
      "curl_exterior_onto_arc",
      [](std::vector<double> x, std::vector<double> y, const std::vector<int>& pair_map,
         double psi_total, double domain_spread, double base_step) {
        rna_layout::CurlParams params;
        params.psi_total = psi_total;
        params.domain_spread = domain_spread;
        params.base_step = base_step;
        return curl_exterior_binding(std::move(x), std::move(y), pair_map, params);
      },
      py::arg("x"), py::arg("y"), py::arg("pair_map"),
      py::arg("psi_total") = rna_layout::arc_psi_total, py::arg("domain_spread") = 2.4,
      py::arg("base_step") = 24.0,
      "C++ port of arc_compact.curl_exterior_onto_arc with the lone-base step "
      "as an argument: (x, y).");

  m.def("orient_coords", &orient_binding, py::arg("x"), py::arg("y"), py::arg("orientation"),
        "Rotate the drawing about its centroid so its principal axis is "
        "horizontal ('wide') or vertical ('tall'); 'auto' is a no-op: (x, y).");

  m.def(
      "choose_exterior",
      [](int n_domains, double line_aspect, bool arc_clean, bool circle_clean) {
        const rna_layout::Exterior shape =
            rna_layout::choose_exterior(n_domains, line_aspect, arc_clean, circle_clean);
        return std::string(exterior_names[static_cast<std::size_t>(shape)]);
      },
      py::arg("n_domains"), py::arg("line_aspect"), py::arg("arc_clean"), py::arg("circle_clean"),
      "The WP1 Auto exterior rule: 'line', 'arc' or 'circle'.");

  m.def("escalating_layout", &escalating_layout_binding, py::arg("structure"),
        py::arg("levels") = rna_layout::production_clearance_ladder,
        "C++ port of EscalatingClearanceEngine(levels).layout (default "
        "PRODUCTION_CLEARANCE_LADDER): (x, y). Raises RuntimeError "
        "(EngineError) on a pseudoknot, an empty loop, or a failed puzzler call.");

  m.def(
      "render_figure",
      [](const std::string& structure, const std::string& sequence, const std::string& color,
         const std::string& style, const std::vector<double>& values, bool dark,
         const std::string& background, int number_every, int number_start,
         const std::string& exterior, const std::string& diagram, const std::string& orientation,
         bool dock_pseudoknots, double helix_width) {
        return render_figure_binding({structure, sequence, color, style, values, dark, background,
                                      number_every, number_start, dock_pseudoknots, helix_width},
                                     {exterior, diagram, orientation});
      },
      py::arg("structure"), py::arg("sequence") = "", py::arg("color") = "base",
      py::arg("style") = "disks", py::arg("values") = std::vector<double>{},
      py::arg("dark") = false, py::arg("background") = "",
      py::arg("number_every") = rna_layout::render::number_by_length, py::arg("number_start") = 1,
      py::arg("exterior") = "auto", py::arg("diagram") = "standard",
      py::arg("orientation") = "auto", py::arg("dock_pseudoknots") = false,
      py::arg("helix_width") = 1.0,
      "Lay out a structure and draw it as SVG: (svg, flagged, engine_name, "
      "num_overlaps). '+' or '&' in the structure separates strands. "
      "color='base'|'paired'|'element'|'position'|'data'|'strand'|'plain', "
      "style='disks'|'rings'|'letters'|'trace'; values are per nucleotide "
      "(NaN = missing); number_every=-1 picks the interval from the length, 0 "
      "draws no numbers. Raises ValueError on input that cannot be drawn.");

  m.def(
      "parse_structure_file",
      [](const std::string& text, const std::string& filename) {
        const rna_layout::io::StructureInput input =
            rna_layout::io::parse_structure_file(text, filename);
        (void)rna_layout::io::strict_pair_map(input.structure);  // a bracket with no partner
        // Strands come back the way `figure` takes them: a '+' after each strand's last nucleotide.
        std::string structure = input.structure;
        std::string sequence = input.sequence;
        for (auto end = input.strand_ends.rbegin(); end != input.strand_ends.rend(); ++end) {
          structure.insert(static_cast<std::size_t>(*end) + 1, "+");
          if (!sequence.empty()) {
            sequence.insert(static_cast<std::size_t>(*end) + 1, "+");
          }
        }
        return std::make_tuple(structure, sequence, input.name);
      },
      py::arg("text"), py::arg("filename"),
      "Read dot-bracket / FASTA, .ct or .bpseq text, picked by the filename's "
      "extension: (structure, sequence, name), the last two empty when absent; "
      "strands are separated by '+'. Raises ValueError when the text is none of "
      "these or a bracket has no partner.");

  using rna_layout::io::ColumnSpec;
  using rna_layout::io::ReactivityData;
  py::class_<ColumnSpec>(m, "ReactivityColumns",
                         "Column roles and reading choices of a reactivity file; a field left "
                         "None (or an empty delimiter) is sniffed. Columns are 0-based "
                         "positions or header names.")
      .def(py::init<>())
      .def_readwrite("index", &ColumnSpec::index)
      .def_readwrite("value", &ColumnSpec::value)
      .def_readwrite("error", &ColumnSpec::error)
      .def_readwrite("sequence", &ColumnSpec::sequence)
      .def_readwrite("delimiter", &ColumnSpec::delimiter)
      .def_readwrite("has_header", &ColumnSpec::has_header)
      .def_readwrite("base", &ColumnSpec::base);
  py::class_<ReactivityData>(m, "ReactivityTable",
                             "A reactivity file as read, keyed by its own indices (line order "
                             "from 0 when is_in_line_order). A missing value is NaN.")
      .def(py::init<>())
      .def_readwrite("values", &ReactivityData::values)
      .def_readwrite("errors", &ReactivityData::errors)
      .def_readwrite("letters", &ReactivityData::letters)
      .def_readwrite("resolved", &ReactivityData::resolved)
      .def_readwrite("is_in_line_order", &ReactivityData::is_in_line_order)
      .def_readwrite("warnings", &ReactivityData::warnings);

  m.def("parse_reactivity", &rna_layout::io::parse_reactivity, py::arg("text"), py::arg("columns"),
        py::arg("source"),
        "Read a reactivity (SHAPE/DMS) table, still in the file's own numbering. "
        "Raises ValueError when the text cannot be understood.");
  m.def(
      "align_reactivity",
      [](const ReactivityData& table, int length, const std::string& sequence) {
        const rna_layout::io::Alignment alignment =
            rna_layout::io::align_to_structure(table, length, sequence);
        return std::make_tuple(alignment.values, alignment.warnings);
      },
      py::arg("table"), py::arg("length"), py::arg("sequence"),
      "Fit a reactivity table to a structure of `length` nucleotides, cross-checked "
      "against `sequence` unless it is empty: (values, warnings), a value NaN where "
      "there is no measurement. Raises ValueError when the table does not fit.");
}
