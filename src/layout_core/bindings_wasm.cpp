/**
 * @file bindings_wasm.cpp
 * @brief Flat C ABI over the `rna_layout` core for the WebAssembly build.
 *
 * The web editor reaches the same engine Python reaches through
 * `bindings.cpp`, but over a minimal `extern "C"` surface instead of
 * pybind11/embind: callers own every buffer (allocated with `malloc` on the
 * module heap), so a 5,000-nt layout or check moves zero bytes between the
 * WASM heap and JavaScript. Errors never cross the boundary as exceptions:
 * each entry point returns a negative code and `rl_last_error()` holds the
 * message until the next call.
 *
 * Mirrors the puzzler primary (`plot_coords_puzzler_full`), the overlap
 * checker (`check_overlaps_count`/`check_overlaps_report`) and the whole
 * guaranteed pipeline with its layout options (`layout_guaranteed_native`),
 * including the pseudoknot tier's crossing pairs and routed lines, read
 * back after `rl_layout_guaranteed` with `rl_last_crossing_pairs` /
 * `rl_last_crossing_lines`. The editor's hand edits (`edit.hpp`) follow as
 * `rl_parent_opener` ... `rl_orient_drawing`: they return `rl_edit_failed`
 * (-2) on bad input, since -1 already means the exterior loop.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "rna_layout/edit.hpp"
#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pipeline.hpp"
#include "rna_layout/pseudoknot_engine.hpp"
#include "rna_layout/puzzler.hpp"
#include "rna_layout/reactivity_io.hpp"
#include "rna_layout/structure_io.hpp"
#include "rna_layout/types.hpp"

namespace {

std::string g_last_error;
/// Pair map and crossing data of the most recent successful `rl_layout_guaranteed`.
std::vector<int> g_last_pair_map;
std::vector<std::pair<int, int>> g_last_crossing_pairs;
std::vector<rna_layout::RoutedLine> g_last_crossing_lines;
/// What the most recent successful `rl_parse_structure` read.
rna_layout::io::StructureInput g_parsed;
/// `g_parsed.strand_ends` as text, for `rl_parsed_field`.
std::string g_parsed_strand_ends;
/// The table the most recent successful `rl_parse_reactivity` read.
rna_layout::io::ReactivityData g_reactivity;
/// Lines of text about that table, read back with `rl_reactivity_text`.
enum ReactivityText { row_letters, reader_warnings, alignment_warnings, reactivity_text_count };
std::array<std::string, reactivity_text_count> g_reactivity_text;

int fail(const char* what) {
  g_last_error = what;
  return -1;
}

/// `out_meta[2]` of `rl_layout_guaranteed`: the tier/diagram that answered.
int engine_code(const std::string& engine_name) {
  static const std::vector<std::string> names{
      "empty", "production", "fallback", "circle_plot", "arc_plot", "constructive", "pseudoknot"};
  for (std::size_t code = 0; code < names.size(); ++code) {
    if (names[code] == engine_name) {
      return static_cast<int>(code);
    }
  }
  return -1;
}

/// A negative budget from JavaScript means unbounded.
std::optional<double> budget_or_unbounded(double budget_s) {
  return budget_s < 0.0 ? std::nullopt : std::optional<double>(budget_s);
}

/// What a hand-edit entry point returns on failure (see `rl_last_error`).
constexpr int rl_edit_failed = -2;

/// Run @p call, turning an exception into `rl_edit_failed` with its message kept.
template <typename Call>
int guarded(Call&& call) {
  g_last_error.clear();
  try {
    return call();
  } catch (const std::exception& exc) {
    g_last_error = exc.what();
    return rl_edit_failed;
  }
}

rna_layout::Coords drawing_of(const double* x, const double* y, int n) {
  if (x == nullptr || y == nullptr || n <= 0) {
    throw std::invalid_argument("null or empty drawing");
  }
  return {std::vector<double>(x, x + n), std::vector<double>(y, y + n)};
}

std::vector<int> pairs_of(const int* pair_map, int n) {
  if (pair_map == nullptr || n <= 0) {
    throw std::invalid_argument("null or empty pair map");
  }
  return std::vector<int>(pair_map, pair_map + n);
}

/// Apply @p edit to the drawing in the caller's buffers, in place.
template <typename Edit>
int edit_in_place(double* x, double* y, int n, Edit&& edit) {
  return guarded([&] {
    rna_layout::Coords coords = drawing_of(x, y, n);
    edit(coords);
    std::memcpy(x, coords.x.data(), sizeof(double) * coords.x.size());
    std::memcpy(y, coords.y.data(), sizeof(double) * coords.y.size());
    return n;
  });
}

/// How `rl_parse_reactivity` is told the column of one role.
enum ColumnChoice { sniffed_column, column_at_position, column_by_name };

/// The column of one role: @p choice is (how, position), @p name the header name.
std::optional<rna_layout::io::ColumnRef> column_ref(const int* choice, const char* name) {
  switch (choice[0]) {
    case column_at_position:
      return choice[1];
    case column_by_name:
      return std::string(name);
    default:
      return std::nullopt;
  }
}

/// The reading choices behind the @p choices and @p names of `rl_parse_reactivity`.
rna_layout::io::ColumnSpec column_spec(const int* choices, const char* const* names) {
  rna_layout::io::ColumnSpec spec;
  spec.index = column_ref(choices, names[0]);
  spec.value = column_ref(choices + 2, names[1]);
  spec.error = column_ref(choices + 4, names[2]);
  spec.sequence = column_ref(choices + 6, names[3]);
  spec.delimiter = names[4];
  if (choices[8] >= 0) {
    spec.has_header = choices[8] != 0;
  }
  if (choices[9] != 0) {
    spec.base = choices[10];
  }
  return spec;
}

/// Position of a resolved column, or -1 for a role the file has no column for.
int column_position(const std::optional<rna_layout::io::ColumnRef>& role) {
  return role ? std::get<int>(*role) : -1;
}

/// @p lines joined by line breaks, which none of them holds.
template <typename Lines, typename Text>
std::string joined_lines(const Lines& lines, Text&& text_of) {
  std::string joined;
  bool is_first = true;
  for (const auto& line : lines) {
    joined += is_first ? "" : "\n";
    joined += text_of(line);
    is_first = false;
  }
  return joined;
}

std::string joined_lines(const std::vector<std::string>& lines) {
  return joined_lines(lines, [](const std::string& line) { return line; });
}

}  // namespace

extern "C" {

/// Message of the most recent failure (empty when the last call succeeded).
const char* rl_last_error() { return g_last_error.c_str(); }

/// Length of @p structure, i.e. how many doubles `rl_layout_puzzler` writes.
int rl_structure_length(const char* structure) {
  return structure ? static_cast<int>(std::strlen(structure)) : 0;
}

/**
 * Production primary: `layout_puzzler` with the same knobs as Python's
 * `plot_coords_puzzler_full(structure, allow_flipping, max_config_changes,
 * clearance)`. Writes `n = strlen(structure)` coordinates into the
 * caller-owned @p out_x / @p out_y (each at least `n` doubles).
 *
 * @return `n` on success, `-1` on a malformed structure or engine failure
 *     (see `rl_last_error`).
 */
int rl_layout_puzzler(const char* structure, int allow_flipping, int max_config_changes,
                      double clearance, double* out_x, double* out_y) {
  g_last_error.clear();
  if (structure == nullptr || out_x == nullptr || out_y == nullptr) {
    return fail("rl_layout_puzzler: null argument");
  }
  try {
    rna_layout::PuzzlerOptions opts;
    opts.allow_flipping = allow_flipping != 0;
    opts.max_config_changes = max_config_changes;
    opts.clearance = clearance;
    const rna_layout::Coords coords = rna_layout::layout_puzzler(std::string(structure), opts);
    const int n = static_cast<int>(coords.x.size());
    std::memcpy(out_x, coords.x.data(), sizeof(double) * coords.x.size());
    std::memcpy(out_y, coords.y.data(), sizeof(double) * coords.y.size());
    return n;
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
}

/**
 * Overlap-witness count for one layout (the never-silent gate). Same
 * arguments as Python's `check_overlaps_count`.
 *
 * @return The count (`>= 0`), or `-1` on invalid input (see `rl_last_error`).
 */
int rl_check_overlaps_count(const double* x, const double* y, const int* pair_map, int n,
                            double node_r, double backbone_half_width, double pair_half_width,
                            double tol) {
  g_last_error.clear();
  if (x == nullptr || y == nullptr || pair_map == nullptr || n <= 0) {
    return fail("rl_check_overlaps_count: null or empty input");
  }
  try {
    const rna_layout::overlap::OverlapParams params{node_r, backbone_half_width, pair_half_width,
                                                    tol};
    const rna_layout::overlap::OverlapResult result = rna_layout::overlap::check_overlaps(
        std::vector<double>(x, x + n), std::vector<double>(y, y + n),
        std::vector<int>(pair_map, pair_map + n), params);
    return result.num_overlaps();
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
}

/**
 * Overlap witnesses, flattened: for witness `k`, `out[k*5 + 0..4]` =
 * `(overlap_kind, kind_a, index_a, kind_b, index_b)` where `overlap_kind`
 * follows `OverlapKind` (0 disk_disk, 1 disk_capsule, 2 capsule_capsule)
 * and `kind_a`/`kind_b` follow `PrimKind` (0 bb, 1 nt, 2 pair). At most
 * @p max_witnesses are written; the return value is the TOTAL number found,
 * so a caller that only tints offenders can pass a small buffer and still
 * learn the true count.
 *
 * @return Total witnesses (`>= 0`), or `-1` on invalid input.
 */
int rl_check_overlaps_report(const double* x, const double* y, const int* pair_map, int n,
                             double node_r, double backbone_half_width, double pair_half_width,
                             double tol, int* out, int max_witnesses) {
  g_last_error.clear();
  if (x == nullptr || y == nullptr || pair_map == nullptr || n <= 0) {
    return fail("rl_check_overlaps_report: null or empty input");
  }
  try {
    const rna_layout::overlap::OverlapParams params{node_r, backbone_half_width, pair_half_width,
                                                    tol};
    const rna_layout::overlap::OverlapResult result = rna_layout::overlap::check_overlaps(
        std::vector<double>(x, x + n), std::vector<double>(y, y + n),
        std::vector<int>(pair_map, pair_map + n), params);
    const int total = static_cast<int>(result.witnesses.size());
    const int written = (out == nullptr) ? 0 : (total < max_witnesses ? total : max_witnesses);
    for (int k = 0; k < written; ++k) {
      const rna_layout::overlap::Witness& w = result.witnesses[static_cast<size_t>(k)];
      out[k * 5 + 0] = static_cast<int>(w.kind);
      out[k * 5 + 1] = static_cast<int>(w.id_a.kind);
      out[k * 5 + 2] = w.id_a.index;
      out[k * 5 + 3] = static_cast<int>(w.id_b.kind);
      out[k * 5 + 4] = w.id_b.index;
    }
    return total;
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
}

/**
 * How many routed crossing lines overlap the drawing or an earlier line
 * (`validate.check_routed_lines`). @p lines and @p points are laid out as
 * `rl_last_crossing_lines` writes them: `(i, j, n_points)` per line, then
 * every vertex as `x, y`.
 *
 * @return The number of such lines (`>= 0`), or `-1` on invalid input.
 */
int rl_check_routed_lines(const double* x, const double* y, const int* pair_map, int n,
                          double node_r, double backbone_half_width, double pair_half_width,
                          double tol, const int* lines, const double* points, int n_lines) {
  g_last_error.clear();
  if (x == nullptr || y == nullptr || pair_map == nullptr || n <= 0 || n_lines < 0 ||
      (n_lines > 0 && (lines == nullptr || points == nullptr))) {
    return fail("rl_check_routed_lines: null or empty input");
  }
  try {
    std::vector<rna_layout::RoutedLine> routed;
    std::size_t point = 0;
    for (int k = 0; k < n_lines; ++k) {
      rna_layout::RoutedLine line{lines[3 * k], lines[3 * k + 1], {}};
      for (int v = 0; v < lines[3 * k + 2]; ++v, ++point) {
        line.points.push_back({points[2 * point], points[2 * point + 1]});
      }
      routed.push_back(std::move(line));
    }
    const rna_layout::Coords coords{std::vector<double>(x, x + n), std::vector<double>(y, y + n)};
    const rna_layout::pseudoknot::CleanLines clean = rna_layout::pseudoknot::clean_routed_lines(
        coords, std::vector<int>(pair_map, pair_map + n), routed,
        {node_r, backbone_half_width, pair_half_width, tol});
    return n_lines - static_cast<int>(clean.lines.size());
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
}

/**
 * The guaranteed pipeline with layout options (`layout_guaranteed`), same
 * semantics as Python's `layout_guaranteed_native`. Enums are their integer
 * values: @p exterior 0 auto, 1 line, 2 arc, 3 circle; @p diagram 0
 * standard, 1 circle plot, 2 arc plot; @p orientation 0 auto, 1 wide, 2
 * tall; @p dock_pseudoknots non-zero moves pseudoknot runs next to their
 * partners (`LayoutOptions::dock_pseudoknots`); @p helix_width scales the distance across a
 * pair (`LayoutOptions::helix_width`). A negative budget is unbounded (deterministic);
 * compaction / area-min are the constructive tier's passes (Python's 8 s / 4 s) and
 * @p pseudoknot_budget_s the pseudoknot tier's placement (Python's 2 s).
 * Target geometry is the default scaled to @p node_r (half widths at
 * 0.75 x node_r).
 *
 * Writes `n` coordinates into @p out_x / @p out_y and 11 ints into
 * @p out_meta: `{n, flagged, engine_code (0 empty, 1 production,
 * 2 fallback, 3 circle_plot, 4 arc_plot, 5 constructive, 6 pseudoknot),
 * exterior_used, diagram, num_overlaps, round(node_r * 1000),
 * round(aspect * 1000), n_crossing_pairs, n_crossing_lines,
 * n_routed_points}` (the last three size the buffers of
 * `rl_last_crossing_pairs` / `rl_last_crossing_lines`; all zero outside
 * the pseudoknot tier).
 *
 * @return `n` on success, `-1` on a null argument, an out-of-range enum or
 *     an engine failure (see `rl_last_error`).
 */
int rl_layout_guaranteed(const char* structure, double node_r, int exterior, int diagram,
                         int orientation, int dock_pseudoknots, double helix_width,
                         double postpass_budget_s, double total_budget_s,
                         double compaction_budget_s, double area_min_budget_s,
                         double pseudoknot_budget_s, double* out_x, double* out_y, int* out_meta) {
  g_last_error.clear();
  g_last_pair_map.clear();
  g_last_crossing_pairs.clear();
  g_last_crossing_lines.clear();
  if (structure == nullptr || out_x == nullptr || out_y == nullptr || out_meta == nullptr) {
    return fail("rl_layout_guaranteed: null argument");
  }
  if (exterior < 0 || exterior > 3 || diagram < 0 || diagram > 2 || orientation < 0 ||
      orientation > 2) {
    return fail("rl_layout_guaranteed: exterior, diagram or orientation out of range");
  }
  try {
    rna_layout::LayoutOptions options;
    options.target = rna_layout::params_at_node_r(rna_layout::overlap::OverlapParams{}, node_r);
    options.postpass_budget_s = budget_or_unbounded(postpass_budget_s);
    options.total_budget_s = budget_or_unbounded(total_budget_s);
    // The constructive passes use Python's convention: <= 0 is unbounded.
    options.constructive_budgets = {std::max(compaction_budget_s, 0.0),
                                    std::max(area_min_budget_s, 0.0)};
    options.pseudoknot_budget_s = std::max(pseudoknot_budget_s, 0.0);
    options.exterior = static_cast<rna_layout::Exterior>(exterior);
    options.diagram = static_cast<rna_layout::Diagram>(diagram);
    options.orientation = static_cast<rna_layout::Orientation>(orientation);
    options.dock_pseudoknots = dock_pseudoknots != 0;
    options.helix_width = helix_width;
    const rna_layout::io::Strands strands = rna_layout::io::split_strands(structure);
    rna_layout::LayoutResult result =
        rna_layout::layout_strands(strands.structure, strands.strand_ends, options);
    const int n = static_cast<int>(result.coords.x.size());
    std::memcpy(out_x, result.coords.x.data(), sizeof(double) * result.coords.x.size());
    std::memcpy(out_y, result.coords.y.data(), sizeof(double) * result.coords.y.size());
    std::size_t n_points = 0;
    for (const rna_layout::RoutedLine& line : result.crossing_lines) {
      n_points += line.points.size();
    }
    const int meta[11] = {n,
                          result.flagged ? 1 : 0,
                          engine_code(result.engine_name),
                          static_cast<int>(result.exterior_used),
                          static_cast<int>(result.diagram),
                          result.num_overlaps,
                          static_cast<int>(std::lround(result.node_r * 1000.0)),
                          static_cast<int>(std::lround(result.aspect * 1000.0)),
                          static_cast<int>(result.crossing_pairs.size()),
                          static_cast<int>(result.crossing_lines.size()),
                          static_cast<int>(n_points)};
    std::memcpy(out_meta, meta, sizeof(meta));
    g_last_pair_map = std::move(result.pair_map);
    g_last_crossing_pairs = std::move(result.crossing_pairs);
    g_last_crossing_lines = std::move(result.crossing_lines);
    return n;
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
}

/**
 * The pairs the last `rl_layout_guaranteed` drew as rungs (partner index or
 * `-1`, @p n ints): the structure's pairs minus the pseudoknot tier's
 * crossing pairs, including any it dropped.
 *
 * @return `n`, or `-1` if @p out is null or @p n is not the last layout's length.
 */
int rl_last_pair_map(int* out, int n) {
  if (out == nullptr || n != static_cast<int>(g_last_pair_map.size())) {
    return fail("rl_last_pair_map: null buffer or wrong length");
  }
  std::memcpy(out, g_last_pair_map.data(), sizeof(int) * g_last_pair_map.size());
  return n;
}

/**
 * The straight crossing connectors (PK-B) of the last `rl_layout_guaranteed`:
 * writes up to @p max_pairs `(i, j)` int pairs into @p out (2 ints each).
 *
 * @return The total number of crossing pairs (may exceed @p max_pairs).
 */
int rl_last_crossing_pairs(int* out, int max_pairs) {
  const int total = static_cast<int>(g_last_crossing_pairs.size());
  const int written = out == nullptr ? 0 : std::min(total, max_pairs);
  for (int k = 0; k < written; ++k) {
    out[2 * k] = g_last_crossing_pairs[static_cast<std::size_t>(k)].first;
    out[2 * k + 1] = g_last_crossing_pairs[static_cast<std::size_t>(k)].second;
  }
  return total;
}

/**
 * The routed crossing lines (PK-A) of the last `rl_layout_guaranteed`:
 * writes `(i, j, n_points)` per line into @p out_lines (3 ints each) and
 * every vertex, line after line, as `x, y` into @p out_points (2 doubles
 * each). Size the buffers from `out_meta[9]` (lines) and `out_meta[10]`
 * (points).
 *
 * @return The total number of lines, or `-1` if a buffer is null or too
 *     small (nothing is written then).
 */
int rl_last_crossing_lines(int* out_lines, double* out_points, int max_lines, int max_points) {
  std::size_t n_points = 0;
  for (const rna_layout::RoutedLine& line : g_last_crossing_lines) {
    n_points += line.points.size();
  }
  const int total = static_cast<int>(g_last_crossing_lines.size());
  if (total > max_lines || static_cast<int>(n_points) > max_points ||
      (total > 0 && (out_lines == nullptr || out_points == nullptr))) {
    return fail("rl_last_crossing_lines: buffer null or too small");
  }
  std::size_t point = 0;
  for (int k = 0; k < total; ++k) {
    const rna_layout::RoutedLine& line = g_last_crossing_lines[static_cast<std::size_t>(k)];
    out_lines[3 * k] = line.i;
    out_lines[3 * k + 1] = line.j;
    out_lines[3 * k + 2] = static_cast<int>(line.points.size());
    for (const rna_layout::Vec2& vertex : line.points) {
      out_points[2 * point] = vertex.x;
      out_points[2 * point + 1] = vertex.y;
      ++point;
    }
  }
  return total;
}

/*===========================================================================
 *  Hand edits (`edit.hpp`). Each returns `rl_edit_failed` on bad input.
 *  @p pair_map is the nested one (pseudoknot pairs removed).
 *==========================================================================*/

/// `edit::parent_opener`: the 5' index of the pair around @p index, or -1 (exterior).
int rl_parent_opener(const int* pair_map, int n, int index) {
  return guarded([&] { return rna_layout::edit::parent_opener(pairs_of(pair_map, n), index); });
}

/// `edit::loop_ring` into @p out (room for @p n ints). @return How many were written.
int rl_loop_ring(const int* pair_map, int n, int opener, int* out) {
  return guarded([&] {
    const std::vector<int> ring = rna_layout::edit::loop_ring(pairs_of(pair_map, n), opener);
    std::memcpy(out, ring.data(), sizeof(int) * ring.size());
    return static_cast<int>(ring.size());
  });
}

/// `edit::loop_center` as `x, y` into @p out.
int rl_loop_center(const double* x, const double* y, const int* pair_map, int n, int opener,
                   double* out) {
  return guarded([&] {
    const rna_layout::Vec2 center =
        rna_layout::edit::loop_center(drawing_of(x, y, n), pairs_of(pair_map, n), opener);
    out[0] = center.x;
    out[1] = center.y;
    return 0;
  });
}

/// `edit::swing_limits` as `reference, lowest, highest` into @p out.
int rl_swing_limits(const double* x, const double* y, const int* pair_map, int n, int start,
                    double pivot_x, double pivot_y, double* out) {
  return guarded([&] {
    const rna_layout::edit::Swing swing = rna_layout::edit::swing_limits(
        drawing_of(x, y, n), pairs_of(pair_map, n), {start, {pivot_x, pivot_y}});
    out[0] = swing.reference;
    out[1] = swing.lowest;
    out[2] = swing.highest;
    return 0;
  });
}

/// `edit::rotate_helix` within @p swing (as `rl_swing_limits` wrote it), then
/// `edit::respace_loop` on the helix's loop about the pivot if @p respaces_loop.
int rl_rotate_helix(double* x, double* y, const int* pair_map, int n, int start, double pivot_x,
                    double pivot_y, const double* swing, double angle, int respaces_loop) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    const std::vector<int> pairs = pairs_of(pair_map, n);
    const rna_layout::edit::Hinge hinge{start, {pivot_x, pivot_y}};
    rna_layout::edit::rotate_helix(coords, pairs, hinge, {swing[0], swing[1], swing[2]}, angle);
    if (respaces_loop != 0) {
      rna_layout::edit::respace_loop(coords, pairs, rna_layout::edit::parent_opener(pairs, start),
                                     hinge.pivot);
    }
  });
}

/// `edit::flip_helix`.
int rl_flip_helix(double* x, double* y, const int* pair_map, int n, int start, double pivot_x,
                  double pivot_y) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    rna_layout::edit::flip_helix(coords, pairs_of(pair_map, n), {start, {pivot_x, pivot_y}});
  });
}

/// `edit::move_branch`.
int rl_move_branch(double* x, double* y, const int* pair_map, int n, int start, double dx,
                   double dy, int snaps_to_neighbors) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    rna_layout::edit::move_branch(coords, pairs_of(pair_map, n), start, {dx, dy},
                                  snaps_to_neighbors != 0);
  });
}

/// `edit::translate` of the @p count nucleotides in @p indices.
int rl_translate(double* x, double* y, int n, const int* indices, int count, double dx, double dy) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    rna_layout::edit::translate(coords, std::vector<int>(indices, indices + count), {dx, dy});
  });
}

/// `edit::flip_drawing`.
int rl_flip_drawing(double* x, double* y, int n) {
  return edit_in_place(x, y, n, rna_layout::edit::flip_drawing);
}

/// `edit::scale_drawing`.
int rl_scale_drawing(double* x, double* y, int n, double factor) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    rna_layout::edit::scale_drawing(coords, factor);
  });
}

/// `edit::principal_angle` into @p out. @return 1 when the drawing has a long axis, else 0.
int rl_principal_angle(const double* x, const double* y, int n, double* out) {
  return guarded([&] {
    const std::optional<double> angle = rna_layout::edit::principal_angle(drawing_of(x, y, n));
    *out = angle.value_or(0.0);
    return angle ? 1 : 0;
  });
}

/// `edit::orient_drawing`.
int rl_orient_drawing(double* x, double* y, int n, double target_angle) {
  return edit_in_place(x, y, n, [&](rna_layout::Coords& coords) {
    rna_layout::edit::orient_drawing(coords, target_angle);
  });
}

/**
 * Read structure text (`structure_io.hpp`); the result is then read back
 * field by field with `rl_parsed_field`.
 *
 * @param filename Picks the reader by extension; empty for pasted text,
 *     which is read as dot-bracket / FASTA only.
 * @return 0, or `rl_edit_failed` with the reason in `rl_last_error`.
 */
int rl_parse_structure(const char* text, const char* filename) {
  return guarded([&] {
    const std::string name = filename;
    g_parsed = name.empty() ? rna_layout::io::parse_structure_text(text)
                            : rna_layout::io::parse_structure_file(text, name);
    g_parsed_strand_ends.clear();
    for (const int end : g_parsed.strand_ends) {
      g_parsed_strand_ends += (g_parsed_strand_ends.empty() ? "" : " ") + std::to_string(end);
    }
    return 0;
  });
}

/// One field of the structure last read: 0 name, 1 sequence, 2 structure,
/// 3 the last nucleotide of every strand but the final one, 0-based and
/// space separated (empty when absent or @p field is none of these). Valid
/// until the next read.
const char* rl_parsed_field(int field) {
  const std::string* fields[] = {&g_parsed.name, &g_parsed.sequence, &g_parsed.structure,
                                 &g_parsed_strand_ends};
  return field >= 0 && field < 4 ? fields[field]->c_str() : "";
}

/// `io::strict_pair_map` into @p out (one entry per character). @return The
/// length, or `rl_edit_failed` with the reason in `rl_last_error`.
int rl_strict_pair_map(const char* structure, int* out) {
  return guarded([&] {
    const std::vector<int> pair_map = rna_layout::io::strict_pair_map(structure);
    std::copy(pair_map.begin(), pair_map.end(), out);
    return static_cast<int>(pair_map.size());
  });
}

/**
 * Read a reactivity table (`reactivity_io.hpp`) and keep it for
 * `rl_reactivity_table`, `rl_reactivity_text` and `rl_align_reactivity`.
 *
 * @param source  Name shown in error messages.
 * @param choices Eleven ints. A pair (how, position) for each of the index,
 *     value, error and sequence columns: how is 0 to sniff it, 1 for the
 *     column at `position`, 2 for the column named in @p names. Then
 *     has_header (-1 to sniff), whether a base is stated, and that base.
 * @param names   Five strings: the header name of each of those four columns
 *     (read when its how is 2), then the delimiter (empty to sniff).
 * @return The number of rows, or `rl_edit_failed` with the reason in `rl_last_error`.
 */
int rl_parse_reactivity(const char* text, const char* source, const int* choices,
                        const char* const* names) {
  return guarded([&] {
    g_reactivity = rna_layout::io::parse_reactivity(text, column_spec(choices, names), source);
    g_reactivity_text[row_letters] =
        joined_lines(g_reactivity.letters, [](const auto& entry) { return entry.second; });
    g_reactivity_text[reader_warnings] = joined_lines(g_reactivity.warnings);
    return static_cast<int>(g_reactivity.values.size());
  });
}

/**
 * The table last read.
 *
 * @param out_rows     Three doubles per row, ascending by index: the index,
 *     the value and its standard error; `NaN` for a missing value or no error.
 * @param out_resolved Eight ints saying what the reader decided: the column
 *     of index, value, error and sequence (-1 for none), has_header (-1 when
 *     it did not decide), whether the base is known, that base, and whether
 *     the rows are in line order (a single-column file) instead of indexed.
 * @return The number of rows.
 */
int rl_reactivity_table(double* out_rows, int* out_resolved) {
  for (const auto& [index, value] : g_reactivity.values) {
    const auto error = g_reactivity.errors.find(index);
    *out_rows++ = static_cast<double>(index);
    *out_rows++ = value;
    *out_rows++ = error == g_reactivity.errors.end() ? std::nan("") : error->second;
  }
  const rna_layout::io::ColumnSpec& resolved = g_reactivity.resolved;
  const int decided[] = {column_position(resolved.index),
                         column_position(resolved.value),
                         column_position(resolved.error),
                         column_position(resolved.sequence),
                         resolved.has_header ? static_cast<int>(*resolved.has_header) : -1,
                         resolved.base ? 1 : 0,
                         resolved.base.value_or(0),
                         g_reactivity.is_in_line_order ? 1 : 0};
  std::copy(std::begin(decided), std::end(decided), out_resolved);
  return static_cast<int>(g_reactivity.values.size());
}

/// Lines about the table last read: 0 the sequence letter of each row (empty
/// without a sequence column), 1 the reader's warnings, 2 the warnings of the
/// latest `rl_align_reactivity`. Empty for any other @p which.
const char* rl_reactivity_text(int which) {
  return which >= 0 && which < reactivity_text_count ? g_reactivity_text[which].c_str() : "";
}

/**
 * Fit the table last read to a structure (`io::align_to_structure`).
 *
 * @param sequence   The structure's sequence; empty for none.
 * @param out_values @p length doubles; `NaN` where there is no measurement.
 * @return 0, or `rl_edit_failed` with the reason in `rl_last_error`.
 */
int rl_align_reactivity(int length, const char* sequence, double* out_values) {
  return guarded([&] {
    const rna_layout::io::Alignment alignment =
        rna_layout::io::align_to_structure(g_reactivity, length, sequence);
    std::copy(alignment.values.begin(), alignment.values.end(), out_values);
    g_reactivity_text[alignment_warnings] = joined_lines(alignment.warnings);
    return 0;
  });
}

}  // extern "C"
