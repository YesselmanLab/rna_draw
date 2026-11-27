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
 * `rl_last_crossing_lines`.
 */
#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pipeline.hpp"
#include "rna_layout/puzzler.hpp"
#include "rna_layout/types.hpp"

namespace {

std::string g_last_error;
/// Crossing data of the most recent successful `rl_layout_guaranteed`.
std::vector<std::pair<int, int>> g_last_crossing_pairs;
std::vector<rna_layout::RoutedLine> g_last_crossing_lines;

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
 * The guaranteed pipeline with layout options (`layout_guaranteed`), same
 * semantics as Python's `layout_guaranteed_native`. Enums are their integer
 * values: @p exterior 0 auto, 1 line, 2 arc, 3 circle; @p diagram 0
 * standard, 1 circle plot, 2 arc plot; @p orientation 0 auto, 1 wide, 2
 * tall. A negative budget is unbounded (deterministic); compaction /
 * area-min are the constructive tier's passes (Python's 8 s / 4 s) and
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
                         int orientation, double postpass_budget_s, double total_budget_s,
                         double compaction_budget_s, double area_min_budget_s,
                         double pseudoknot_budget_s, double* out_x, double* out_y, int* out_meta) {
  g_last_error.clear();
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
    rna_layout::LayoutResult result = rna_layout::layout_guaranteed(structure, options);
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
    g_last_crossing_pairs = std::move(result.crossing_pairs);
    g_last_crossing_lines = std::move(result.crossing_lines);
    return n;
  } catch (const std::exception& exc) {
    return fail(exc.what());
  }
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

}  // extern "C"
