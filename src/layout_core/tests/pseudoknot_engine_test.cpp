// ctest: `rna_layout::pseudoknot` engine (`pseudoknot_engine.hpp`) and the
// pipeline's tier 3, port of `rna_draw/layout/pseudoknot/engine.py` and
// `pipeline._try_pseudoknot`. Mirrors `tests/test_pseudoknot_engine.py`,
// `tests/test_pseudoknot_time_budget.py` (budget as a parameter) and
// `tests/test_pseudoknot_pipeline.py`, plus the mockup check: the `pk` scene
// of `.claude/mockups/web_editor_scenes.json` (raw Python
// `layout_pseudoknot` output, coordinates rounded to 2 decimals) must be
// reproduced -- x, y, pairs, routed lines and overlap count.

#include "rna_layout/pseudoknot_engine.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "constructive_test_helpers.hpp"
#include "rna_layout/pseudoknot_docking.hpp"
#include "rna_layout/pseudoknot_validate.hpp"

using namespace rna_layout;              // NOLINT(google-build-using-namespace)
using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using overlap::OverlapParams;
using overlap::Primitive;
using rna_layout::test::expect_true;

namespace {

constexpr const char* h_type = "((((....[[[[....))))....]]]]";
constexpr const char* kissing_loop = "((((..[[..))))((((..]]..))))";
constexpr const char* nested_inside_pk = "((((...((((....))))...[[[[....))))....]]]]";
constexpr const char* two_crossings = "((([[[)))]]](((<<<)))>>>";
constexpr const char* bug1_rung_vs_line = "((([[[[.....<<{]]]]))).>>}";
constexpr const char* bug1_line_vs_rung_2 = "..<<<...[..(..>>>.]...{...).........}";
constexpr const char* bug1_line_vs_rung_3 = ".<<<<..[[(>>>>]]....{{{{).....}}}}";
constexpr double large_structure_budget_s = 8.0;
/// The mockup stores coordinates rounded to 2 decimals.
constexpr double mockup_tolerance = 0.005 + 1e-6;

LayoutOptions unbounded() {
  LayoutOptions options;
  options.postpass_budget_s = std::nullopt;
  options.total_budget_s = std::nullopt;
  options.pseudoknot_budget_s = 0.0;
  return options;
}

/// Independent oracle (`_full_layout_is_clean`): the drawn pair map is
/// checker-clean and every routed line clears the layout and every other line.
bool full_layout_is_clean(const LayoutResult& result) {
  const OverlapParams params = params_at_node_r(OverlapParams{}, result.node_r);
  const Coords& coords = result.coords;
  if (!overlap::check_overlaps(coords.x, coords.y, result.pair_map, params).passed()) {
    return false;
  }
  const std::vector<Primitive> primitives =
      overlap::build_primitives(coords.x, coords.y, result.pair_map, params);
  std::vector<std::vector<overlap::Capsule>> all_caps;
  for (std::size_t uid = 0; uid < result.crossing_lines.size(); ++uid) {
    all_caps.push_back(polyline_capsules(result.crossing_lines[uid], params.pair_half_width,
                                         static_cast<int>(uid)));
  }
  for (std::size_t uid = 0; uid < all_caps.size(); ++uid) {
    std::vector<Primitive> others = primitives;
    for (std::size_t other = 0; other < all_caps.size(); ++other) {
      if (other != uid) {
        others.insert(others.end(), all_caps[other].begin(), all_caps[other].end());
      }
    }
    for (const overlap::Capsule& segment : all_caps[uid]) {
      if (!capsule_is_clean(segment, others, result.pair_map, params.tol)) {
        return false;
      }
    }
  }
  return true;
}

void test_fixtures() {
  for (const char* structure : {h_type, kissing_loop, nested_inside_pk, two_crossings,
                                bug1_rung_vs_line, bug1_line_vs_rung_2, bug1_line_vs_rung_3}) {
    const LayoutResult result = layout_pseudoknot(structure, unbounded());
    const std::string label(structure);
    expect_true(result.coords.x.size() == label.size() && result.coords.y.size() == label.size(),
                "every nucleotide placed: " + label);
    expect_true(full_layout_is_clean(result), "never a silent overlap: " + label);
    expect_true(result.engine_name == "pseudoknot", "engine name: " + label);
    expect_true(result.flagged || result.crossing_lines.empty(),
                "unflagged implies no routed line: " + label);
  }
  const LayoutResult two = layout_pseudoknot(two_crossings, unbounded());
  expect_true(!two.crossing_pairs.empty() || !two.crossing_lines.empty(),
              "two crossings: the scenario draws a crossing element");
}

void test_clean_routed_lines() {
  const Coords square{{0.0, 1000.0, 0.0, 1000.0}, {0.0, 0.0, 1000.0, 1000.0}};
  const RoutedLine line_a{0, 1, {{0.0, 0.0}, {50.0, 0.0}}};
  const RoutedLine line_b{2, 3, {{0.0, 0.0}, {50.0, 0.0}}};
  const CleanLines dropped = clean_routed_lines(square, {-1, -1, -1, -1}, {line_a, line_b}, {});
  expect_true(dropped.lines.size() == 1 && dropped.lines[0].i == 0 && dropped.dropped_any,
              "clean_routed_lines: drops a line overlapping an earlier one");
  const Coords row{{0.0, 1000.0, 2000.0, 3000.0}, {0.0, 0.0, 0.0, 0.0}};
  const RoutedLine first{0, 1, {{0.0, 0.0}, {1000.0, 0.0}}};
  const RoutedLine second{2, 3, {{2000.0, 0.0}, {3000.0, 0.0}}};
  const CleanLines kept = clean_routed_lines(row, {-1, -1, -1, -1}, {first, second}, {});
  expect_true(kept.lines.size() == 2 && !kept.dropped_any,
              "clean_routed_lines: keeps mutually clean lines");
}

void test_pk_free_and_round_trip() {
  const LayoutResult free = layout_pseudoknot("((((....))))", unbounded());
  expect_true(free.crossing_pairs.empty() && free.crossing_lines.empty() && !free.flagged,
              "pk-free input has no crossings");
  const int n = 28;
  const std::vector<Stem> retained{{0, 19, 4}};
  for (const std::string& garbage : {"([)]" + std::string(n - 4, '.'), std::string(n, '.')}) {
    bool raised = false;
    try {
      assert_round_trip(n, retained, garbage);
    } catch (const EngineError&) {
      raised = true;
    }
    expect_true(raised, "assert_round_trip raises on: " + garbage);
  }
}

/// Docking draws an H-type pseudoknot as two helices: clean, every crossing
/// pair a rung of about the nested rung's length, no bond past the stretch limit.
void test_docking() {
  LayoutOptions docking = unbounded();
  docking.dock_pseudoknots = true;
  const LayoutResult result = layout_pseudoknot(h_type, docking);
  const auto gap = [&](int i, int j) {
    const auto a = static_cast<std::size_t>(i);
    const auto b = static_cast<std::size_t>(j);
    return std::hypot(result.coords.x[a] - result.coords.x[b],
                      result.coords.y[a] - result.coords.y[b]);
  };
  expect_true(!result.flagged && result.num_overlaps == 0 && result.crossing_lines.empty() &&
                  !result.crossing_pairs.empty(),
              "docking: h-type is clean, with no routed line");
  bool rungs = true;
  for (const auto& [i, j] : result.crossing_pairs) {
    rungs = rungs && result.pair_map[static_cast<std::size_t>(i)] == j && gap(i, j) < 2.0 * 20.0;
  }
  expect_true(rungs, "docking: every crossing pair is a short rung");
  double longest = 0.0;
  for (int i = 0; i + 1 < static_cast<int>(result.coords.x.size()); ++i) {
    longest = std::max(longest, gap(i, i + 1));
  }
  expect_true(longest <= rna_layout::pseudoknot::max_bond_stretch * 20.0 + 1e-6,
              "docking: no bond past the stretch limit");
  const LayoutResult plain = layout_pseudoknot(h_type, unbounded());
  expect_true(plain.flagged && !plain.crossing_lines.empty(),
              "docking off: the runs stay apart, joined by a routed line");
}

void test_time_budget() {
  LayoutOptions spent = unbounded();
  spent.pseudoknot_budget_s = 1e-9;
  const LayoutResult direct = layout_pseudoknot(h_type, spent);
  expect_true(direct.engine_name == "pseudoknot" && direct.flagged &&
                  direct.coords.x.size() == std::string(h_type).size(),
              "spent budget: layout_pseudoknot keeps the nested layout, flagged");
  const LayoutResult piped = layout_guaranteed(h_type, spent);
  expect_true(piped.engine_name == "pseudoknot" && piped.flagged,
              "spent budget: layout_guaranteed keeps the nested pseudoknot layout");

  std::string large_420;
  for (int k = 0; k < 15; ++k) {
    large_420 += h_type;
  }
  const std::string large_840 = large_420 + large_420;
  for (const std::string& structure : {large_420, large_840}) {
    const auto start = std::chrono::steady_clock::now();
    const LayoutResult result = layout_guaranteed(structure, LayoutOptions{});
    const double elapsed =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    expect_true(
        elapsed < large_structure_budget_s && result.flagged &&
            result.coords.x.size() == structure.size(),
        "large pseudoknot completes within budget, flagged: " + std::to_string(structure.size()));
    expect_true(result.engine_name == "pseudoknot",
                "large pseudoknot keeps the nested layout, not the circle: " +
                    std::to_string(structure.size()));
  }
  const auto start = std::chrono::steady_clock::now();
  const LayoutResult small = layout_guaranteed(h_type, LayoutOptions{});
  expect_true(
      small.engine_name == "pseudoknot" &&
          std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count() < 1.0,
      "small pseudoknot still uses the pseudoknot engine, fast");
}

void test_pipeline_tier() {
  const LayoutResult result = layout_guaranteed(h_type, LayoutOptions{});
  expect_true(result.engine_name == "pseudoknot" && (result.flagged || result.num_overlaps == 0),
              "pipeline: pseudoknot input reaches the pseudoknot tier");
  for (const auto& [i, j] : result.crossing_pairs) {
    expect_true(result.pair_map[i] == j && result.pair_map[j] == i,
                "pipeline: crossing pairs are in the full pair map");
  }
  expect_true(layout_guaranteed("((((....))))", LayoutOptions{}).engine_name != "pseudoknot",
              "pipeline: pk-free input never reaches the pseudoknot tier");
  for (const char* structure : {".((A)).", "..NN..", "..1..", "..X.."}) {
    const LayoutResult fallback = layout_guaranteed(structure, LayoutOptions{});
    expect_true(fallback.flagged && fallback.engine_name == "fallback",
                std::string("pipeline: invalid characters fall back: ") + structure);
    bool raised = false;
    try {
      (void)layout_pseudoknot(structure, LayoutOptions{});
    } catch (const std::invalid_argument&) {
      raised = true;
    }
    expect_true(raised, std::string("layout_pseudoknot rejects: ") + structure);
  }
}

/*---------------------------------------------------------------------------
 *  Mockup scene `pk`
 *-------------------------------------------------------------------------*/

/// Every number in `text[from, to)` (strings skipped), parsed with strtod.
std::vector<double> numbers_in(const std::string& text, std::size_t from, std::size_t to) {
  std::vector<double> values;
  bool in_string = false;
  for (std::size_t at = from; at < to; ++at) {
    const char c = text[at];
    if (c == '"') {
      in_string = !in_string;
    } else if (!in_string && (c == '-' || (c >= '0' && c <= '9'))) {
      char* end = nullptr;
      values.push_back(std::strtod(text.c_str() + at, &end));
      at = static_cast<std::size_t>(end - text.c_str()) - 1;
    }
  }
  return values;
}

struct PkScene {
  std::string structure;
  Coords coords;
  std::vector<double> pairs;  ///< Flat (i, j) of the scene's pairs.
  std::vector<RoutedLine> routed;
  int n_overlaps = -1;
};

PkScene load_pk_scene() {
  std::ifstream file(std::string(RNA_DRAW_SOURCE_DIR) + "/.claude/mockups/web_editor_scenes.json");
  std::stringstream buffer;
  buffer << file.rdbuf();
  const std::string text = buffer.str();
  const std::size_t scene = text.find("\"pk\": {");
  const auto key = [&](const char* name) {
    return text.find(std::string("\"") + name + "\": ", scene);
  };
  PkScene out;
  const std::size_t ss = key("ss") + 7;
  out.structure = text.substr(ss, text.find('"', ss) - ss);
  out.coords.x = numbers_in(text, key("x"), key("y"));
  out.coords.y = numbers_in(text, key("y"), key("pairs"));
  out.pairs = numbers_in(text, key("pairs"), key("routed"));
  const std::size_t routed_end = key("node_r");
  for (std::size_t at = text.find("{\"i\"", key("routed")); at < routed_end;
       at = text.find("{\"i\"", at + 1)) {
    const std::vector<double> values = numbers_in(text, at, text.find('}', at));
    RoutedLine line{static_cast<int>(values[0]), static_cast<int>(values[1]), {}};
    for (std::size_t k = 2; k + 1 < values.size(); k += 2) {
      line.points.push_back({values[k], values[k + 1]});
    }
    out.routed.push_back(line);
  }
  out.n_overlaps =
      static_cast<int>(numbers_in(text, key("n_overlaps"), text.find('}', key("n_overlaps")))[0]);
  return out;
}

void test_mockup_pk_scene() {
  const PkScene scene = load_pk_scene();
  expect_true(
      scene.structure.size() == 52 && scene.coords.x.size() == 52 && scene.routed.size() == 4,
      "mockup pk: scene loaded");
  const LayoutResult result = layout_pseudoknot(scene.structure, unbounded());
  double worst = 0.0;
  for (std::size_t k = 0; k < scene.coords.x.size(); ++k) {
    worst = std::max({worst, std::abs(result.coords.x[k] - scene.coords.x[k]),
                      std::abs(result.coords.y[k] - scene.coords.y[k])});
  }
  expect_true(result.coords.x.size() == 52 && worst <= mockup_tolerance,
              "mockup pk: x, y reproduced (max diff " + std::to_string(worst) + ")");

  std::vector<double> drawn_pairs;
  for (int i = 0; i < static_cast<int>(result.pair_map.size()); ++i) {
    if (result.pair_map[i] > i) {
      drawn_pairs.push_back(i);
      drawn_pairs.push_back(result.pair_map[i]);
    }
  }
  expect_true(drawn_pairs == scene.pairs, "mockup pk: drawn pairs reproduced");

  bool routed_ok = result.crossing_lines.size() == scene.routed.size();
  double worst_routed = 0.0;
  for (std::size_t l = 0; routed_ok && l < scene.routed.size(); ++l) {
    const RoutedLine& want = scene.routed[l];
    const RoutedLine& got = result.crossing_lines[l];
    routed_ok = got.i == want.i && got.j == want.j && got.points.size() == want.points.size();
    for (std::size_t p = 0; routed_ok && p < want.points.size(); ++p) {
      worst_routed = std::max({worst_routed, std::abs(got.points[p].x - want.points[p].x),
                               std::abs(got.points[p].y - want.points[p].y)});
    }
  }
  expect_true(routed_ok && worst_routed <= mockup_tolerance,
              "mockup pk: routed lines reproduced (max diff " + std::to_string(worst_routed) + ")");
  expect_true(result.num_overlaps == scene.n_overlaps, "mockup pk: n_overlaps reproduced");
  expect_true(result.flagged && result.crossing_pairs.empty(),
              "mockup pk: flagged, no straight crossing connectors");
}

}  // namespace

int main() {
  test_fixtures();
  test_clean_routed_lines();
  test_pk_free_and_round_trip();
  test_docking();
  test_time_budget();
  test_pipeline_tier();
  test_mockup_pk_scene();
  return rna_layout::test::report("pseudoknot_engine_test");
}
