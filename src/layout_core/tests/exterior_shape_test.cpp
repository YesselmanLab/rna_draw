// ctest: the exterior curl, the WP1 Auto rule and the exterior options of
// `layout_guaranteed` (`layout_options.hpp`). The curl is checked on the
// mockup's 241-nt `line` layout (seven domains); Python parity on the 60 golden fixtures
// lives in `tests/test_layout_options_parity.py`.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "rna_layout/layout_options.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/pipeline.hpp"

using namespace rna_layout;  // NOLINT(google-build-using-namespace)

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

constexpr const char* trna_phe =
    "(((((((..((((........)))).((((.........)))).....(((((.......))))))))))))....";

/// The mockup's seven-domain scene (`web_editor_scenes.json` key `layouts`).
struct MockupScene {
  std::string structure;
  Coords line;
};

/// The number list after `"key": [` (searching from @p from), parsed with strtod.
std::vector<double> number_array(const std::string& text, std::size_t from, const char* key) {
  const std::size_t key_at = text.find(std::string("\"") + key + "\": [", from);
  std::vector<double> values;
  const char* cursor = text.c_str() + text.find('[', key_at) + 1;
  while (*cursor != ']') {
    char* end = nullptr;
    values.push_back(std::strtod(cursor, &end));
    cursor = end;
    while (*cursor == ',' || *cursor == ' ') {
      ++cursor;
    }
  }
  return values;
}

Coords variant(const std::string& text, std::size_t variants_at, const char* name) {
  const std::size_t at = text.find(std::string("\"") + name + "\": {", variants_at);
  return Coords{number_array(text, at, "x"), number_array(text, at, "y")};
}

MockupScene load_mockup() {
  std::ifstream file(std::string(RNA_DRAW_SOURCE_DIR) + "/.claude/mockups/web_editor_scenes.json");
  std::stringstream buffer;
  buffer << file.rdbuf();
  const std::string text = buffer.str();
  const std::size_t layouts_at = text.find("\"layouts\"");
  const std::size_t ss_at = text.find("\"ss\": \"", layouts_at) + 7;
  const std::size_t variants_at = text.find("\"variants\"", layouts_at);
  return MockupScene{text.substr(ss_at, text.find('"', ss_at) - ss_at),
                     variant(text, variants_at, "line")};
}

double max_abs_diff(const Coords& a, const Coords& b) {
  double worst = 0.0;
  for (std::size_t i = 0; i < a.x.size(); ++i) {
    worst = std::max({worst, std::abs(a.x[i] - b.x[i]), std::abs(a.y[i] - b.y[i])});
  }
  return worst;
}

LayoutOptions unbounded(Exterior exterior) {
  LayoutOptions options;
  options.postpass_budget_s = std::nullopt;
  options.total_budget_s = std::nullopt;
  options.exterior = exterior;
  return options;
}

/// Every backbone step that lies on the exterior loop (both ends are lone
/// bases or ends of a top-level stem), shortest and longest.
std::pair<double, double> exterior_step_range(const Coords& coords,
                                              const std::vector<int>& pair_map) {
  std::vector<char> on_exterior(pair_map.size(), 1);
  for (const auto& [open, close] : top_level_domains(pair_map)) {
    std::fill(on_exterior.begin() + open + 1, on_exterior.begin() + close, 0);
  }
  double shortest = 1e300;
  double longest = 0.0;
  for (std::size_t i = 0; i + 1 < pair_map.size(); ++i) {
    const bool is_stem_rung = pair_map[i] == static_cast<int>(i) + 1;
    if (on_exterior[i] && on_exterior[i + 1] && !is_stem_rung &&
        pair_map[i] <= static_cast<int>(i)) {
      const double step = std::hypot(coords.x[i + 1] - coords.x[i], coords.y[i + 1] - coords.y[i]);
      shortest = std::min(shortest, step);
      longest = std::max(longest, step);
    }
  }
  return {shortest, longest};
}

void test_curl_spaces_the_exterior(const MockupScene& scene) {
  expect_true(scene.structure.size() == 241 && scene.line.x.size() == 241,
              "mockup: 241-nt scene loaded");
  const std::vector<int> pair_map = make_pair_map(scene.structure);
  expect_true(top_level_domains(pair_map).size() == 7, "domains: seven top-level domains");
  // With no extra room per domain the exterior backbone is even: every step
  // is the lone-base step of 24, give or take the little a straight stem
  // sits off the arc.
  CurlParams tight;
  tight.domain_spread = 0.0;
  for (const double psi_total : {arc_psi_total, circle_psi_total}) {
    tight.psi_total = psi_total;
    const auto [shortest, longest] =
        exterior_step_range(curl_exterior_onto_arc(scene.line, pair_map, tight), pair_map);
    expect_true(shortest > 23.9 && longest < 24.1, "curl: tight exterior steps are even");
  }
  // Lone bases sit on the arc itself whatever the room given to domains, so
  // neighbours stay a full step apart (they used to bunch up inside it).
  const auto [shortest, longest] =
      exterior_step_range(curl_exterior_onto_arc(scene.line, pair_map), pair_map);
  expect_true(shortest > 23.5 && longest > 2 * 24.0, "curl: lone bases keep their step");
  // Per-side room: widening one side of one domain leaves the rest alone.
  CurlParams one_wide = tight;
  one_wide.domain_spreads.assign(14, 0.0);  // two sides per domain
  one_wide.domain_spreads[3] = 2.4;
  const auto [narrowest, widest] =
      exterior_step_range(curl_exterior_onto_arc(scene.line, pair_map, one_wide), pair_map);
  expect_true(narrowest > 23.5 && widest > 2 * 24.0, "curl: one domain can take more room");
}

void test_curl_edge_cases() {
  expect_true(curl_exterior_onto_arc(Coords{}, {}).x.empty(), "curl: empty layout");
  const auto domains = top_level_domains(make_pair_map("..((..))..((..)).((..))"));
  expect_true(domains.size() == 3 && domains[1].first == 10 && domains[1].second == 15,
              "domains: open/close per exterior helix");
  // One domain and no exterior slack: phi == 0, a pure translation.
  const std::string hairpin = "((((....))))";
  const Coords layout = escalating_layout(hairpin);
  const Coords curled = curl_exterior_onto_arc(layout, make_pair_map(hairpin));
  const double dx = curled.x[0] - layout.x[0];
  const double dy = curled.y[0] - layout.y[0];
  bool rigid = true;
  for (std::size_t i = 0; i < layout.x.size(); ++i) {
    rigid = rigid && std::abs(curled.x[i] - layout.x[i] - dx) < 1e-9 &&
            std::abs(curled.y[i] - layout.y[i] - dy) < 1e-9;
  }
  expect_true(rigid, "curl: a lone domain only translates");
}

void test_auto_rule() {
  expect_true(choose_exterior(1, 9.0, true, true) == Exterior::Line, "rule: one domain stays Line");
  expect_true(choose_exterior(5, 2.0, true, true) == Exterior::Line,
              "rule: aspect <= 2 stays Line");
  expect_true(choose_exterior(5, 2.5, true, true) == Exterior::Arc, "rule: 2 < aspect < 3 arcs");
  expect_true(choose_exterior(5, 3.0, true, true) == Exterior::Circle, "rule: aspect >= 3 circles");
  expect_true(choose_exterior(5, 3.0, true, false) == Exterior::Arc, "rule: dirty circle -> arc");
  expect_true(choose_exterior(5, 3.0, false, false) == Exterior::Line, "rule: both dirty -> Line");
  expect_true(choose_exterior(5, 2.5, false, true) == Exterior::Line,
              "rule: below A_CIRCLE a clean circle is not tried");
  expect_true(auto_curl_order(2, 2.5).size() == 1 && auto_curl_order(2, 3.5).size() == 2,
              "rule: curl order");
  expect_true(std::abs(bbox_aspect(Coords{{0, 60}, {0, 0}}, 10.0) - 4.0) < 1e-12,
              "aspect: disks padded by node_r");
  expect_true(bbox_aspect(Coords{}, 10.0) == 1.0, "aspect: empty is 1");
}

void test_auto_choices(const MockupScene& scene) {
  const LayoutResult trna = layout_guaranteed(trna_phe, unbounded(Exterior::Auto));
  expect_true(trna.exterior_used == Exterior::Line && !trna.flagged, "auto: tRNA stays Line");
  const LayoutResult demo = layout_guaranteed(scene.structure, unbounded(Exterior::Auto));
  expect_true(demo.exterior_used == Exterior::Circle && !demo.flagged && demo.num_overlaps == 0,
              "auto: the demo curls into a clean circle");
  const LayoutResult line = layout_guaranteed(scene.structure, unbounded(Exterior::Line));
  expect_true(line.exterior_used == Exterior::Line && demo.aspect < line.aspect,
              "auto: the circle is more compact than Line");
  // No time left: Auto keeps the Line result.
  LayoutOptions no_time = unbounded(Exterior::Auto);
  no_time.total_budget_s = 0.0;
  const LayoutResult rushed = layout_guaranteed(scene.structure, no_time);
  expect_true(
      rushed.exterior_used == Exterior::Line && max_abs_diff(rushed.coords, line.coords) == 0,
      "auto: an exhausted total budget returns Line");
}

void test_explicit_curls() {
  // A one-base hairpin between two lone bases cannot be drawn clean on a
  // circle: asked for explicitly, it comes back flagged.
  const std::string dirty = ".(.).";
  const LayoutResult circle = layout_guaranteed(dirty, unbounded(Exterior::Circle));
  expect_true(circle.exterior_used == Exterior::Circle && circle.flagged && circle.num_overlaps > 0,
              "explicit: a dirty circle comes back flagged");
  expect_true(circle.node_r == 8.0, "explicit: a dirty curl reports at the floor radius");
  const LayoutResult automatic = layout_guaranteed(dirty, unbounded(Exterior::Auto));
  expect_true(automatic.exterior_used == Exterior::Line,
              "explicit: Auto never picks the dirty circle");
  const LayoutResult arc = layout_guaranteed(trna_phe, unbounded(Exterior::Arc));
  expect_true(arc.exterior_used == Exterior::Arc && (arc.flagged || arc.num_overlaps == 0),
              "explicit: arc is clean or flagged");
}

}  // namespace

int main() {
  const MockupScene scene = load_mockup();
  test_curl_spaces_the_exterior(scene);
  test_curl_edge_cases();
  test_auto_rule();
  test_auto_choices(scene);
  test_explicit_curls();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "exterior_shape_test: all checks passed\n";
  return 0;
}
