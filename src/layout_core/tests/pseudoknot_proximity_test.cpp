// ctest: `rna_layout::pseudoknot` proximity bias
// (`pseudoknot_proximity.hpp`), port of
// `rna_draw/layout/pseudoknot/proximity.py`. Mirrors
// `tests/test_pseudoknot_proximity.py`: the reflection isometry, the
// degenerate frame, the checker-gated hill-climb and the engine-level
// never-worse checks (the unbiased baseline is the trace's nested layout).

#include "rna_layout/pseudoknot_proximity.hpp"

#include <cmath>

#include "constructive_test_helpers.hpp"
#include "rna_layout/pseudoknot_engine.hpp"

using namespace rna_layout;              // NOLINT(google-build-using-namespace)
using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using overlap::OverlapParams;
using rna_layout::test::expect_true;

namespace {

const Coords improving{{0.0, 0.0, 300.0, 300.0}, {0.0, -50.0, -50.0, 50.0}};
const std::vector<int> improving_pair_map{1, 0, 3, 2};
const std::vector<Stem> improving_crossing{{1, 3, 1}};
const Coords rejected{{0.0, 20.0, 2000.0, -500.0}, {0.0, 0.0, 500.0, 0.0}};
const std::vector<int> rejected_pair_map{1, 0, -1, -1};
const std::vector<Stem> rejected_crossing{{1, 3, 1}};
constexpr const char* h_type = "((((....[[[[....))))....]]]]";
constexpr const char* kissing_loop = "((((..[[..))))((((..]]..))))";

bool clean(const Coords& coords, const std::vector<int>& pair_map) {
  return overlap::check_overlaps(coords.x, coords.y, pair_map, OverlapParams{}).passed();
}

bool same(const Coords& a, const Coords& b) { return a.x == b.x && a.y == b.y; }

std::vector<double> pairwise(const Coords& coords) {
  std::vector<double> out;
  for (std::size_t a = 0; a < coords.x.size(); ++a) {
    for (std::size_t b = 0; b < coords.x.size(); ++b) {
      if (a != b) {
        out.push_back(std::hypot(coords.x[a] - coords.x[b], coords.y[a] - coords.y[b]));
      }
    }
  }
  return out;
}

void test_reflect_range() {
  const Coords start{{0.0, 3.0, -2.0, 7.5}, {0.0, 4.0, 6.0, -1.5}};
  Coords coords = start;
  reflect_range(coords, {0, 3}, {{0.0, 0.0}, {1.0, 0.0}});
  const std::vector<double> before = pairwise(start);
  const std::vector<double> after = pairwise(coords);
  bool isometry = true;
  for (std::size_t k = 0; k < before.size(); ++k) {
    isometry &= std::abs(before[k] - after[k]) <= 1e-9;
  }
  expect_true(isometry, "reflect_range: an isometry");
  reflect_range(coords, {0, 3}, {{0.0, 0.0}, {1.0, 0.0}});
  bool identity = true;
  for (std::size_t k = 0; k < start.x.size(); ++k) {
    identity &=
        std::abs(coords.x[k] - start.x[k]) <= 1e-9 && std::abs(coords.y[k] - start.y[k]) <= 1e-9;
  }
  expect_true(identity, "reflect_range: twice is the identity");

  Coords pivoted{{1.0, 5.0, -3.0}, {2.0, -4.0, 6.0}};
  reflect_range(pivoted, {0, 2}, {{1.0, 2.0}, {0.0, 1.0}});
  expect_true(std::abs(pivoted.x[0] - 1.0) <= 1e-12 && std::abs(pivoted.y[0] - 2.0) <= 1e-12,
              "reflect_range: the pivot stays fixed");
}

void test_degenerate_frame() {
  const structure_tree::Branch branch{{0, 1}, 0, 1};
  expect_true(!branch_frame(Coords{{5.0, 5.0}, {5.0, 5.0}}, branch).has_value(),
              "branch_frame: none for a zero-length rung");
  const Coords coords{{5.0, 5.0, 100.0}, {5.0, 5.0, 5.0}};
  const std::vector<int> pair_map{1, 0, -1};
  const std::vector<Stem> crossing{{1, 2, 1}};
  expect_true(!best_improving_flip(coords, {branch}, {&pair_map, &crossing, OverlapParams{}}, 95.0),
              "best_improving_flip: skips degenerate candidates");
}

void test_bias_unit() {
  const OverlapParams params;
  expect_true(clean(improving, improving_pair_map), "improving fixture is clean");
  const double base = crossing_endpoint_distance(improving, improving_crossing);
  const Coords biased =
      bias_crossing_proximity(improving, improving_pair_map, improving_crossing, params);
  expect_true(crossing_endpoint_distance(biased, improving_crossing) < base &&
                  clean(biased, improving_pair_map),
              "bias: an improving flip strictly lowers the objective and stays clean");

  expect_true(clean(rejected, rejected_pair_map), "rejected fixture is clean");
  expect_true(same(bias_crossing_proximity(rejected, rejected_pair_map, rejected_crossing, params),
                   rejected),
              "bias: a checker-rejected flip leaves the input unchanged");

  const Coords dirty{{0.0, 0.0, 500.0}, {0.0, 0.0, 500.0}};
  expect_true(!clean(dirty, {-1, -1, -1}), "dirty fixture is dirty");
  expect_true(same(bias_crossing_proximity(dirty, {-1, -1, -1}, {{0, 2, 1}}, params), dirty),
              "bias: a dirty layout is left unchanged");
  expect_true(same(bias_crossing_proximity(improving, improving_pair_map, {}, params), improving),
              "bias: no crossing stems is a no-op");
}

LayoutOptions unbounded() {
  LayoutOptions options;
  options.postpass_budget_s = std::nullopt;
  options.total_budget_s = std::nullopt;
  options.pseudoknot_budget_s = 0.0;
  return options;
}

void test_engine_integration() {
  for (const char* structure : {kissing_loop, h_type}) {
    PseudoknotTrace trace;
    const LayoutResult result = layout_pseudoknot(structure, unbounded(), &trace);
    const double unbiased = crossing_endpoint_distance(trace.nested_result.coords, trace.crossing);
    expect_true(crossing_endpoint_distance(result.coords, trace.crossing) <= unbiased,
                std::string("engine: biased objective never worse: ") + structure);
    const std::vector<int> base_pair_map = make_pair_map(trace.nested);
    const OverlapParams params = params_at_node_r(OverlapParams{}, trace.nested_result.node_r);
    const PlacementResult unbiased_placement =
        place_crossings({&trace.nested_result.coords, &base_pair_map, params}, trace.crossing);
    expect_true(result.crossing_pairs.size() >= unbiased_placement.pk_b_pairs.size(),
                std::string("engine: biased PK-B count never lower: ") + structure);
    expect_true(result.num_overlaps == 0 || result.flagged,
                std::string("engine: never a silent overlap: ") + structure);
  }
  const LayoutResult free = layout_pseudoknot("((((....))))", unbounded());
  expect_true(free.crossing_pairs.empty() && free.crossing_lines.empty() && !free.flagged,
              "engine: pk-free input is untouched by the bias");
}

}  // namespace

int main() {
  test_reflect_range();
  test_degenerate_frame();
  test_bias_unit();
  test_engine_integration();
  return rna_layout::test::report("pseudoknot_proximity_test");
}
