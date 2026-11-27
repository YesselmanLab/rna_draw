// ctest: `rna_layout::constructive::layout` (`constructive_engine.hpp`),
// port of `ConstructiveEngine`. Mirrors `tests/test_constructive_engine.py`
// and the scope tests of `test_constructive_geometry.py`: bulges, chains,
// nesting, the exterior, the never-silent fuzz, and every refusal
// (`EngineError` with Python's message). Also the pipeline's never-silent
// contract on tier 2: a constructive result is flagged and checker-clean at
// the radius it reports.

#include "rna_layout/constructive_engine.hpp"

#include <algorithm>
#include <chrono>

#include "constructive_test_helpers.hpp"
#include "rna_layout/pipeline.hpp"
#include "rna_layout/types.hpp"

using namespace rna_layout;                // NOLINT(google-build-using-namespace)
using namespace rna_layout::constructive;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;

namespace {

constexpr ConstructiveBudgets unbounded{0.0, 0.0};

void expect_clean(const std::string& structure) {
  expect_true(test::is_clean(layout(structure, unbounded), structure), structure + ": clean");
}

/// The `EngineError` message @p structure raises, or "" if it lays out.
std::string engine_error(const std::string& structure) {
  try {
    (void)layout(structure, unbounded);
  } catch (const EngineError& exc) {
    return exc.what();
  }
  return "";
}

bool contains(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

void test_scope() {
  expect_true(layout("", unbounded).x.empty(), "empty structure: empty layout");
  const Coords one = layout(".", unbounded);
  expect_true(one.x == std::vector<double>{0.0} && one.y == std::vector<double>{0.0},
              "single nucleotide at the origin");
  expect_true(!engine_error("([)]").empty(), "pseudoknot raises");
  expect_true(contains(engine_error(std::string(max_nucleotides + 1, '.')),
                       "declines structures over 4000 nt (got 4001 nt)"),
              "over 4,000 nt raises immediately");
  expect_true(contains(engine_error(".(..(..)(..))(..)."), "dirty layout") &&
                  contains(engine_error(".(..(..)(..))(..)."), "5 attempt(s)"),
              "a genuinely dirty case raises, not returns");
  for (const std::string structure :
       {".((...))", "((...))((...))", "....", "((((...))(...)).(...))", "(((...)))", "((...)(...))",
        "...((...))...", ".....((...)).....", "........................."}) {
    expect_clean(structure);
  }
  for (int degree = 2; degree <= 5; ++degree) {
    expect_clean(test::repeat("((...))", degree));
  }
}

void test_bulges_and_chains() {
  for (const std::string structure : {"((.(...)))", "((...).)", "((.(...).))", "((..(...)))",
                                      "((.(...)..))", "(((((...))).))", "(((((...)).)))"}) {
    expect_clean(structure);
  }
  for (const auto& [before, after] :
       std::vector<std::pair<int, int>>{{1, 0}, {0, 1}, {2, 2}, {1, 4}, {4, 1}, {3, 0}, {0, 3}}) {
    expect_clean(test::make_bulge_chain(15, before, after));
  }
  const std::string chain = test::make_bulge_chain(10, 2, 1, 0);
  expect_clean(chain.substr(0, chain.size() - 1) + "(...)(...)" + chain.back());
  for (const int levels : {1, 3, 6, 10, 20, 30}) {
    expect_clean(test::make_degree2_chain(levels));
  }
  const Coords deep = layout(test::make_degree2_chain(60), unbounded);
  const auto [min_x, max_x] = std::minmax_element(deep.x.begin(), deep.x.end());
  const auto [min_y, max_y] = std::minmax_element(deep.y.begin(), deep.y.end());
  expect_true(*max_x - *min_x < 1e6 && *max_y - *min_y < 1e6, "60-level chain: bounded box");

  const std::string long_chain =
      "(" + test::repeat(".(", 40) + "..." + test::repeat(").", 40) + ")";
  const auto start = std::chrono::steady_clock::now();
  expect_clean(long_chain);
  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  expect_true(elapsed < 1.0, "long bulge chain lays out near-instantly");
}

void test_reach_cap() {
  const std::string message = engine_error(test::make_degree2_chain(220));
  expect_true(
      contains(message, "envelope reach") && contains(message, "exceeds the 5e+06 sanity cap"),
      "220-level chain trips the reach cap with Python's message");
}

void test_nesting() {
  for (const std::string structure :
       {"(((...)(...))(...))", "((((...)(...)(...)))(...))", "((...)((...)(...)))",
        "(((...)(...))((...)(...)))", "((((...)(...))(...))(...))", "((.((...)(...)).)(...))",
        "(((.(...)(...))(..(...)))(...))", "((((.(...).)(...))(...)))", "(.((...)(.(...)(...)))..)",
        "((((...)(...))((...)(...)))((...)(...)))"}) {
    expect_clean(structure);
  }
}

void test_never_silent_fuzz() {
  for (unsigned seed = 0; seed < 60; ++seed) {
    for (const int n : {40, 50, 60}) {
      const std::string structure = test::random_structure(seed, n);
      try {
        expect_true(test::is_clean(layout(structure, unbounded), structure),
                    structure + ": returned layout is clean");
      } catch (const EngineError&) {
        // Refusing is allowed; returning dirty is not.
      }
    }
  }
  const std::string empty_loop = "().()";
  try {
    expect_true(test::is_clean(layout(empty_loop, unbounded), empty_loop), "().(): clean");
  } catch (const EngineError&) {
  }
}

void test_pipeline_tier_never_silent() {
  // Empty loops and 1-nt hairpins defeat the production tier (pipeline.json
  // routes "()" and "(.)" to tier 2); random structures mostly do not.
  LayoutOptions options;
  options.exterior = Exterior::Line;
  options.postpass_budget_s = std::nullopt;
  options.constructive_budgets = unbounded;
  std::vector<std::string> structures{"()", "(.)", "((...))()((...))", "(.)(.)", "..().((...))"};
  for (unsigned seed = 0; seed < 20; ++seed) {
    structures.push_back(test::random_structure(seed, 120));
  }
  int constructive_rows = 0;
  for (const std::string& structure : structures) {
    const LayoutResult result = layout_guaranteed(structure, options);
    if (result.engine_name != "constructive") {
      continue;
    }
    ++constructive_rows;
    const overlap::OverlapParams at_radius = params_at_node_r(options.target, result.node_r);
    expect_true(result.flagged, structure + ": constructive result is flagged");
    expect_true(
        overlap::check_overlaps(result.coords.x, result.coords.y, result.pair_map, at_radius)
            .passed(),
        structure + ": constructive result clean at its node_r");
  }
  expect_true(constructive_rows >= 2, "pipeline reaches tier 2 on empty loops / 1-nt hairpins");
}

}  // namespace

int main() {
  test_scope();
  test_bulges_and_chains();
  test_reach_cap();
  test_nesting();
  test_never_silent_fuzz();
  test_pipeline_tier_never_silent();
  return rna_layout::test::report("constructive_engine_test");
}
