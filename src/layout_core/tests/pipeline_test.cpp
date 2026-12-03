// ctest: `rna_layout::layout_guaranteed` and its building blocks
// (`pipeline.hpp`), port of `rna_draw/layout/{base,production,pipeline}.py`.
// Covers the adaptive radius ladder, `rescale_coords`'s median, the
// empty-loop/pseudoknot guards, the radius search, the tier selection, and
// the never-silent contract over 50 random structures. Golden parity against
// Python lives in `tests/test_pipeline_parity.py`.

#include "rna_layout/pipeline.hpp"

#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "rna_layout/pair_table.hpp"

using namespace rna_layout;  // NOLINT(google-build-using-namespace)
using overlap::OverlapParams;

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

template <typename Callable>
bool throws_engine_error(Callable&& call) {
  try {
    call();
  } catch (const EngineError&) {
    return true;
  }
  return false;
}

/// A random well-nested dot-bracket string; forced closes can create empty
/// or tiny loops, which exercises the guards and the fallback tier.
std::string random_structure(std::mt19937& rng) {
  const int length = std::uniform_int_distribution<int>(8, 120)(rng);
  std::uniform_real_distribution<double> coin(0.0, 1.0);
  std::vector<int> open;
  std::string structure;
  for (int i = 0; i < length; ++i) {
    const int remaining = length - i;
    const double draw = coin(rng);
    if (static_cast<int>(open.size()) == remaining) {
      structure += ')';
      open.pop_back();
    } else if (draw < 0.3 && static_cast<int>(open.size()) + 1 < remaining) {
      structure += '(';
      open.push_back(i);
    } else if (draw < 0.6 && !open.empty() && i - open.back() > 3) {
      structure += ')';
      open.pop_back();
    } else {
      structure += '.';
    }
  }
  return structure;
}

void test_base_predicates() {
  expect_true(is_pseudoknot_free("((..))..") && is_pseudoknot_free(""), "pk-free: nested");
  expect_true(!is_pseudoknot_free("((..[[..))..]]"), "pk-free: crossing brackets");
  expect_true(!is_pseudoknot_free("(()") && !is_pseudoknot_free(")("), "pk-free: unbalanced");
  expect_true(has_empty_loop("((..()..))") && !has_empty_loop("((..))"), "empty loop: bare ()");
}

void test_adaptive_ladder() {
  const std::vector<OverlapParams> ladder = adaptive_params(OverlapParams{});
  expect_true(ladder.size() == 9, "ladder: 9 entries from 10 to 8");
  for (std::size_t k = 0; k < ladder.size(); ++k) {
    const double radius = 10.0 - 0.25 * static_cast<double>(k);
    expect_true(ladder[k].node_r == radius, "ladder: radius steps by 0.25");
    expect_true(ladder[k].backbone_half_width == 0.75 * radius &&
                    ladder[k].pair_half_width == 0.75 * radius,
                "ladder: half widths keep the 0.75 ratio");
    expect_true(ladder[k].tol == 1e-6, "ladder: tol carried through");
  }
  const OverlapParams zero_target = params_at_node_r(OverlapParams{0.0, 1.0, 1.0, 1e-6}, 4.0);
  expect_true(zero_target.backbone_half_width == 3.0, "params_at_node_r: 0.75 when target is 0");
}

void test_rescale_median() {
  // Steps 1, 2, 3 (odd count): median 2, so scale 20 / 2 = 10.
  const Coords odd = rescale_coords(Coords{{0, 1, 3, 6}, {0, 0, 0, 0}}, 20.0);
  expect_true(odd.x[3] == 60.0, "rescale: odd count uses the middle step");
  // Steps 1, 2, 3, 10 (even count): median (2 + 3) / 2 = 2.5, scale 8.
  const Coords even = rescale_coords(Coords{{0, 1, 3, 6, 16}, {0, 0, 0, 0, 0}}, 20.0);
  expect_true(even.x[4] == 128.0, "rescale: even count averages the two middles");
  bool threw = false;
  try {
    (void)rescale_coords(Coords{{0.0}, {0.0}}, 20.0);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  expect_true(threw, "rescale: fewer than 2 points throws");
}

void test_escalation_guards() {
  expect_true(throws_engine_error([] { (void)escalating_layout("((..()..))"); }),
              "escalation: empty loop throws before any layout");
  expect_true(throws_engine_error([] { (void)escalating_layout("((..[[..))..]]"); }),
              "escalation: pseudoknot throws");
  const Coords single = escalating_layout(".");
  expect_true(single.x == std::vector<double>{0.0}, "escalation: 1 nt is the origin");
}

void test_largest_clean_radius() {
  const std::string hairpin = "((((....))))";
  const std::vector<int> pair_map = make_pair_map(hairpin);
  const Coords coords = escalating_layout(hairpin);
  const std::optional<CleanRadius> found = largest_clean_node_r(coords, pair_map, OverlapParams{});
  expect_true(found && found->params.node_r == 10.0, "radius search: clean hairpin at target");
  const Coords collapsed{std::vector<double>(12, 0.0), std::vector<double>(12, 0.0)};
  expect_true(!largest_clean_node_r(collapsed, pair_map, OverlapParams{}),
              "radius search: collapsed layout has no clean radius");
}

void test_strand_breaks() {
  const LayoutResult duplex = layout_strands("(((())))", {3});
  expect_true(duplex.engine_name == "production" && !duplex.flagged && duplex.num_overlaps == 0,
              "strands: a blunt duplex end is production-clean");
  expect_true(duplex.coords.x.size() == 8 && duplex.pair_map[3] == 4 && duplex.pair_map[0] == 7,
              "strands: the result holds the chain's nucleotides only, pairs renamed");
  const double gap =
      std::hypot(duplex.coords.x[3] - duplex.coords.x[4], duplex.coords.y[3] - duplex.coords.y[4]);
  const double rung =
      std::hypot(duplex.coords.x[0] - duplex.coords.x[7], duplex.coords.y[0] - duplex.coords.y[7]);
  expect_true(std::abs(gap - rung) < 1e-6, "strands: the blunt end is a pair like the others");

  const LayoutResult roomy = layout_strands("((((....))))", {5});
  const LayoutResult chain = layout_guaranteed("((((....))))");
  expect_true(roomy.coords.x == chain.coords.x && roomy.coords.y == chain.coords.y,
              "strands: a break in a loop with room changes nothing");
  const LayoutResult exterior = layout_strands("((((....))))((((....))))", {11});
  expect_true(exterior.coords.x.size() == 24 && exterior.engine_name == "production",
              "strands: a break in the exterior loop changes nothing");

  // A tail before a break is drawn at helix spacing, not spread across the gap to the next strand.
  const std::string wide = "(((((((..((((........)))).((((.........)))).....(((((.......))))))))))))....(((...)))";
  const auto spacing = [](const LayoutResult& drawn, int i) {
    return std::hypot(drawn.coords.x[i + 1] - drawn.coords.x[i], drawn.coords.y[i + 1] - drawn.coords.y[i]);
  };
  const LayoutResult joined = layout_guaranteed(wide);
  const LayoutResult broken = layout_strands(wide, {75});
  expect_true(spacing(joined, 73) > 1.5 * spacing(joined, 0),
              "strands: the joined linker is spread across the gap (else this test shows nothing)");
  expect_true(std::abs(spacing(broken, 71) - spacing(broken, 0)) < 1e-6 &&
                  std::abs(spacing(broken, 74) - spacing(broken, 0)) < 1e-6,
              "strands: a tail before an exterior break keeps a helix's spacing");
  expect_true(!broken.flagged && broken.num_overlaps == 0, "strands: the packed tail is clean");
}

void test_tier_selection() {
  const LayoutResult empty = layout_guaranteed("");
  expect_true(empty.engine_name == "empty" && !empty.flagged, "tiers: empty structure");

  const LayoutResult hairpin = layout_guaranteed("((((....))))");
  expect_true(hairpin.engine_name == "production" && !hairpin.flagged && hairpin.num_overlaps == 0,
              "tiers: hairpin is production-clean");

  const LayoutResult empty_loop = layout_guaranteed("((()))");
  expect_true(empty_loop.engine_name == "constructive" && empty_loop.flagged &&
                  empty_loop.num_overlaps == 0,
              "tiers: empty loop goes to the constructive tier, clean and flagged");

  const LayoutResult pseudoknot = layout_guaranteed("((..[[..))..]]");
  expect_true(pseudoknot.engine_name == "pseudoknot" && pseudoknot.flagged &&
                  pseudoknot.crossing_lines.size() == 2 && pseudoknot.crossing_pairs.empty(),
              "tiers: pseudoknot reaches the pseudoknot tier, both crossing pairs routed");
  expect_true(pseudoknot.pair_map[4] == 13 && pseudoknot.pair_map[0] == -1,
              "tiers: the drawn pair map keeps the retained (tied, later) stem only");

  const LayoutResult unbalanced = layout_guaranteed("((..))))..");
  expect_true(unbalanced.engine_name == "pseudoknot" && !unbalanced.flagged,
              "tiers: unbalanced input reaches the pseudoknot tier, nothing to cross");
  expect_true(unbalanced.pair_map[0] == 5 && unbalanced.pair_map[6] == -1,
              "tiers: unmatched brackets stay unpaired");
}

void test_never_silent_random() {
  std::mt19937 rng(20261028);
  LayoutOptions options;
  options.postpass_budget_s = std::nullopt;
  for (int trial = 0; trial < 50; ++trial) {
    const std::string structure = random_structure(rng);
    const LayoutResult result = layout_guaranteed(structure, options);
    const OverlapParams at_radius = params_at_node_r(options.target, result.node_r);
    const int rechecked =
        overlap::check_overlaps(result.coords.x, result.coords.y, result.pair_map, at_radius)
            .num_overlaps();
    expect_true(rechecked == result.num_overlaps, "never-silent: reported count re-checks");
    expect_true(result.flagged || result.num_overlaps == 0, "never-silent: clean or flagged");
  }
}

}  // namespace

int main() {
  test_base_predicates();
  test_adaptive_ladder();
  test_rescale_median();
  test_escalation_guards();
  test_largest_clean_radius();
  test_strand_breaks();
  test_tier_selection();
  test_never_silent_random();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "pipeline_test: all checks passed\n";
  return 0;
}
