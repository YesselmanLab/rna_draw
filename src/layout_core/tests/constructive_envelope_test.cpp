// ctest: `rna_layout::constructive::Envelope` (`constructive_envelope.hpp`),
// port of `rna_draw/layout/constructive/envelope.py`. Mirrors the envelope
// checks of `tests/test_constructive_engine.py`: bulge and degree-2 chains
// grow linearly (not exponentially), the pinned chain crosses the reach cap
// between 200 and 220 levels, and every subtree stays inside its reach.
// Also proves the bottom-up warm-up survives a 1,900-level bulge chain (no
// recursion) and that `degree2_pinned` only pins long runs.

#include "rna_layout/constructive_envelope.hpp"

#include <cmath>

#include "constructive_test_helpers.hpp"
#include "rna_layout/constructive_engine.hpp"
#include "rna_layout/pair_table.hpp"

using namespace rna_layout;                // NOLINT(google-build-using-namespace)
using namespace rna_layout::constructive;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;
namespace st = rna_layout::structure_tree;

namespace {

st::StructureTree tree_of(const std::string& structure) {
  return st::build_structure_tree(make_pair_map(structure));
}

/// `branch_reach` / `lateral_reach` of the first exterior branch at margin 1.
std::pair<double, double> first_reaches(const std::string& structure) {
  const st::StructureTree tree = tree_of(structure);
  const Envelope envelope(tree, DrawSpacing{}, 1.0);
  const st::Pair pair = tree.exterior().children[0].closing_pair;
  return {envelope.branch_reach(pair), envelope.lateral_reach(pair)};
}

void test_bulge_chain_reach_is_linear() {
  const double short_reach = first_reaches(test::make_bulge_chain(10)).first;
  const double long_reach = first_reaches(test::make_bulge_chain(20)).first;
  expect_true(long_reach / short_reach < 3.0, "bulge chain: reach ratio < 3 for doubled length");
}

void test_degree2_chain_reach_is_bounded() {
  const auto [short_branch, short_lateral] = first_reaches(test::make_degree2_chain(20));
  const auto [long_branch, long_lateral] = first_reaches(test::make_degree2_chain(40));
  expect_true(long_lateral / short_lateral < 3.0, "degree-2 chain: lateral ratio < 3");
  expect_true(long_branch / short_branch < 6.0, "degree-2 chain: branch ratio < 6");
}

void test_pinned_chain_crosses_reach_cap() {
  expect_true(first_reaches(test::make_degree2_chain(200)).first < max_reach,
              "200-level chain under the reach cap");
  expect_true(first_reaches(test::make_degree2_chain(220)).first > max_reach,
              "220-level chain over the reach cap");
}

void test_pinning_needs_a_long_run() {
  const std::string short_chain = test::make_degree2_chain(3);
  const st::StructureTree short_tree = tree_of(short_chain);
  const Envelope short_env(short_tree, DrawSpacing{}, 1.0);
  bool any_pinned = false;
  for (const st::Loop& loop : short_tree.loops) {
    if (loop.closing_pair && loop.children.size() == 2) {
      expect_true(short_env.has_degree2_entry(*loop.closing_pair), "short run: degree-2 entry");
      any_pinned = any_pinned || short_env.degree2_pinned(*loop.closing_pair);
    }
  }
  expect_true(!any_pinned, "a 3-level degree-2 run is never pinned");

  const st::StructureTree long_tree = tree_of(test::make_degree2_chain(10));
  const Envelope long_env(long_tree, DrawSpacing{}, 1.0);
  bool pinned = false;
  for (const st::Loop& loop : long_tree.loops) {
    pinned = pinned || (loop.closing_pair && long_env.degree2_pinned(*loop.closing_pair));
  }
  expect_true(pinned, "a 10-level degree-2 run pins its dominant children");
}

void test_deep_chain_has_no_recursion() {
  const std::string deep = test::make_bulge_chain(1900);  // 3,805 nt
  const st::StructureTree tree = tree_of(deep);
  const Envelope envelope(tree, DrawSpacing{}, 1.0);
  expect_true(envelope.has_branch_reach(tree.exterior().children[0].closing_pair),
              "1,900-level bulge chain: envelope built without recursion");
}

void test_subtree_stays_within_reach() {
  for (const std::string structure :
       {"((...)(...))", "(((...)(...))(...))", "((.(...).)(...)(...))",
        "((((...)(...))(...))((...)(...)))"}) {
    const st::StructureTree tree = tree_of(structure);
    const Envelope envelope(tree, DrawSpacing{}, 1.0);
    const Coords coords = layout(structure, {0.0, 0.0});
    for (const st::Branch& branch : tree.exterior().children) {
      const double reach = envelope.branch_reach(branch.closing_pair);
      const int a = branch.closing_pair.first;
      for (int k = branch.start; k <= branch.end; ++k) {
        const double dist = std::hypot(coords.x[k] - coords.x[a], coords.y[k] - coords.y[a]);
        expect_true(dist <= reach + 1e-6, structure + ": subtree inside its reach");
      }
    }
  }
}

void test_split_and_widths() {
  const st::StructureTree tree = tree_of("((..((...)).))");
  const st::Loop& bulge = tree.loop_for(st::Pair{1, 12});
  expect_true(bulge_split(bulge, bulge.children[0]) == std::pair<int, int>{2, 1},
              "bulge_split counts members before/after the child");
  expect_true(stem_rung_half_width(DrawSpacing{}, 1.0) == 23.0 / 2.0 + 10.0 + 9.0,
              "stem_rung_half_width");
  expect_true(unpaired_half_width(DrawSpacing{}, 2.0) == 11.0, "unpaired_half_width");
}

}  // namespace

int main() {
  test_bulge_chain_reach_is_linear();
  test_degree2_chain_reach_is_bounded();
  test_pinned_chain_crosses_reach_cap();
  test_pinning_needs_a_long_run();
  test_deep_chain_has_no_recursion();
  test_subtree_stays_within_reach();
  test_split_and_widths();
  return rna_layout::test::report("constructive_envelope_test");
}
