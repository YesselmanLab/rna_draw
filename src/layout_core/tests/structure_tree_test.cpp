// ctest: `rna_layout::structure_tree` (`structure_tree.hpp`), port of
// `rna_draw/layout/structure_tree.py`. Hand-built cases pin loop creation
// order (post-order, exterior last), member/child order, LCA resolution and
// stem collapsing; a 2,000-bp staircase proves the explicit-stack descent
// does not overflow. Golden parity on real structures lives in
// `tests/test_structure_tree_parity.py`. Plain `main()` returning failures,
// matching `overlap_check_test.cpp`.

#include "rna_layout/structure_tree.hpp"

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rna_layout/pair_table.hpp"

using namespace rna_layout::structure_tree;  // NOLINT(google-build-using-namespace)
using rna_layout::make_pair_map;

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

StructureTree tree_of(const std::string& structure) {
  return build_structure_tree(make_pair_map(structure));
}

bool closes(const Loop& loop, int i, int j) {
  return loop.closing_pair && *loop.closing_pair == Pair{i, j};
}

void test_hairpin_post_order() {
  const StructureTree tree = tree_of("((...))");
  expect_true(tree.loops.size() == 3, "hairpin: hairpin loop + stack loop + exterior");
  expect_true(closes(tree.loops[0], 1, 5), "hairpin: innermost loop closes first");
  expect_true(tree.loops[0].members == std::vector<int>{1, 2, 3, 4, 5}, "hairpin: loop members");
  expect_true(tree.loops[1].members == std::vector<int>{0, 1, 6}, "hairpin: stack members");
  expect_true(!tree.loops[2].closing_pair, "hairpin: exterior is last");
  expect_true(&tree.exterior() == &tree.loops[2], "hairpin: exterior() is loops.back()");
  expect_true(tree.exterior().members == std::vector<int>{0}, "hairpin: exterior members");
  expect_true(tree.enclosing_pairs[0] == std::vector<Pair>{{0, 6}}, "hairpin: pair endpoint stack");
  expect_true(tree.enclosing_pairs[3] == (std::vector<Pair>{{0, 6}, {1, 5}}),
              "hairpin: loop nt stack, outermost first");
}

void test_bulge() {
  const StructureTree tree = tree_of("((..((...))))");
  const Loop& bulge = tree.loop_for(Pair{1, 11});
  expect_true(bulge.members == (std::vector<int>{1, 2, 3, 4, 11}), "bulge: members");
  expect_true(bulge.children.size() == 1 && bulge.children[0] == Branch{{4, 10}, 4, 10},
              "bulge: one child branch");
}

void test_three_way_junction_child_order() {
  const StructureTree tree = tree_of("(.(...).(...).)");
  const Loop& junction = tree.loop_for(Pair{0, 14});
  expect_true(junction.children.size() == 2, "3-way: two children");
  expect_true(junction.children[0].closing_pair == Pair{2, 6}, "3-way: 5' child first");
  expect_true(junction.children[1].closing_pair == Pair{8, 12}, "3-way: 3' child second");
  expect_true(junction.members == (std::vector<int>{0, 1, 2, 7, 8, 13, 14}), "3-way: members");
  expect_true(closes(tree.loops[0], 2, 6) && closes(tree.loops[1], 8, 12),
              "3-way: children close before their parent");
}

void test_exterior_dangling_ends() {
  const StructureTree tree = tree_of("..(...)..");
  expect_true(tree.exterior().members == (std::vector<int>{0, 1, 2, 7, 8}),
              "dangling: exterior members include tails and branch opener");
  expect_true(tree.enclosing_pairs[0].empty() && tree.enclosing_pairs[8].empty(),
              "dangling: tail nucleotides have empty stacks");
}

void test_consecutive_stems_and_collapse() {
  const StructureTree tree = tree_of("((...))((...))");
  expect_true(tree.exterior().children.size() == 2, "consecutive: two top-level branches");
  const auto [depth, bottom] = collapse_stem(tree, Pair{7, 13});
  expect_true(depth == 2, "consecutive: collapse_stem counts both stacked pairs");
  expect_true(closes(*bottom, 8, 12), "consecutive: collapse_stem stops at the hairpin");
}

void test_deep_staircase_does_not_overflow() {
  constexpr int stem_pairs = 2000;
  const std::string structure =
      std::string(stem_pairs, '(') + "..." + std::string(stem_pairs, ')');
  const StructureTree tree = tree_of(structure);
  expect_true(tree.loops.size() == stem_pairs + 1, "staircase: one loop per pair + exterior");
  expect_true(tree.enclosing_pairs[stem_pairs + 1].size() == stem_pairs,
              "staircase: hairpin nt sits under every pair");
  const auto [depth, bottom] = collapse_stem(tree, Pair{0, 2 * stem_pairs + 2});
  expect_true(depth == stem_pairs, "staircase: collapse_stem walks the whole stem");
  expect_true(bottom->members.size() == 5, "staircase: bottom is the 3-nt hairpin");
}

void test_lca_cases() {
  const StructureTree tree = tree_of("(.(...).(...).)..");
  const LcaResult same_loop = lca_loop_and_branches(tree, 3, 5);
  expect_true(closes(*same_loop.loop, 2, 6), "lca: same hairpin loop");
  expect_true(!same_loop.branch_a && !same_loop.branch_b, "lca: bare members have no branch");

  const LcaResult siblings = lca_loop_and_branches(tree, 4, 10);
  expect_true(closes(*siblings.loop, 0, 14), "lca: siblings meet at the junction");
  expect_true(siblings.branch_a && siblings.branch_a->closing_pair == Pair{2, 6},
              "lca: side A branch");
  expect_true(siblings.branch_b && siblings.branch_b->closing_pair == Pair{8, 12},
              "lca: side B branch");

  const LcaResult parent_child = lca_loop_and_branches(tree, 1, 4);
  expect_true(closes(*parent_child.loop, 0, 14), "lca: parent/child meet at the parent");
  expect_true(!parent_child.branch_a && parent_child.branch_b, "lca: only the child side branches");

  const LcaResult exterior = lca_loop_and_branches(tree, 4, 16);
  expect_true(!exterior.loop->closing_pair, "lca: tail vs nested meets at the exterior");
  expect_true(exterior.branch_a && exterior.branch_a->closing_pair == Pair{0, 14},
              "lca: exterior side A is the top-level branch");
  expect_true(!exterior.branch_b, "lca: the tail is a bare exterior member");
}

void test_refusals() {
  bool threw = false;
  try {
    (void)build_structure_tree({2, 3, 0, 1});  // crossing pairs (pseudoknot)
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  expect_true(threw, "pseudoknot pair_map is refused");

  threw = false;
  const StructureTree tree = tree_of("(...)");
  try {
    (void)tree.loop_for(Pair{1, 3});
  } catch (const std::out_of_range&) {
    threw = true;
  }
  expect_true(threw, "loop_for on a non-pair throws out_of_range");

  const StructureTree empty = build_structure_tree({});
  expect_true(empty.loops.size() == 1 && empty.exterior().members.empty(),
              "empty input: a lone empty exterior loop");
}

void test_loop_center() {
  const auto [cx, cy] = loop_center({0, 2}, {0.0, 5.0, 4.0}, {1.0, 9.0, 3.0});
  expect_true(cx == 2.0 && cy == 2.0, "loop_center: mean of the listed members only");
}

}  // namespace

int main() {
  test_hairpin_post_order();
  test_bulge();
  test_three_way_junction_child_order();
  test_exterior_dangling_ends();
  test_consecutive_stems_and_collapse();
  test_deep_staircase_does_not_overflow();
  test_lca_cases();
  test_refusals();
  test_loop_center();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "structure_tree_test: all checks passed\n";
  return 0;
}
