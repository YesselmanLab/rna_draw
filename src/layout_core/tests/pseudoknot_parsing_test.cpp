// ctest: `rna_layout::pseudoknot` parsing (`pseudoknot_parsing.hpp`), port
// of `rna_draw/layout/pseudoknot/parsing.py`. Mirrors
// `tests/test_pseudoknot_parsing.py`: multi-bracket parsing, stem grouping,
// stem pairs and the nested `()`-only round trip.

#include "rna_layout/pseudoknot_parsing.hpp"

#include <stdexcept>

#include "constructive_test_helpers.hpp"
#include "rna_layout/pair_table.hpp"

using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;

namespace {

void test_parse_all_pairs() {
  expect_true(parse_all_pairs("((([[[)))]]]") ==
                  std::vector<Pair>{{0, 8}, {1, 7}, {2, 6}, {3, 11}, {4, 10}, {5, 9}},
              "parse_all_pairs: H-type example returns six pairs");
  expect_true(parse_all_pairs("((()))") == std::vector<Pair>{{0, 5}, {1, 4}, {2, 3}},
              "parse_all_pairs: nested-only structure");
  expect_true(parse_all_pairs("(<>)") == std::vector<Pair>{{0, 3}, {1, 2}},
              "parse_all_pairs: all bracket families");
  expect_true(parse_all_pairs("....").empty(), "parse_all_pairs: unpaired only");
  expect_true(parse_all_pairs("(((.").empty(), "parse_all_pairs: unbalanced left unpaired");
  std::string message;
  try {
    (void)parse_all_pairs("(((xyz");
  } catch (const std::invalid_argument& error) {
    message = error.what();
  }
  expect_true(message == "secstruct contains unsupported character(s): ['x', 'y', 'z']",
              "parse_all_pairs: rejects unsupported characters with Python's message");
}

void test_group_stems() {
  expect_true(
      group_stems(parse_all_pairs("((([[[)))]]]")) == std::vector<Stem>{{0, 8, 3}, {3, 11, 3}},
      "group_stems: H-type example returns two stems");
  expect_true(group_stems(parse_all_pairs("((()))")) == std::vector<Stem>{{0, 5, 3}},
              "group_stems: nested-only gives one stem");
  expect_true(group_stems({}).empty(), "group_stems: no pairs, no stems");
  expect_true(group_stems(parse_all_pairs("(())..(())")) == std::vector<Stem>{{0, 3, 2}, {6, 9, 2}},
              "group_stems: two disjoint stacked stems stay separate");
}

void test_stem_pairs() {
  expect_true(Stem{0, 8, 3}.pairs() == std::vector<Pair>{{0, 8}, {1, 7}, {2, 6}},
              "Stem::pairs: outermost first");
  expect_true(stem_pairs({{0, 2, 1}, {4, 6, 1}}) == std::vector<Pair>{{0, 2}, {4, 6}},
              "stem_pairs: flattens stems in order");
  expect_true(Stem{5, 9, 1}.pairs() == std::vector<Pair>{{5, 9}}, "Stem::pairs: length one");
}

void test_nested_round_trip() {
  for (const std::string structure :
       {"((()))", "((((....))))", "..((..))..", "....", "([{...}])."}) {
    const std::vector<Pair> pairs = stem_pairs(group_stems(parse_all_pairs(structure)));
    const int n = static_cast<int>(structure.size());
    std::vector<int> expected(structure.size(), -1);
    for (const auto& [i, j] : pairs) {
      expected[i] = j;
      expected[j] = i;
    }
    expect_true(rna_layout::make_pair_map(nested_secstruct(n, pairs)) == expected,
                "nested_secstruct round trip: " + structure);
  }
  expect_true(nested_secstruct(6, {{0, 5}, {1, 4}}) == "((..))",
              "nested_secstruct: dots and parentheses only");
  expect_true(nested_secstruct(4, {}) == "....", "nested_secstruct: all unpaired");
}

}  // namespace

int main() {
  test_parse_all_pairs();
  test_group_stems();
  test_stem_pairs();
  test_nested_round_trip();
  return rna_layout::test::report("pseudoknot_parsing_test");
}
