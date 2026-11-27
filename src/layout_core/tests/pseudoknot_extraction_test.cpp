// ctest: `rna_layout::pseudoknot` extraction (`pseudoknot_extraction.hpp`),
// port of `rna_draw/layout/pseudoknot/extraction.py`. Mirrors
// `tests/test_pseudoknot_extraction.py`: crossing detection and the
// maximum-weight nested subset (exact search and the forced greedy path).
// The bpRNA-corpus checks there are covered by the 200-structure parity
// fixture (`tests/test_pseudoknot_parity.py`).

#include "rna_layout/pseudoknot_extraction.hpp"

#include "constructive_test_helpers.hpp"
#include "rna_layout/pipeline.hpp"

using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;

namespace {

const std::string h_type_short = "((([[[)))]]]";

void test_stems_cross() {
  const Stem a{0, 8, 1};
  const Stem b{3, 11, 1};
  expect_true(stems_cross(a, b) && stems_cross(b, a), "stems_cross: interleaved stems cross");
  expect_true(!stems_cross({0, 10, 1}, {2, 5, 1}), "stems_cross: nested stems do not");
  expect_true(!stems_cross({0, 2, 1}, {4, 6, 1}), "stems_cross: disjoint stems do not");
}

void test_max_nested_subset() {
  const std::vector<Stem> h_stems = group_stems(parse_all_pairs(h_type_short));
  const NestedSplit split = max_nested_subset(h_stems);
  expect_true(split.retained.size() == 1 && split.crossing.size() == 1,
              "max_nested_subset: H-type drops one of two equal stems");
  // Python keeps the first stem in `sorted(involved, key=-weight)` order on
  // a tie (exclude-first search), i.e. the second stem is retained.
  expect_true(split.retained == std::vector<Stem>{h_stems[1]} &&
                  split.crossing == std::vector<Stem>{h_stems[0]},
              "max_nested_subset: tie broken as Python's search does");

  const std::vector<Stem> nested_stems = group_stems(parse_all_pairs("((()))"));
  const NestedSplit nested = max_nested_subset(nested_stems);
  expect_true(nested.retained == nested_stems && nested.crossing.empty(),
              "max_nested_subset: no crossings retains everything");

  const std::string reconstructed = nested_secstruct(12, stem_pairs(split.retained));
  expect_true(rna_layout::is_pseudoknot_free(reconstructed),
              "max_nested_subset: retained subset is pseudoknot-free");

  const NestedSplit greedy = max_nested_subset(h_stems, 0);
  expect_true(greedy.retained.size() == 1 && greedy.crossing.size() == 1,
              "max_nested_subset: forced greedy path finds the same optimum");

  const Stem heavy{0, 9, 5};
  const Stem b{2, 11, 2};
  const Stem c{4, 13, 1};
  const NestedSplit triangle = max_nested_subset({heavy, b, c});
  expect_true(
      triangle.retained == std::vector<Stem>{heavy} && triangle.crossing == std::vector<Stem>{b, c},
      "max_nested_subset: three-way crossing keeps the heaviest stem");
}

}  // namespace

int main() {
  test_stems_cross();
  test_max_nested_subset();
  return rna_layout::test::report("pseudoknot_extraction_test");
}
