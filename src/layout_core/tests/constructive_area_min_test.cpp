// ctest: `rna_layout::constructive::rotate_branches`
// (`constructive_area_min.hpp`), port of
// `rna_draw/layout/constructive/area_min.py` (which has no Python unit test
// of its own; its golden parity is in `tests/test_constructive_parity.py`).
// Checks the pass's contract: every kept rotation strictly shrinks the box,
// the pass never grows it, pinned/bulge-only structures are left alone,
// and an expired deadline changes nothing.

#include "rna_layout/constructive_area_min.hpp"

#include <algorithm>

#include "constructive_test_helpers.hpp"
#include "rna_layout/constructive_engine.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/types.hpp"

using namespace rna_layout;                // NOLINT(google-build-using-namespace)
using namespace rna_layout::constructive;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;
namespace st = rna_layout::structure_tree;

namespace {

double bbox_area(const Coords& coords) {
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  return std::max(*max_x - *min_x, 1e-9) * std::max(*max_y - *min_y, 1e-9);
}

struct Rotated {
  Coords sound;
  Coords rotated;
  std::vector<PassStep> trace;
};

Rotated rotate(const std::string& structure, double budget_s = 0.0) {
  const std::vector<int> pair_map = make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const SoundLayout sound = build_verified(tree, pair_map, structure);
  Rotated out{sound.coords, {}, {}};
  out.rotated = rotate_branches(sound.coords, pair_map, sound.envelope, {budget_s, &out.trace});
  return out;
}

void test_rotation_never_grows_the_box() {
  std::vector<std::string> structures{"((...))..((...))", test::make_multiloop(4, 6),
                                      "(((...)(...))(...))", "((((...)(...))(...))((...)(...)))",
                                      test::repeat("((...))", 5)};
  for (unsigned seed = 0; seed < 20; ++seed) {
    structures.push_back(test::random_structure(seed, 60));
  }
  for (const std::string& structure : structures) {
    try {
      const Rotated result = rotate(structure);
      expect_true(bbox_area(result.rotated) <= bbox_area(result.sound) + 1e-6,
                  structure + ": rotation never grows the box");
      double previous = bbox_area(result.sound);
      for (const PassStep& step : result.trace) {
        expect_true(step.value < previous, structure + ": every tried candidate beats the box");
        if (step.accepted) {
          previous = step.value;
        }
      }
    } catch (const EngineError&) {
      // Not constructible; nothing to rotate.
    }
  }
}

void test_rotation_moves_a_wide_exterior() {
  const Rotated result = rotate(test::repeat("((((((...))))))", 3));
  expect_true(std::any_of(result.trace.begin(), result.trace.end(),
                          [](const PassStep& step) { return step.accepted; }),
              "three tall hairpins on a line: some rotation is kept");
}

void test_bulge_chain_is_left_alone() {
  const Rotated result = rotate(test::make_bulge_chain(8));
  // Only the exterior's single branch is a candidate; bulge loops never rotate.
  for (const PassStep& step : result.trace) {
    expect_true(step.opener == 0, "bulge chain: only the exterior branch is tried");
  }
}

void test_expired_deadline_changes_nothing() {
  const Rotated result = rotate(test::make_multiloop(5, 6), 1e-12);
  expect_true(result.rotated.x == result.sound.x && result.rotated.y == result.sound.y &&
                  result.trace.empty(),
              "an already-expired deadline leaves the layout untouched");
}

}  // namespace

int main() {
  test_rotation_never_grows_the_box();
  test_rotation_moves_a_wide_exterior();
  test_bulge_chain_is_left_alone();
  test_expired_deadline_changes_nothing();
  return rna_layout::test::report("constructive_area_min_test");
}
