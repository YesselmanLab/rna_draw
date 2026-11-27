// ctest: `rna_layout::constructive::compact_layout`
// (`constructive_compaction.hpp`), port of
// `rna_draw/layout/constructive/compaction.py`. Mirrors
// `tests/test_constructive_compaction.py`: the engine's compacted layouts
// are clean, compaction never grows the bounding box (its local checks do
// not promise a globally clean result: the engine re-checks), and loose
// multiloops shrink at least 2x; plus the deadline and trace contracts.

#include "rna_layout/constructive_compaction.hpp"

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

/// The sound (margin 1) placement and its compaction, unbounded.
struct Compacted {
  Coords sound;
  Coords compact;
  std::vector<PassStep> trace;
};

Compacted compact(const std::string& structure) {
  const std::vector<int> pair_map = make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const SoundLayout sound = build_verified(tree, pair_map, structure);
  Compacted out{sound.coords, {}, {}};
  out.compact = compact_layout(sound.coords, pair_map, sound.envelope, {0.0, &out.trace});
  return out;
}

void test_compaction_stays_clean() {
  for (const std::string structure :
       {test::make_multiloop(4, 6), test::make_multiloop(6, 8), std::string("(((...)(...))(...))"),
        std::string("((((...)(...)(...)))(...))"), test::repeat("((...))", 4),
        std::string("...((...))...")}) {
    expect_true(test::is_clean(layout(structure, {0.0, 0.0}), structure),
                structure + ": compacted layout clean");
  }
}

void test_compaction_shrinks_loose_multiloops() {
  for (const std::string structure :
       {test::make_multiloop(4, 6), test::make_multiloop(6, 8), test::make_multiloop(5, 10)}) {
    const Compacted result = compact(structure);
    expect_true(test::is_clean(result.compact, structure), structure + ": compacted clean");
    expect_true(bbox_area(result.compact) <= bbox_area(result.sound) / 2.0,
                structure + ": at least a 2x area reduction");
    expect_true(std::any_of(result.trace.begin(), result.trace.end(),
                            [](const PassStep& step) { return step.accepted; }),
                structure + ": trace records an accepted repack");
  }
}

void test_compaction_is_monotone() {
  std::vector<std::string> structures{
      test::make_multiloop(3, 4),   test::make_multiloop(4, 6), "(((...)(...))(...))",
      "((((...)(...)(...)))(...))", "((...)((...)(...)))",      test::repeat("((...))", 3),
      test::repeat("((...))", 5),   "..((...))..((...))..",     "(((((...))).))"};
  for (unsigned seed = 0; seed < 20; ++seed) {
    structures.push_back(test::random_structure(seed, 50));
  }
  for (const std::string& structure : structures) {
    try {
      const Compacted result = compact(structure);
      expect_true(bbox_area(result.compact) <= bbox_area(result.sound) + 1e-6,
                  structure + ": compaction never grows the box");
    } catch (const EngineError&) {
      // Python's fuzz case returns early on EngineError too.
    }
  }
}

void test_expired_deadline_changes_nothing() {
  const std::string structure = test::make_multiloop(5, 6);
  const std::vector<int> pair_map = make_pair_map(structure);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const SoundLayout sound = build_verified(tree, pair_map, structure);
  const Coords out = compact_layout(sound.coords, pair_map, sound.envelope, {1e-12, nullptr});
  expect_true(out.x == sound.coords.x && out.y == sound.coords.y,
              "an already-expired deadline leaves the layout untouched");
}

}  // namespace

int main() {
  test_compaction_stays_clean();
  test_compaction_shrinks_loose_multiloops();
  test_compaction_is_monotone();
  test_expired_deadline_changes_nothing();
  return rna_layout::test::report("constructive_compaction_test");
}
