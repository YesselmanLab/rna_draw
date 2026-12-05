// ctest: `rna_layout::edit` (`edit.hpp`), the editor's hand edits. Covers the
// loop queries against the structure tree, the clamped helix turn with the
// loop re-spaced, moving a helix with its connectors (rigid piece, neighbours
// untouched, free tail carried, snap to one step) and the whole-drawing
// moves. Plain `main()` returning failures, matching `postpass_test.cpp`.

#include "rna_layout/edit.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "rna_layout/pair_table.hpp"
#include "rna_layout/postpass.hpp"
#include "rna_layout/puzzler.hpp"
#include "rna_layout/structure_tree.hpp"

using namespace rna_layout::edit;  // NOLINT(google-build-using-namespace)
using rna_layout::Coords;
using rna_layout::Vec2;
namespace st = rna_layout::structure_tree;

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

constexpr double exact = 1e-9;
constexpr double pi = 3.14159265358979323846;

// Branch 20-31 hangs off the junction closed by (3, 34), with two unpaired on each side of it.
const std::string junction = "((((..((((....))))..((((....))))..))))";
// Two hairpins on the exterior loop, ten unpaired between them and a free 3' tail.
const std::string two_domains = "((((....))))..........((((....))))...";

Coords layout_of(const std::string& structure) {
  return rna_layout::layout_puzzler(structure, rna_layout::PuzzlerOptions{});
}

double distance(const Coords& coords, int a, int b) {
  return std::hypot(coords.x[b] - coords.x[a], coords.y[b] - coords.y[a]);
}

/// Largest change in any distance between two nucleotides of `[first, last]`.
double distortion(const Coords& before, const Coords& after, int first, int last) {
  double worst = 0.0;
  for (int a = first; a <= last; ++a) {
    for (int b = a + 1; b <= last; ++b) {
      worst = std::max(worst, std::abs(distance(before, a, b) - distance(after, a, b)));
    }
  }
  return worst;
}

double displacement(const Coords& before, const Coords& after, int index) {
  return std::hypot(after.x[index] - before.x[index], after.y[index] - before.y[index]);
}

void test_loop_queries_match_the_structure_tree() {
  for (const std::string& structure : {junction, two_domains, std::string("....")}) {
    const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
    const st::StructureTree tree = st::build_structure_tree(pair_map);
    for (const st::Loop& loop : tree.loops) {
      std::vector<int> expected;
      for (const int member : loop.members) {
        expected.push_back(member);
        const bool closes = loop.closing_pair && (member == loop.closing_pair->first ||
                                                  member == loop.closing_pair->second);
        if (pair_map[member] != -1 && !closes) {
          expected.push_back(pair_map[member]);
        }
      }
      const int opener = loop.closing_pair ? loop.closing_pair->first : exterior;
      expect_true(loop_ring(pair_map, opener) == expected, "loop_ring matches the tree's loop");
    }
    for (int index = 0; index < static_cast<int>(pair_map.size()); ++index) {
      const std::vector<st::Pair>& around = tree.enclosing_pairs[static_cast<std::size_t>(index)];
      const std::size_t own = pair_map[index] == -1 ? 0 : 1;
      const int expected = around.size() > own ? around[around.size() - 1 - own].first : exterior;
      expect_true(parent_opener(pair_map, index) == expected, "parent_opener matches the tree");
    }
  }
}

void test_turn_stops_at_its_limit_and_keeps_the_loop_round() {
  const std::vector<int> pair_map = rna_layout::make_pair_map(junction);
  const Coords before = layout_of(junction);
  const Hinge hinge{20, loop_center(before, pair_map, 3)};
  const Swing swing = swing_limits(before, pair_map, hinge);
  expect_true(swing.lowest < 0.0 && swing.highest > 0.0, "the helix can swing both ways");
  expect_true(swing.highest < 120.0 * pi / 180.0, "a neighbouring helix narrows the swing");

  Coords turned = before;
  rotate_helix(turned, pair_map, hinge, swing, 10.0);
  const Swing after = swing_limits(turned, pair_map, hinge);
  const double moved_by = std::remainder(after.reference - swing.reference, 2.0 * pi);
  expect_true(std::abs(moved_by - swing.highest) < exact, "an over-large turn stops at the limit");
  expect_true(distortion(before, turned, 20, 31) < exact, "the turned helix stays rigid");
  expect_true(displacement(before, turned, 6) < exact, "the other helix stays put");

  respace_loop(turned, pair_map, 3, hinge.pivot);
  const double radius = std::hypot(turned.x[18] - hinge.pivot.x, turned.y[18] - hinge.pivot.y);
  for (const int unpaired : {4, 5, 19, 32, 33}) {
    const double own =
        std::hypot(turned.x[unpaired] - hinge.pivot.x, turned.y[unpaired] - hinge.pivot.y);
    expect_true(std::abs(own - radius) < exact, "re-spaced nucleotides share one circle");
  }
  const auto angle_of = [&](int index) {
    return std::atan2(turned.y[index] - hinge.pivot.y, turned.x[index] - hinge.pivot.x);
  };
  const double first_step = std::remainder(angle_of(18) - angle_of(17), 2.0 * pi);
  expect_true(
      std::abs(std::remainder(angle_of(19) - angle_of(18), 2.0 * pi) - first_step) < exact &&
          std::abs(std::remainder(angle_of(20) - angle_of(19), 2.0 * pi) - first_step) < exact,
      "a re-spaced run is evenly spaced around the circle");
}

void test_respacing_keeps_a_run_longer_than_half_the_loop_in_place() {
  // The run of nine between the two hairpins covers more than half of the loop's circle.
  const std::string wide =
      "..(((.(((((.(((((((((.......))).)))))).........(((((((.....))))))).))))....)))).";
  const std::vector<int> pair_map = rna_layout::make_pair_map(wide);
  const Coords before = layout_of(wide);
  const int opener = parent_opener(pair_map, 12);
  const Hinge hinge{12, loop_center(before, pair_map, opener)};
  const Swing swing = swing_limits(before, pair_map, hinge);
  const auto step = [](const Coords& coords, int a, int b) {
    return std::hypot(coords.x[a] - coords.x[b], coords.y[a] - coords.y[b]);
  };
  for (const double angle : {-0.2, 0.2, -10.0, 10.0}) {
    Coords turned = before;
    rotate_helix(turned, pair_map, hinge, swing, angle);
    respace_loop(turned, pair_map, opener, hinge.pivot);
    expect_true(step(turned, 11, 12) < step(turned, opener, 12) &&
                    step(turned, opener, 11) < step(turned, opener, 12),
                "a nucleotide stays between the two stem ends it joins");
    expect_true(step(turned, 38, 39) < 2.0 * step(before, 38, 39),
                "a long run is not wound the other way round the loop");
  }
}

void test_move_carries_the_piece_and_its_connectors() {
  const std::vector<int> pair_map = rna_layout::make_pair_map(two_domains);
  const Coords before = layout_of(two_domains);

  Coords still = before;
  move_branch(still, pair_map, 22, {0.0, 0.0}, false);
  double drift = 0.0;
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    drift = std::max(drift, displacement(before, still, i));
  }
  expect_true(drift < exact, "a move by nothing changes nothing");

  Coords moved = before;
  move_branch(moved, pair_map, 22, {7.0, -40.0}, false);
  expect_true(distortion(before, moved, 22, 33) < exact, "the moved helix stays rigid");
  expect_true(std::abs(displacement(before, moved, 22) - std::hypot(7.0, 40.0)) < exact,
              "the helix moves by the offset");
  expect_true(distortion(before, moved, 0, 11) < exact && displacement(before, moved, 11) < exact,
              "the neighbouring helix stays put");
  expect_true(distortion(before, moved, 33, 36) < exact, "the free tail is carried rigidly");
  const double stretch = distance(moved, 11, 22) / distance(before, 11, 22);
  for (int i = 11; i < 22; ++i) {
    const double step = distance(moved, i, i + 1) / distance(before, i, i + 1);
    expect_true(std::abs(step - stretch) < exact, "the connector stretches evenly with its gap");
  }
}

void test_move_snaps_to_one_step_from_a_neighbor() {
  const std::vector<int> pair_map = rna_layout::make_pair_map(two_domains);
  const Coords before = layout_of(two_domains);
  const double step = rna_layout::postpass::median_backbone_step(before);
  // Bring the second hairpin to 1.2 steps from the first, measured where they
  // are nearest (their loops, which are wider than the stems): inside the snap window.
  int nearest_own = 22;
  int nearest_other = 0;
  for (int own = 22; own <= 33; ++own) {
    for (int other = 0; other <= 10; ++other) {
      if (distance(before, own, other) < distance(before, nearest_own, nearest_other)) {
        nearest_own = own;
        nearest_other = other;
      }
    }
  }
  const double share = 1.0 - 1.2 * step / distance(before, nearest_own, nearest_other);
  const Vec2 offset{(before.x[nearest_other] - before.x[nearest_own]) * share,
                    (before.y[nearest_other] - before.y[nearest_own]) * share};

  Coords loose = before;
  move_branch(loose, pair_map, 22, offset, false);
  Coords snapped = before;
  move_branch(snapped, pair_map, 22, offset, true);
  double nearest_loose = std::numeric_limits<double>::infinity();
  double nearest_snapped = nearest_loose;
  for (int own = 22; own <= 33; ++own) {
    for (int other = 0; other <= 10; ++other) {
      nearest_loose = std::min(nearest_loose, distance(loose, own, other));
      nearest_snapped = std::min(nearest_snapped, distance(snapped, own, other));
    }
  }
  expect_true(std::abs(nearest_loose - step) > 0.05 * step,
              "without snapping the gap is off a step");
  expect_true(std::abs(nearest_snapped - step) < exact, "snapping rests the piece one step away");
}

void test_whole_drawing_moves() {
  const Coords before = layout_of(junction);
  const double step = rna_layout::postpass::median_backbone_step(before);

  Coords scaled = before;
  scale_drawing(scaled, 2.0);
  expect_true(std::abs(rna_layout::postpass::median_backbone_step(scaled) - 2.0 * step) < exact,
              "scaling doubles every step");

  Coords flipped = before;
  flip_drawing(flipped);
  expect_true(
      std::abs(flipped.y[7] - before.y[7]) < exact && displacement(before, flipped, 7) > 0.0,
      "a flip mirrors left to right");
  flip_drawing(flipped);
  expect_true(displacement(before, flipped, 7) < exact, "two flips undo each other");

  Coords upright = before;
  orient_drawing(upright, pi / 2.0);
  const std::optional<double> axis = principal_angle(upright);
  expect_true(axis && std::abs(*axis - pi / 2.0) < 1e-6,
              "orienting puts the long axis where asked");
  expect_true(distortion(before, upright, 0, 37) < exact, "orienting keeps the drawing rigid");

  Coords shifted = before;
  translate(shifted, {0, 5}, {3.0, 4.0});
  expect_true(std::abs(displacement(before, shifted, 5) - 5.0) < exact &&
                  displacement(before, shifted, 1) < exact,
              "translate moves only the listed nucleotides");
  expect_true(!principal_angle(Coords{{1.0}, {1.0}}), "a single point has no long axis");
}

}  // namespace

int main() {
  test_loop_queries_match_the_structure_tree();
  test_turn_stops_at_its_limit_and_keeps_the_loop_round();
  test_respacing_keeps_a_run_longer_than_half_the_loop_in_place();
  test_move_carries_the_piece_and_its_connectors();
  test_move_snaps_to_one_step_from_a_neighbor();
  test_whole_drawing_moves();
  if (g_failures == 0) {
    std::cout << "edit_test: all passed\n";
  }
  return g_failures == 0 ? 0 : 1;
}
