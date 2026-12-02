// ctest: `rna_layout::postpass` (`postpass.hpp`), port of
// `rna_draw/layout/postpass.py`. Covers the rigid moves (exact rigidity,
// stems stay straight under inflation), loop tightening, a hand case one rotation fixes,
// the never-worse guarantee over 200 random perturbations, and the
// `max_moves`/`time_budget_s` stops. Golden parity against Python lives in
// `tests/test_postpass_parity.py`. Plain `main()` returning failures,
// matching `overlap_check_test.cpp`.

#include "rna_layout/postpass.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "rna_layout/pair_table.hpp"
#include "rna_layout/puzzler.hpp"

using namespace rna_layout::postpass;  // NOLINT(google-build-using-namespace)
using rna_layout::Coords;
namespace st = rna_layout::structure_tree;

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

constexpr double rigid_tol = 1e-12;
constexpr double pi = 3.14159265358979323846;

// A two-hairpin multiloop whose default puzzler layout is clean at the
// post-pass radius; branch 20-31 hangs off the junction closed by (3, 34).
const std::string two_hairpin_multiloop = "((((..((((....))))..((((....))))..))))";

double distance(const Coords& coords, int a, int b) {
  return std::hypot(coords.x[a] - coords.x[b], coords.y[a] - coords.y[b]);
}

int count_overlaps(const Coords& coords, const std::vector<int>& pair_map) {
  return rna_layout::overlap::check_overlaps(coords.x, coords.y, pair_map, PostPassConfig{}.params)
      .num_overlaps();
}

Coords puzzler_layout(const std::string& structure) {
  return rna_layout::layout_puzzler(structure, rna_layout::PuzzlerOptions{});
}

void test_rotate_and_translate_square() {
  Coords square{{0.0, 1.0, 1.0, 0.0, 5.0}, {0.0, 0.0, 1.0, 1.0, 5.0}};
  rotate_range(square, {0, 3}, {0.5, 0.5}, pi / 2);
  expect_true(std::abs(square.x[0] - 1.0) < rigid_tol && std::abs(square.y[0]) < rigid_tol,
              "rotate: corner (0,0) goes to (1,0) under +90deg about the center");
  expect_true(std::abs(distance(square, 0, 2) - std::sqrt(2.0)) < rigid_tol,
              "rotate: diagonal length preserved");
  expect_true(square.x[4] == 5.0 && square.y[4] == 5.0, "rotate: outside the range untouched");

  translate_range(square, {1, 2}, {2.0, -3.0});
  expect_true(std::abs(square.x[1] - 3.0) < rigid_tol && std::abs(square.y[1] + 2.0) < rigid_tol,
              "translate: shifts by exactly the offset");
  expect_true(std::abs(distance(square, 1, 2) - 1.0) < rigid_tol, "translate: edge preserved");
}

void test_inflate_keeps_stem_chords_rigid() {
  const std::vector<int> pair_map = rna_layout::make_pair_map(two_hairpin_multiloop);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const st::Loop& junction = tree.loop_for(st::Pair{3, 34});
  const Coords before = puzzler_layout(two_hairpin_multiloop);
  Coords after = before;
  inflate_loop(after, junction, pair_map, 1.5);

  for (const st::Branch& branch : junction.children) {
    const auto [i, j] = branch.closing_pair;
    expect_true(std::abs(distance(after, i, j) - distance(before, i, j)) < rigid_tol,
                "inflate: every child's closing-pair chord keeps its length");
    expect_true(std::abs(distance(after, branch.start, branch.end - 2) -
                         distance(before, branch.start, branch.end - 2)) < rigid_tol,
                "inflate: child branch interior stays rigid");
  }
  expect_true(after.x[3] == before.x[3] && after.y[34] == before.y[34],
              "inflate: the loop's own closing pair does not move");
  expect_true(distance(after, 4, 5) > distance(before, 4, 5),
              "inflate: unpaired members spread apart");
}

void test_tighten_pulls_a_stretched_loop_back() {
  const std::vector<int> pair_map = rna_layout::make_pair_map(two_hairpin_multiloop);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const st::Loop& junction = tree.loop_for(st::Pair{3, 34});
  const Coords relaxed = puzzler_layout(two_hairpin_multiloop);
  Coords stretched = relaxed;
  inflate_loop(stretched, junction, pair_map, 3.0);
  const auto longest_step = [&](const Coords& coords) {
    double longest = 0.0;
    for (int k = 0; k + 1 < static_cast<int>(pair_map.size()); ++k) {
      longest = std::max(longest, distance(coords, k, k + 1));
    }
    return longest;
  };
  const double step = median_backbone_step(relaxed);
  expect_true(longest_step(stretched) > 2 * step && count_overlaps(stretched, pair_map) == 0,
              "tighten: the fixture has a stretched, clean loop");

  const Coords tight = tighten_loops(stretched, pair_map, PostPassConfig{}.params);
  expect_true(longest_step(tight) < 1.01 * step, "tighten: every step is back to normal");
  expect_true(count_overlaps(tight, pair_map) == 0, "tighten: still clean");
  bool stems_are_rigid = true;
  for (int k = 0; k < static_cast<int>(pair_map.size()); ++k) {
    const int partner = pair_map[k];
    stems_are_rigid =
        stems_are_rigid && (partner < k || std::abs(distance(tight, k, partner) -
                                                    distance(relaxed, k, partner)) < 1e-9);
  }
  expect_true(stems_are_rigid, "tighten: no pair changes length");
  expect_true(tight.x[0] == stretched.x[0] && tight.y[37] == stretched.y[37],
              "tighten: the closing stem stays put");

  // A dirty layout is not this pass's to change.
  Coords dirty = relaxed;
  rotate_range(dirty, IndexRange{20, 31}, st::loop_center(junction.members, dirty.x, dirty.y), pi);
  if (count_overlaps(dirty, pair_map) > 0) {
    const Coords same = tighten_loops(dirty, pair_map, PostPassConfig{}.params);
    expect_true(same.x == dirty.x && same.y == dirty.y, "tighten: a dirty input comes back as is");
  }
}

void test_one_rotation_fixes_hand_case() {
  // Rotating branch 20-31 by +11deg about the junction centroid creates 3
  // witnesses (the branch base slides along the junction ring); the first
  // improving candidate is the -10deg rotation, which clears all of them.
  const std::vector<int> pair_map = rna_layout::make_pair_map(two_hairpin_multiloop);
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  const st::Loop& junction = tree.loop_for(st::Pair{3, 34});
  Coords dirty = puzzler_layout(two_hairpin_multiloop);
  expect_true(count_overlaps(dirty, pair_map) == 0, "hand case: base layout is clean");
  rotate_range(dirty, {20, 31}, st::loop_center(junction.members, dirty.x, dirty.y),
               11.0 * (pi / 180.0));
  expect_true(count_overlaps(dirty, pair_map) > 0, "hand case: perturbed layout is dirty");

  const PostPassResult result = remove_overlaps(dirty, pair_map);
  expect_true(result.moves_applied == 1, "hand case: exactly one move");
  expect_true(result.overlaps_after == 0, "hand case: cleared");
  expect_true(result.trace == std::vector<std::string>{"rotate 20-31 by -10deg"},
              "hand case: the move is the -10deg rotation, Python's label");
}

void test_never_worse_over_random_perturbations() {
  const std::string structure = "((((...((((....))))...((((....))))...((((....))))...))))";
  const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
  const Coords base = puzzler_layout(structure);
  bool all_monotone = true;
  bool all_counts_honest = true;
  int improved_inputs = 0;
  for (unsigned seed = 0; seed < 200; ++seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> jitter(0.0, 3.0);  // near-clean, the post-pass regime
    Coords perturbed = base;
    for (std::size_t i = 0; i < perturbed.x.size(); ++i) {
      perturbed.x[i] += jitter(rng);
      perturbed.y[i] += jitter(rng);
    }
    PostPassConfig config;
    if (seed % 2 == 1) {
      config.nudge_depth_multiples = {1.1, 1.5, 2.0, 3.0};
    }
    const PostPassResult result = remove_overlaps(perturbed, pair_map, config);
    all_monotone = all_monotone && result.overlaps_after <= result.overlaps_before;
    improved_inputs += result.overlaps_after < result.overlaps_before ? 1 : 0;
    all_counts_honest = all_counts_honest &&
                        result.overlaps_before == count_overlaps(perturbed, pair_map) &&
                        result.overlaps_after == count_overlaps(result.coords, pair_map) &&
                        result.trace.size() == static_cast<std::size_t>(result.moves_applied);
  }
  expect_true(all_monotone, "monotone: never more overlaps than the input (200 seeds)");
  expect_true(all_counts_honest, "monotone: reported counts match the checker");
  std::cout << "monotone: " << improved_inputs << "/200 perturbed inputs improved\n";
  expect_true(improved_inputs >= 20, "monotone: the perturbations exercise real moves");
}

void test_nudge_moves_one_unpaired_nucleotide_away() {
  // 5'-tail nucleotide 1 sits 4 units too close to nucleotide 3 (paired).
  const std::string structure = "...(((....)))";
  const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
  Coords coords = puzzler_layout(structure);
  coords.x[1] = coords.x[3] + 12.0;
  coords.y[1] = coords.y[3];
  const st::StructureTree tree = st::build_structure_tree(pair_map);
  PostPassConfig config;
  config.nudge_depth_multiples = {1.5};
  const rna_layout::overlap::Witness witness{rna_layout::overlap::OverlapKind::disk_disk,
                                             {rna_layout::overlap::PrimKind::nt, 1},
                                             {rna_layout::overlap::PrimKind::nt, 3},
                                             12.0,
                                             4.0};
  std::vector<Move> moves;
  nudge_moves({tree, pair_map, config}, witness, coords, moves);
  expect_true(moves.size() == 1, "nudge: only the unpaired side moves");
  const auto& nudge = std::get<TranslateMove>(moves.front());
  expect_true(nudge.range.start == 1 && nudge.range.end == 1, "nudge: a single nucleotide");
  expect_true(std::abs(nudge.offset.first - 6.0) < rigid_tol && nudge.offset.second == 0.0,
              "nudge: straight away from the other side, by 1.5 depths");

  const int before = count_overlaps(coords, pair_map);
  const PostPassResult python_moves = remove_overlaps(coords, pair_map);
  const PostPassResult nudged = remove_overlaps(coords, pair_map, config);
  expect_true(before > 0 && nudged.overlaps_after <= python_moves.overlaps_after,
              "nudge: never worse than the rigid moves alone");
  for (std::size_t k = 0; k < pair_map.size(); ++k) {
    if (pair_map[k] != -1 && nudged.trace.size() == 1 && nudged.trace[0].rfind("nudge", 0) == 0) {
      expect_true(nudged.coords.x[k] == coords.x[k] && nudged.coords.y[k] == coords.y[k],
                  "nudge: paired nucleotides stay put");
    }
  }
}

Coords badly_perturbed(const std::string& structure) {
  Coords coords = puzzler_layout(structure);
  std::mt19937 rng(7);
  std::normal_distribution<double> jitter(0.0, 12.0);
  for (std::size_t i = 0; i < coords.x.size(); ++i) {
    coords.x[i] += jitter(rng);
    coords.y[i] += jitter(rng);
  }
  return coords;
}

void test_stops_max_moves_and_budget() {
  const std::string structure = "((((...((((....))))...((((....))))...((((....))))...))))";
  const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
  const Coords dirty = badly_perturbed(structure);

  PostPassConfig one_move;
  one_move.max_moves = 1;
  const PostPassResult capped = remove_overlaps(dirty, pair_map, one_move);
  expect_true(capped.overlaps_before > 1, "stops: fixture needs several moves");
  expect_true(capped.moves_applied <= 1, "stops: max_moves respected");

  PostPassConfig no_time;
  no_time.time_budget_s = 0.0;
  const PostPassResult frozen = remove_overlaps(dirty, pair_map, no_time);
  expect_true(frozen.moves_applied == 0 && frozen.trace.empty(), "stops: zero budget, no moves");
  expect_true(frozen.coords.x == dirty.x && frozen.coords.y == dirty.y,
              "stops: zero budget returns the input unchanged");
}

void test_degenerate_inputs() {
  const PostPassResult empty = remove_overlaps(Coords{}, {});
  expect_true(empty.moves_applied == 0 && empty.overlaps_before == 0, "empty input: no-op");
  const PostPassResult single = remove_overlaps(Coords{{0.0}, {0.0}}, {-1});
  expect_true(single.coords.x == std::vector<double>{0.0}, "single nt: unchanged");
}

}  // namespace

int main() {
  test_rotate_and_translate_square();
  test_inflate_keeps_stem_chords_rigid();
  test_tighten_pulls_a_stretched_loop_back();
  test_one_rotation_fixes_hand_case();
  test_never_worse_over_random_perturbations();
  test_nudge_moves_one_unpaired_nucleotide_away();
  test_stops_max_moves_and_budget();
  test_degenerate_inputs();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "postpass_test: all checks passed\n";
  return 0;
}
