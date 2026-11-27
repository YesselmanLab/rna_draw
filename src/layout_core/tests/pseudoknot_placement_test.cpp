// ctest: `rna_layout::pseudoknot` placement (`pseudoknot_placement.hpp`),
// port of `rna_draw/layout/pseudoknot/placement.py`. Mirrors
// `tests/test_pseudoknot_placement.py`: PK-B vs PK-A escalation, the
// deadline threading (budget as a parameter), the dense all-placed case,
// disjoint routing through committed lines and the BUG 1 PK-B rejection.

#include "rna_layout/pseudoknot_placement.hpp"

#include <chrono>
#include <thread>

#include "constructive_test_helpers.hpp"
#include "rna_layout/pseudoknot_validate.hpp"

using namespace rna_layout;              // NOLINT(google-build-using-namespace)
using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using overlap::OverlapParams;
using overlap::Primitive;
using rna_layout::test::expect_true;

namespace {

PlacementResult place(const Coords& coords, const std::vector<int>& pair_map,
                      const std::vector<Stem>& stems,
                      const constructive::Deadline* deadline = nullptr) {
  return place_crossings({&coords, &pair_map, OverlapParams{}, deadline}, stems);
}

Coords colinear(int n) {
  Coords coords;
  for (int k = 0; k < n; ++k) {
    coords.x.push_back(static_cast<double>(k) * 30);
    coords.y.push_back(0.0);
  }
  return coords;
}

/// A deadline that has already passed (a positive budget: `<= 0` is unbounded).
const constructive::Deadline& past_deadline() {
  static const constructive::Deadline deadline(1e-9);
  std::this_thread::sleep_for(std::chrono::milliseconds(2));
  return deadline;
}

PlacementState state_for(const Coords& coords, const std::vector<int>& pair_map, double extent,
                         std::vector<Primitive> committed = {}) {
  const OverlapParams params;
  return {&coords, params, pair_map, std::move(committed), enclosing_circle(coords, params).center,
          extent};
}

void test_pk_b() {
  const PlacementResult isolated = place(Coords{{0.0, 1000.0}, {0.0, 0.0}}, {-1, -1}, {{0, 1, 1}});
  expect_true(isolated.pk_b_pairs == std::vector<Pair>{{0, 1}} && isolated.pk_a_lines.empty() &&
                  isolated.unplaced.empty(),
              "PK-B: a short isolated crossing becomes an in-plane connector");

  const PlacementResult none = place(Coords{{0.0, 10.0}, {0.0, 0.0}}, {-1, -1}, {});
  expect_true(none.pk_b_pairs.empty() && none.pk_a_lines.empty() && none.unplaced.empty(),
              "PK-B: no crossings is a no-op");

  const int n = max_pk_b_length + 1;
  Coords tracks;
  for (int row = 0; row < 2; ++row) {
    for (int k = 0; k < n; ++k) {
      tracks.x.push_back(static_cast<double>(k) * 30);
      tracks.y.push_back(row == 0 ? 0.0 : 1000.0);
    }
  }
  const PlacementResult long_stem = place(tracks, std::vector<int>(2 * n, -1), {{0, 2 * n - 1, n}});
  expect_true(long_stem.pk_b_pairs.empty(),
              "PK-B: a stem longer than the cap never stays in-plane");
}

void test_pk_a() {
  const Coords coords = colinear(3);
  const PlacementResult result = place(coords, {-1, -1, -1}, {{0, 2, 1}});
  expect_true(result.pk_b_pairs.empty() && result.pk_a_lines.size() == 1 && result.unplaced.empty(),
              "PK-A: a blocked straight chord escalates to one routed line");
  const RoutedLine& line = result.pk_a_lines.front();
  expect_true(line.points.front().x == 0.0 && line.points.front().y == 0.0 &&
                  line.points.back().x == 60.0 && line.points.back().y == 0.0,
              "PK-A: the routed line ends on its own nucleotides");
}

void test_deadline_threading() {
  const Coords coords = colinear(3);
  const std::vector<int> pair_map{-1, -1, -1};
  const PlacementState state = state_for(coords, pair_map, 60.0);
  const std::vector<Primitive> base = overlap::build_primitives(coords.x, coords.y, pair_map, {});
  bool raised = false;
  try {
    (void)route_pair(state, {0, 2}, base, &past_deadline());
  } catch (const EngineError&) {
    raised = true;
  }
  expect_true(raised, "deadline: route_pair bails on a past deadline");

  const Stem stem{0, 2, 1};
  const PlacementResult flagged = place(coords, pair_map, {stem}, &past_deadline());
  expect_true(flagged.unplaced == std::vector<Stem>{stem},
              "deadline: place_crossings flags the remaining stems unplaced");
  const constructive::Deadline unbounded(0.0);
  expect_true(place(coords, pair_map, {stem}, &unbounded).unplaced.empty() &&
                  place(coords, pair_map, {stem}).unplaced.empty(),
              "deadline: a zero budget or no deadline is unbounded");
}

void test_dense_all_placed() {
  const Coords coords = colinear(10);
  const std::vector<int> pair_map(10, -1);
  const PlacementResult result =
      place(coords, pair_map, {{0, 9, 1}, {1, 8, 1}, {2, 7, 1}, {3, 6, 1}});
  expect_true(result.unplaced.empty() && result.pk_a_lines.size() == 4,
              "dense: all four blocked stems routed");
  const OverlapParams params;
  const std::vector<Primitive> base =
      overlap::build_primitives(coords.x, coords.y, pair_map, params);
  std::vector<std::vector<overlap::Capsule>> all_caps;
  for (std::size_t uid = 0; uid < result.pk_a_lines.size(); ++uid) {
    all_caps.push_back(polyline_capsules(result.pk_a_lines[uid], params.pair_half_width,
                                         static_cast<int>(uid) + 1));
  }
  for (std::size_t uid = 0; uid < all_caps.size(); ++uid) {
    std::vector<Primitive> others;
    for (std::size_t other = 0; other < all_caps.size(); ++other) {
      if (other != uid) {
        const std::vector<Primitive> wrapped = as_primitives(all_caps[other]);
        others.insert(others.end(), wrapped.begin(), wrapped.end());
      }
    }
    expect_true(polyline_is_clean(all_caps[uid], {&base, &others, &pair_map, params.tol}),
                "dense: every routed line is mutually clean");
  }
}

void test_disjoint_routes() {
  const Coords coords = colinear(10);
  const std::vector<int> pair_map(10, -1);
  const OverlapParams params;
  const std::vector<Primitive> base =
      overlap::build_primitives(coords.x, coords.y, pair_map, params);
  const double extent = 270.0;  // max(max(X) - min(X), node_r)
  auto route = [&](Pair pair, std::vector<Primitive> committed) {
    return route_pair(state_for(coords, pair_map, extent, std::move(committed)), pair, base);
  };
  const std::optional<RoutedLine> line_a = route({0, 9}, {});
  const std::optional<RoutedLine> naive_b = route({1, 8}, {});
  expect_true(line_a && naive_b && line_a->points[1].y == naive_b->points[1].y,
              "disjoint: naive independent routes share a rail");
  const std::vector<overlap::Capsule> caps_a =
      polyline_capsules(*line_a, params.pair_half_width, 1);
  const std::optional<RoutedLine> line_b = route({1, 8}, as_primitives(caps_a));
  expect_true(line_b.has_value(), "disjoint: the informed second route exists");
  const std::vector<overlap::Capsule> caps_b =
      polyline_capsules(*line_b, params.pair_half_width, 2);
  const std::vector<Primitive> prims_a = as_primitives(caps_a);
  const std::vector<Primitive> prims_b = as_primitives(caps_b);
  expect_true(polyline_is_clean(caps_b, {&base, &prims_a, &pair_map, params.tol}) &&
                  polyline_is_clean(caps_a, {&base, &prims_b, &pair_map, params.tol}),
              "disjoint: the informed routes are mutually clean");
}

void test_pk_b_rejected_against_committed_line() {
  const Coords coords{{0.0, 100.0, 0.0, 100.0}, {0.0, 0.0, 100.0, 100.0}};
  const std::vector<int> pair_map(11, -1);
  const std::vector<int> four_unpaired(4, -1);
  const RoutedLine blocker{9, 10, {{50.0, -50.0}, {50.0, 150.0}}};
  const PlacementState blocked =
      state_for(coords, four_unpaired, 1.0, as_primitives(polyline_capsules(blocker, 7.5, 1)));
  expect_true(!try_in_plane(blocked, {0, 1, 1}),
              "BUG 1: a rung crossing a committed line is rejected");
  expect_true(try_in_plane(state_for(coords, four_unpaired, 1.0), {0, 1, 1}),
              "BUG 1: the same rung is accepted with no committed line");
}

}  // namespace

int main() {
  test_pk_b();
  test_pk_a();
  test_deadline_threading();
  test_dense_all_placed();
  test_disjoint_routes();
  test_pk_b_rejected_against_committed_line();
  return rna_layout::test::report("pseudoknot_placement_test");
}
