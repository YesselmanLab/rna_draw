// ctest: `rna_layout::pseudoknot` routing (`pseudoknot_routing.hpp`), port of
// `rna_draw/layout/pseudoknot/routing.py`. Mirrors the routing cases of
// `tests/test_pseudoknot_placement.py` (enclosing circle, staple and offset
// staple tiers, axis alignment) and `TestCheckDeadlineUnit` of
// `tests/test_pseudoknot_time_budget.py`, plus the offset ladder and the
// direct tier's no-diagonal rule.

#include "rna_layout/pseudoknot_routing.hpp"

#include <chrono>
#include <cmath>
#include <thread>

#include "constructive_test_helpers.hpp"

using namespace rna_layout;              // NOLINT(google-build-using-namespace)
using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using overlap::Primitive;
using rna_layout::test::expect_true;

namespace {

const std::vector<Primitive> no_primitives;
const std::vector<int> two_unpaired{-1, -1};

bool is_axis_aligned(const std::vector<Vec2>& points) {
  for (std::size_t k = 0; k + 1 < points.size(); ++k) {
    if (points[k].x != points[k + 1].x && points[k].y != points[k + 1].y) {
      return false;
    }
  }
  return true;
}

RouteContext empty_context(const Coords& coords, double extent) {
  const overlap::OverlapParams params;
  return {params,
          &no_primitives,
          &no_primitives,
          &two_unpaired,
          enclosing_circle(coords, params).center,
          extent};
}

bool same_point(Vec2 a, Vec2 b) { return a.x == b.x && a.y == b.y; }

void test_check_deadline() {
  const constructive::Deadline past(1e-9);
  std::this_thread::sleep_for(std::chrono::milliseconds(2));
  bool raised = false;
  try {
    check_deadline(&past);
  } catch (const EngineError&) {
    raised = true;
  }
  expect_true(raised, "check_deadline: a past deadline raises EngineError");
  const constructive::Deadline future(60.0);
  check_deadline(&future);
  check_deadline(nullptr);
  const constructive::Deadline unbounded(0.0);
  check_deadline(&unbounded);
}

void test_offset_factors() {
  const std::vector<double>& factors = offset_factors();
  expect_true(factors.front() == 0.05 && factors.back() == 12.8,
              "offset_factors: 0.05 up to and including 12.8");
  bool ratio_ok = true;
  for (std::size_t k = 1; k + 1 < factors.size(); ++k) {
    ratio_ok &= factors[k] == factors[k - 1] * 1.2;
  }
  expect_true(ratio_ok, "offset_factors: x1.2 per rung");
}

void test_enclosing_circle() {
  const Coords coords{{0.0, 50.0, -30.0, 10.0}, {0.0, 20.0, -10.0, 40.0}};
  const EnclosingCircle circle = enclosing_circle(coords, {});
  bool encloses = true;
  for (std::size_t k = 0; k < coords.x.size(); ++k) {
    encloses &=
        std::hypot(coords.x[k] - circle.center.x, coords.y[k] - circle.center.y) <= circle.radius;
  }
  expect_true(encloses, "enclosing_circle: encloses every point");
  expect_true(enclosing_circle(Coords{{5.0}, {5.0}}, {}).radius > 0.0,
              "enclosing_circle: a single point has a positive radius");
}

void test_direct_route() {
  const Coords coords{{0.0, 40.0}, {0.0, 30.0}};
  const RouteContext context = empty_context(coords, 50.0);
  expect_true(!find_direct_route({0, 1, {0.0, 0.0}, {40.0, 30.0}}, context),
              "find_direct_route: a diagonal chord is never accepted");
  const std::optional<RoutedLine> line =
      find_direct_route({0, 1, {0.0, 0.0}, {0.0, 30.0}}, context);
  expect_true(line && line->points.size() == 2, "find_direct_route: an axis-aligned chord is");
}

void test_staple_route() {
  const Coords flat{{0.0, 20.0}, {0.0, 0.0}};
  const std::optional<RoutedLine> line =
      find_staple_route({0, 1, {0.0, 0.0}, {20.0, 0.0}}, empty_context(flat, 20.0));
  expect_true(line && line->i == 0 && line->j == 1, "find_staple_route: succeeds unobstructed");
  expect_true(line && same_point(line->points.front(), {0.0, 0.0}) &&
                  same_point(line->points.back(), {20.0, 0.0}),
              "find_staple_route: ends on its nucleotides");
  expect_true(line && line->points.size() == 4 && is_axis_aligned(line->points),
              "find_staple_route: a 3-segment orthogonal staple");

  const Coords diagonal{{0.0, 40.0}, {0.0, 30.0}};
  const std::optional<RoutedLine> tilted =
      find_staple_route({0, 1, {0.0, 0.0}, {40.0, 30.0}}, empty_context(diagonal, 50.0));
  expect_true(tilted && is_axis_aligned(tilted->points),
              "find_staple_route: never a diagonal segment");
}

void test_offset_staple_route() {
  const Coords flat{{0.0, 20.0}, {0.0, 0.0}};
  const std::optional<RoutedLine> line =
      find_offset_staple_route({0, 1, {0.0, 0.0}, {20.0, 0.0}}, empty_context(flat, 20.0));
  expect_true(line && line->points.size() == 6 && is_axis_aligned(line->points),
              "find_offset_staple_route: succeeds unobstructed, axis-aligned");
  const Coords diagonal{{0.0, 40.0}, {0.0, 30.0}};
  const std::optional<RoutedLine> tilted =
      find_offset_staple_route({0, 1, {0.0, 0.0}, {40.0, 30.0}}, empty_context(diagonal, 50.0));
  expect_true(tilted && is_axis_aligned(tilted->points),
              "find_offset_staple_route: never a diagonal segment");
}

}  // namespace

int main() {
  test_check_deadline();
  test_offset_factors();
  test_enclosing_circle();
  test_direct_route();
  test_staple_route();
  test_offset_staple_route();
  return rna_layout::test::report("pseudoknot_routing_test");
}
