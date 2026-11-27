// ctest: `principal_angle` and `orient_coords` (`layout_options.hpp`), ports
// of `gui/model/geometry.py::principal_angle` and `orient_layout`, plus the
// `Orientation` option of `layout_guaranteed`. Python parity lives in
// `tests/test_layout_options_parity.py`.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "rna_layout/layout_options.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/pipeline.hpp"

using namespace rna_layout;  // NOLINT(google-build-using-namespace)

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

/// A three-domain structure whose Line layout is about twice as wide as tall.
constexpr const char* three_domains =
    "..((((((....))))))...((((((((....))))))))...((((((....))))))..";

double width_over_height(const Coords& coords) {
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  return (*max_x - *min_x) / (*max_y - *min_y);
}

void test_principal_angle() {
  const std::optional<double> horizontal = principal_angle(Coords{{0, 1, 2, 3}, {0, 0, 0, 0}});
  expect_true(horizontal && std::abs(*horizontal) < 1e-12, "angle: horizontal line is 0");
  const std::optional<double> vertical = principal_angle(Coords{{0, 0, 0}, {0, 1, 2}});
  expect_true(vertical && std::abs(*vertical - geom::kPi / 2.0) < 1e-12,
              "angle: vertical line is pi/2");
  const std::optional<double> diagonal = principal_angle(Coords{{0, 1, 2}, {0, -1, -2}});
  expect_true(diagonal && std::abs(*diagonal - 3.0 * geom::kPi / 4.0) < 1e-12,
              "angle: wrapped into [0, pi)");
  expect_true(!principal_angle(circle_plot_coords(64)), "angle: isotropic ring has none");
  expect_true(!principal_angle(Coords{}), "angle: empty has none");
}

void test_orient_layout() {
  LayoutOptions options;
  options.postpass_budget_s = std::nullopt;
  options.total_budget_s = std::nullopt;
  options.exterior = Exterior::Line;
  const LayoutResult engine = layout_guaranteed(three_domains, options);
  const std::vector<int> pair_map = make_pair_map(three_domains);
  const overlap::OverlapParams at_radius = params_at_node_r(options.target, engine.node_r);
  auto count = [&](const Coords& coords) {
    return overlap::check_overlaps(coords.x, coords.y, pair_map, at_radius).num_overlaps();
  };

  const Coords tall = orient_coords(engine.coords, Orientation::Tall);
  const Coords wide = orient_coords(tall, Orientation::Wide);
  expect_true(width_over_height(wide) >= 1.0, "orient: Wide makes width >= height");
  expect_true(width_over_height(tall) <= 1.0, "orient: Tall makes height >= width");
  expect_true(count(wide) == engine.num_overlaps && count(tall) == engine.num_overlaps,
              "orient: overlap count unchanged (isometry)");
  const std::optional<double> wide_angle = principal_angle(wide);
  expect_true(wide_angle && std::min(*wide_angle, geom::kPi - *wide_angle) < 1e-9,
              "orient: Wide puts the principal axis on x");
  const Coords untouched = orient_coords(engine.coords, Orientation::Auto);
  expect_true(untouched.x == engine.coords.x && untouched.y == engine.coords.y,
              "orient: Auto leaves the engine's orientation");

  options.orientation = Orientation::Tall;
  const LayoutResult oriented = layout_guaranteed(three_domains, options);
  expect_true(oriented.num_overlaps == engine.num_overlaps && oriented.flagged == engine.flagged,
              "orient: the option keeps the verdict");
  expect_true(oriented.coords.x == tall.x && oriented.coords.y == tall.y,
              "orient: the option applies orient_coords to the result");
}

}  // namespace

int main() {
  test_principal_angle();
  test_orient_layout();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "orient_test: all checks passed\n";
  return 0;
}
