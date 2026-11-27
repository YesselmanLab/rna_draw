// ctest: the circle `SafeFallbackEngine` (`fallback.hpp`), port of
// `rna_draw/layout/fallback.py`. Covers the analytic scale on a hand case,
// clean circles for small structures, and degenerate input. Parity against
// Python runs through `tests/test_pipeline_parity.py`'s fallback entries.

#include "rna_layout/fallback.hpp"

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "rna_layout/pair_table.hpp"

using namespace rna_layout::fallback;  // NOLINT(google-build-using-namespace)
namespace overlap = rna_layout::overlap;

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

bool is_clean(const rna_layout::Coords& coords, const std::vector<int>& pair_map) {
  return overlap::check_overlaps(coords.x, coords.y, pair_map, overlap::OverlapParams{}).passed();
}

void test_analytic_scale_hand_case() {
  // Two non-adjacent disks 1 unit apart at node_r 10: separation 1, depth 19,
  // so the circle must grow by exactly (1 + 19) / 1 = 20 (times the margin).
  const overlap::Disk a{{overlap::PrimKind::nt, 0}, 0.0, 0.0, 10.0, {0, -1}};
  const overlap::Disk b{{overlap::PrimKind::nt, 2}, 1.0, 0.0, 10.0, {2, -1}};
  const std::optional<overlap::Witness> witness = overlap::test_pair(a, b, 1e-6);
  expect_true(witness.has_value(), "hand case: the two disks overlap");
  expect_true(analytic_scale({*witness}) == 20.0 * (1.0 + 1e-6), "hand case: factor exactly 20");

  overlap::Witness touching = *witness;
  touching.separation = 0.0;
  expect_true(analytic_scale({touching}) == 2.0, "no positive separation: doubles");
  expect_true(analytic_scale({}) == 2.0, "no witnesses: doubles");
}

void test_small_structures_come_back_clean() {
  for (const std::string structure : {"((((....))))", "((..((...))..((...))..))", "........"}) {
    const std::vector<int> pair_map = rna_layout::make_pair_map(structure);
    const rna_layout::Coords coords = safe_fallback_layout(pair_map, overlap::OverlapParams{});
    expect_true(is_clean(coords, pair_map), "small structure: clean circle");
    const double radius = std::hypot(coords.x[0], coords.y[0]);
    const double last = std::hypot(coords.x.back(), coords.y.back());
    expect_true(std::abs(radius - last) < 1e-9 * radius, "small structure: points on one circle");
  }
}

void test_empty_input() {
  expect_true(safe_fallback_layout({}, overlap::OverlapParams{}).x.empty(), "empty: no points");
}

}  // namespace

int main() {
  test_analytic_scale_hand_case();
  test_small_structures_come_back_clean();
  test_empty_input();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "fallback_test: all checks passed\n";
  return 0;
}
