// ctest: `rna_layout::constructive` geometry (`constructive_geometry.hpp`),
// port of `rna_draw/layout/constructive/geometry_helpers.py`. Mirrors
// `tests/test_constructive_geometry.py`: straight ladders, the circular and
// two-seam packers (disjoint, ordered, smallest grid radius, the chord
// invariant), the bulge plan and rails, and the engine on single
// multiloops of hairpins. Also `geom::python_hypot` (CPython's `math.hypot`).

#include "rna_layout/constructive_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

#include "constructive_test_helpers.hpp"
#include "rna_layout/constructive_engine.hpp"
#include "rna_layout/geometry.hpp"
#include "rna_layout/postpass.hpp"

using namespace rna_layout;                // NOLINT(google-build-using-namespace)
using namespace rna_layout::constructive;  // NOLINT(google-build-using-namespace)
using rna_layout::test::expect_true;

namespace {

constexpr double kPi = geom::kPi;
const DrawSpacing spacing{};

double cross(Vec2 o, Vec2 a, Vec2 b) {
  return (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x);
}

double dist(Vec2 a, Vec2 b) { return std::hypot(a.x - b.x, a.y - b.y); }

template <typename Fn>
bool throws_invalid_argument(Fn fn) {
  try {
    fn();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

void test_place_stem() {
  for (int depth = 2; depth <= 10; ++depth) {
    const std::string tag = "place_stem depth " + std::to_string(depth);
    const StemLadder tilted = place_stem(depth, {1.0, -2.0}, {0.6, 0.8}, spacing);
    for (const auto* strand : {&tilted.strand_a, &tilted.strand_b}) {
      for (int k = 2; k < depth; ++k) {
        expect_true(std::abs(cross((*strand)[0], (*strand)[1], (*strand)[k])) < 1e-9,
                    tag + ": strands collinear");
      }
    }
    const StemLadder ladder = place_stem(depth, {0.0, 0.0}, {1.0, 0.0}, spacing);
    for (int k = 0; k < depth; ++k) {
      expect_true(std::abs(dist(ladder.strand_a[k], ladder.strand_b[k]) - 23.0) <= 1e-6,
                  tag + ": rail separation is PAIR_SPACE");
      if (k > 0) {
        expect_true(std::abs(dist(ladder.strand_a[k], ladder.strand_a[k - 1]) - 20.0) <= 1e-6 &&
                        std::abs(dist(ladder.strand_b[k], ladder.strand_b[k - 1]) - 20.0) <= 1e-6,
                    tag + ": rise is PRIMARY_SPACE");
      }
    }
  }
  expect_true(throws_invalid_argument([] { (void)place_stem(0, {0.0, 0.0}, {1.0, 0.0}, spacing); }),
              "place_stem rejects depth 0");
}

void test_pack_loop_angles() {
  for (int k = 3; k <= 12; ++k) {
    const std::string tag = "pack_loop_angles k=" + std::to_string(k);
    const std::vector<double> half_widths(k, 12.0);
    const LoopPacking packing = pack_loop_angles(half_widths, 15.0, RadiusSearch{1.0, 0.5});
    expect_true(std::is_sorted(packing.angles.begin(), packing.angles.end()), tag + ": ordered");
    const double half = std::asin(12.0 / packing.radius);
    const double reserved = std::asin(15.0 / packing.radius);
    expect_true(packing.angles.front() - half >= reserved - 1e-9, tag + ": clears reserved start");
    for (int m = 1; m < k; ++m) {
      expect_true(packing.angles[m] - half >= packing.angles[m - 1] + half - 1e-9,
                  tag + ": disjoint");
    }
    expect_true(packing.angles.back() + half <= 2 * kPi - reserved + 1e-9, tag + ": clears end");

    const std::vector<double> tens(k, 10.0);
    const LoopPacking grid = pack_loop_angles(tens, 10.0, RadiusSearch{1.0, 0.25});
    const double n_steps = std::round((grid.radius - 1.0) / 0.25);
    expect_true(std::abs(grid.radius - (1.0 + n_steps * 0.25)) <= 1e-9, tag + ": on the grid");
    if (n_steps > 0) {
      const double smaller = 1.0 + (n_steps - 1) * 0.25;
      const double total = 2 * std::asin(std::min(1.0, 10.0 / smaller)) * (k + 1);
      expect_true(total > 2 * kPi || 10.0 / smaller >= 1.0, tag + ": smallest grid radius");
    }
  }
  double previous = 0.0;
  for (const double half_width : {5.0, 10.0, 20.0, 40.0}) {
    const double radius =
        pack_loop_angles(std::vector<double>(6, half_width), 5.0, RadiusSearch{1.0, 0.5}).radius;
    expect_true(radius >= previous, "pack_loop_angles: radius monotone in child size");
    previous = radius;
  }
  expect_true(
      throws_invalid_argument([] { (void)pack_loop_angles({10.0}, 5.0, RadiusSearch{1.0, 0.0}); }),
      "pack_loop_angles rejects step 0");
}

double chord(double a, double b, double radius) {
  double gap = std::abs(a - b);
  gap = std::min(gap, 2.0 * kPi - gap);
  return 2.0 * radius * std::sin(gap / 2.0);
}

void test_two_seam_invariants() {
  const LoopPacking pinned =
      pack_two_seam_angles({{10.0, 12.0}, {8.0}, 500.0, 20.0}, RadiusSearch{1.0, 1.0});
  expect_true(std::abs(pinned.angles[2] - kPi) <= 1e-9, "two_seam: dom at exactly pi");

  const std::vector<std::pair<std::vector<double>, std::vector<double>>> sides{
      {{}, {}}, {{10.0}, {}}, {{}, {10.0}}, {{10.0, 12.0}, {8.0, 9.0, 7.0}}};
  for (const auto& [before, after] : sides) {
    const LoopPacking packing =
        pack_two_seam_angles({before, after, 50.0, 15.0}, RadiusSearch{1.0, 1.0});
    expect_true(std::is_sorted(packing.angles.begin(), packing.angles.end()) &&
                    std::all_of(packing.angles.begin(), packing.angles.end(),
                                [](double a) { return a > 0.0 && a < 2.0 * kPi; }),
                "two_seam: angles increasing and in (0, 2 pi)");
  }

  const TwoSeamSlots grid_slots{{10.0, 11.0}, {9.0}, 40.0, 12.0};
  const LoopPacking grid = pack_two_seam_angles(grid_slots, RadiusSearch{1.0, 0.5});
  const double n_steps = std::round((grid.radius - 1.0) / 0.5);
  expect_true(std::abs(grid.radius - (1.0 + n_steps * 0.5)) <= 1e-9, "two_seam: on the grid");
  if (n_steps > 0) {
    expect_true(!two_seam_fits(grid_slots, 1.0 + (n_steps - 1) * 0.5),
                "two_seam: smallest grid radius");
  }

  for (unsigned seed = 0; seed < 20; ++seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> width(5.0, 60.0);
    std::uniform_int_distribution<int> count(0, 4);
    TwoSeamSlots slots;
    slots.before.resize(count(rng));
    for (double& w : slots.before) w = width(rng);
    slots.after.resize(count(rng));
    for (double& w : slots.after) w = width(rng);
    slots.dom_half_width = std::uniform_real_distribution<double>(5.0, 2000.0)(rng);
    slots.reserved_half_width = width(rng);
    double floor = std::max({slots.reserved_half_width, 10.0, slots.dom_half_width});
    for (const double w : slots.before) floor = std::max(floor, w);
    for (const double w : slots.after) floor = std::max(floor, w);
    const LoopPacking packing = pack_two_seam_angles(slots, RadiusSearch{floor + 1.0, 1.0});
    std::vector<double> widths = slots.before;
    widths.push_back(slots.dom_half_width);
    widths.insert(widths.end(), slots.after.begin(), slots.after.end());
    widths.push_back(slots.reserved_half_width);
    std::vector<double> angles = packing.angles;
    angles.push_back(0.0);
    for (std::size_t i = 0; i < angles.size(); ++i) {
      for (std::size_t k = i + 1; k < angles.size(); ++k) {
        expect_true(chord(angles[i], angles[k], packing.radius) >= widths[i] + widths[k] - 1e-6,
                    "two_seam: chord invariant, seed " + std::to_string(seed));
      }
    }
  }
  expect_true(throws_invalid_argument([] {
                (void)pack_two_seam_angles({{10.0}, {}, 20.0, 5.0}, RadiusSearch{1.0, 0.0});
              }),
              "two_seam rejects step 0");
  bool no_fit = false;
  try {
    (void)pack_two_seam_angles({{1e9}, {1e9}, 1e9, 1.0}, RadiusSearch{1.0, 1.0, 3});
  } catch (const PackerNoFit& exc) {
    no_fit = std::string(exc.what()).find("no fitting radius found") != std::string::npos;
  }
  expect_true(no_fit, "two_seam: no-fit raises PackerNoFit");
}

void test_bulge() {
  for (const auto& [before, after] : std::vector<std::pair<int, int>>{
           {0, 0}, {1, 0}, {0, 1}, {3, 0}, {0, 3}, {2, 2}, {1, 5}, {5, 1}}) {
    const BulgePacking packing = pack_bulge_linear(before, after);
    expect_true(packing.steps == std::max(before, after) + 1, "bulge: steps = max + 1");
    for (const auto* axials : {&packing.near_axials, &packing.far_axials}) {
      for (const int axial : *axials) {
        expect_true(axial >= 1 && axial < packing.steps, "bulge: axials below steps");
      }
    }
  }
  const BulgePacking three = pack_bulge_linear(3, 3);
  expect_true(three.near_axials == std::vector<int>{1, 2, 3} &&
                  three.far_axials == std::vector<int>{3, 2, 1},
              "bulge: near ascend, far descend");

  const Rung rung{{0.0, -11.5}, {0.0, 11.5}};
  const BulgePlacement rails =
      place_bulge_geometry(rung, {1.0, 0.0}, pack_bulge_linear(2, 2), spacing);
  for (const Vec2 point : rails.near_points) {
    expect_true(std::abs(point.y + 11.5) <= 1e-9, "bulge: near rail on tip_a's line");
  }
  expect_true(std::abs(rails.attachment.y + 11.5) <= 1e-9, "bulge: attachment on near rail");
  for (const Vec2 point : rails.far_points) {
    expect_true(std::abs(point.y - 11.5) <= 1e-9, "bulge: far rail on tip_b's line");
  }
  const BulgePlacement far_only =
      place_bulge_geometry(rung, {1.0, 0.0}, pack_bulge_linear(0, 4), spacing);
  expect_true(std::abs(far_only.attachment.x - 5 * 20.0) <= 1e-9, "bulge: attachment at steps");
  expect_true(
      place_bulge_geometry(rung, {1.0, 0.0}, pack_bulge_linear(0, 3), spacing).near_points.empty(),
      "bulge: no near points without 5' members");
}

void test_engine_on_multiloops() {
  for (int degree = 3; degree <= 12; ++degree) {
    for (int depth = 2; depth <= 6; ++depth) {
      const std::string tag =
          "multiloop(" + std::to_string(degree) + "," + std::to_string(depth) + ")";
      const std::string varied = test::make_multiloop(degree, depth, 3 + (degree + depth) % 4);
      expect_true(test::is_clean(layout(varied, {0.0, 0.0}), varied), tag + ": clean");
      const Coords plain = layout(test::make_multiloop(degree, depth), {0.0, 0.0});
      const double step = postpass::median_backbone_step(plain);
      expect_true(std::abs(step - 20.0) / 20.0 <= 0.05, tag + ": median step within 5%");
    }
  }
}

void test_python_hypot() {
  // Inputs where libm `hypot` is 1 ulp off CPython's `math.hypot` (values
  // from CPython 3.11; `geom::python_hypot` feeds `_radial_dir`).
  expect_true(
      geom::python_hypot(0x1.37736abcf71ecp+9, 0x1.72e4bc1068916p+9) == 0x1.e451537293bdbp+9 &&
          geom::python_hypot(0x1.d0156a40b23b7p+4, 0x1.d19f6646feac7p+8) == 0x1.d286735158844p+8 &&
          geom::python_hypot(0x1.c27343504d9f0p+9, 0x1.c4d2e865e58c5p+6) == 0x1.c5fe1df9ca19cp+9,
      "python_hypot matches CPython's math.hypot where libm does not");
  expect_true(geom::python_hypot(3.0, -4.0) == 5.0 && geom::python_hypot(0.0, 0.0) == 0.0,
              "python_hypot: exact cases");
}

void test_line_positions() {
  const std::vector<double> positions = pack_line_positions({10.5, 40.0, 10.5, 3.0}, 20.0);
  expect_true(positions == std::vector<double>{0.0, 50.5, 101.0, 121.0},
              "pack_line_positions: max(primary_space, neighbour extents)");
}

}  // namespace

int main() {
  test_place_stem();
  test_pack_loop_angles();
  test_two_seam_invariants();
  test_bulge();
  test_engine_on_multiloops();
  test_line_positions();
  test_python_hypot();
  return rna_layout::test::report("constructive_geometry_test");
}
