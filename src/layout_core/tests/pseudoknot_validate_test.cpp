// ctest: `rna_layout::pseudoknot` polyline validation
// (`pseudoknot_validate.hpp`), port of
// `rna_draw/layout/pseudoknot/validate.py`. Mirrors the validator cases of
// `tests/test_pseudoknot_placement.py` (`TestPolylineValidate`, the capsule
// `ends` test) plus the synthetic interior-vertex ids.

#include "rna_layout/pseudoknot_validate.hpp"

#include "constructive_test_helpers.hpp"

using namespace rna_layout;              // NOLINT(google-build-using-namespace)
using namespace rna_layout::pseudoknot;  // NOLINT(google-build-using-namespace)
using overlap::Capsule;
using overlap::Disk;
using overlap::Primitive;
using rna_layout::test::expect_true;

namespace {

const std::vector<Primitive> no_primitives;

bool is_clean(const std::vector<Capsule>& segments, const std::vector<Primitive>& base,
              const std::vector<Primitive>& committed, const std::vector<int>& pair_map) {
  return polyline_is_clean(segments, {&base, &committed, &pair_map, 1e-6});
}

void test_polyline_capsules() {
  const RoutedLine line{3, 7, {{0.0, 0.0}, {0.0, 50.0}, {80.0, 50.0}, {80.0, 0.0}}};
  const std::vector<Capsule> segments = polyline_capsules(line, 7.5, 2);
  expect_true(segments.size() == 3, "polyline_capsules: one capsule per segment");
  expect_true(segments[0].ends.contains(3) && segments[2].ends.contains(7),
              "polyline_capsules: the end segments carry the nucleotides");
  expect_true(segments[0].ends.b == segments[1].ends.a && segments[0].ends.b == -(1'000'000 + 2001),
              "polyline_capsules: consecutive segments share a synthetic joint id");
  expect_true(segments[1].pid.kind == overlap::PrimKind::pkline && segments[1].pid.index == 2001,
              "polyline_capsules: pkline ids are line_uid * 1000 + k");
  expect_true(is_clean(segments, no_primitives, no_primitives, std::vector<int>(8, -1)),
              "polyline_is_clean: adjacent segments of one line are excluded");
}

void test_polyline_is_clean() {
  const RoutedLine far{0, 1, {{0.0, 0.0}, {500.0, 500.0}, {1000.0, 0.0}}};
  const std::vector<Primitive> endpoints{
      Disk{{overlap::PrimKind::nt, 0}, 0.0, 0.0, 10.0, {0, -1}},
      Disk{{overlap::PrimKind::nt, 1}, 1000.0, 0.0, 10.0, {1, -1}}};
  expect_true(is_clean(polyline_capsules(far, 7.5, 0), endpoints, no_primitives, {-1, -1}),
              "polyline_is_clean: far from everything");

  const RoutedLine through{0, 2, {{0.0, 0.0}, {50.0, 0.0}, {100.0, 0.0}}};
  const std::vector<Primitive> obstacle{Disk{{overlap::PrimKind::nt, 9}, 50.0, 0.0, 10.0, {9, -1}}};
  expect_true(!is_clean(polyline_capsules(through, 7.5, 0), obstacle, no_primitives,
                        std::vector<int>(10, -1)),
              "polyline_is_clean: through an unrelated disk is dirty");

  const RoutedLine blocker{5, 6, {{50.0, -50.0}, {50.0, 50.0}}};
  const std::vector<Primitive> committed = as_primitives(polyline_capsules(blocker, 7.5, 2));
  expect_true(!is_clean(polyline_capsules(through, 7.5, 1), no_primitives, committed,
                        std::vector<int>(10, -1)),
              "polyline_is_clean: a committed line blocks a new one");

  const std::vector<Primitive> primitives =
      overlap::build_primitives({0.0, 20.0}, {0.0, 0.0}, {1, 0}, overlap::OverlapParams{});
  expect_true(!primitives.empty(), "build_primitives usable as base primitives");
}

void test_capsule_is_clean() {
  const Capsule rung{{overlap::PrimKind::pkbrung, 0}, 0.0, 0.0, 100.0, 0.0, 7.5, {0, 1}};
  const std::vector<Primitive> own_disks{
      Disk{{overlap::PrimKind::nt, 0}, 0.0, 0.0, 10.0, {0, -1}},
      Disk{{overlap::PrimKind::nt, 1}, 100.0, 0.0, 10.0, {1, -1}}};
  expect_true(capsule_is_clean(rung, own_disks, {-1, -1}, 1e-6),
              "capsule_is_clean: its own end disks are excluded");
  const std::vector<Primitive> crossing{
      Capsule{{overlap::PrimKind::pkline, 1000}, 50.0, -50.0, 50.0, 150.0, 7.5, {9, 10}}};
  expect_true(!capsule_is_clean(rung, crossing, std::vector<int>(11, -1), 1e-6),
              "capsule_is_clean: a crossing capsule overlaps");
}

}  // namespace

int main() {
  test_polyline_capsules();
  test_polyline_is_clean();
  test_capsule_is_clean();
  return rna_layout::test::report("pseudoknot_validate_test");
}
