// ctest: the circle and arc plots (`layout_options.hpp`) and their
// `layout_guaranteed` results: spacing, start position, pseudoknot pairs,
// and the never-silent flag of a disks-and-backbone-only report.

#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "rna_layout/layout_options.hpp"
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

void test_circle_plot_spacing() {
  const int n = 241;
  const Coords coords = circle_plot_coords(n);
  const double radius = n * diagram_step / geom::kTwoPi;
  expect_true(std::abs(coords.x[0]) < 1e-9 && std::abs(coords.y[0] - radius) < 1e-9,
              "circle plot: residue 0 at 12 o'clock");
  expect_true(coords.x[1] < 0.0, "circle plot: residue 1 at increasing angle (mockup order)");
  bool spaced = true;
  for (int i = 0; i < n; ++i) {
    const int next = (i + 1) % n;
    const double angle =
        std::atan2(coords.y[next], coords.x[next]) - std::atan2(coords.y[i], coords.x[i]);
    const double arc_length = radius * std::remainder(angle, geom::kTwoPi);
    const double chord = std::hypot(coords.x[next] - coords.x[i], coords.y[next] - coords.y[i]);
    spaced = spaced && std::abs(arc_length - diagram_step) < 1e-9 && chord <= diagram_step;
  }
  expect_true(spaced, "circle plot: arc length 20 between neighbours (chord just under)");
}

void test_arc_plot_spacing() {
  const Coords coords = arc_plot_coords(50);
  bool spaced = true;
  for (int i = 1; i < 50; ++i) {
    spaced = spaced && std::abs(coords.x[i] - coords.x[i - 1] - diagram_step) < 1e-9 &&
             coords.y[i] == 0.0;
  }
  expect_true(spaced, "arc plot: x spacing 20 on one line");
}

void test_diagram_results() {
  const std::string pseudoknot = "..((((..[[[[..))))..]]]]..";
  LayoutOptions options;
  options.diagram = Diagram::CirclePlot;
  const LayoutResult circle = layout_guaranteed(pseudoknot, options);
  expect_true(circle.engine_name == "circle_plot" && circle.diagram == Diagram::CirclePlot,
              "circle plot result: engine and diagram");
  expect_true(circle.pair_map[2] == 17 && circle.pair_map[8] == 23,
              "circle plot result: real pair map keeps pseudoknot pairs");
  expect_true(circle.flagged == (circle.num_overlaps > 0), "circle plot result: never silent");
  expect_true(std::abs(circle.aspect - 1.0) < 0.05, "circle plot result: aspect ~1");

  options.diagram = Diagram::ArcPlot;
  options.orientation = Orientation::Tall;  // ignored by the diagrams
  const LayoutResult arc = layout_guaranteed(pseudoknot, options);
  expect_true(arc.engine_name == "arc_plot" && !arc.flagged && arc.num_overlaps == 0,
              "arc plot result: clean, unflagged");
  expect_true(arc.coords.y[5] == 0.0 && arc.coords.x[5] == 100.0,
              "arc plot result: orientation is ignored");

  // Three residues on a 9.5-radius circle: 0 and 2 touch, so the report is
  // dirty and the result must say so.
  options.diagram = Diagram::CirclePlot;
  const LayoutResult tiny = layout_guaranteed("...", options);
  expect_true(tiny.num_overlaps > 0 && tiny.flagged, "circle plot result: dirty tiny ring flagged");
}

}  // namespace

int main() {
  test_circle_plot_spacing();
  test_arc_plot_spacing();
  test_diagram_results();

  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << "diagrams_test: all checks passed\n";
  return 0;
}
