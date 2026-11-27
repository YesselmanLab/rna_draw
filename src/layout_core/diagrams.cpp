/**
 * @file diagrams.cpp
 * @brief Coordinates of the structure-independent diagrams (`Diagram::CirclePlot`,
 *        `Diagram::ArcPlot`); pairs are drawn by the renderer as chords/arches.
 */

#include <cmath>

#include "rna_layout/layout_options.hpp"

namespace rna_layout {

Coords circle_plot_coords(int n) {
  Coords coords{std::vector<double>(n), std::vector<double>(n)};
  const double radius = n * diagram_step / geom::kTwoPi;
  for (int i = 0; i < n; ++i) {
    const double angle = geom::kPiHalf + geom::kTwoPi * i / n;
    coords.x[i] = radius * std::cos(angle);
    coords.y[i] = radius * std::sin(angle);
  }
  return coords;
}

Coords arc_plot_coords(int n) {
  Coords coords{std::vector<double>(n), std::vector<double>(n, 0.0)};
  for (int i = 0; i < n; ++i) {
    coords.x[i] = diagram_step * i;
  }
  return coords;
}

}  // namespace rna_layout
