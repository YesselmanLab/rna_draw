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
  // Neighbours sit one step apart measured straight across, the last and the first too: on a
  // circle whose arc were one step, the two ends, which no backbone joins, would read as
  // overlapping.
  const double radius = n > 1 ? diagram_step / (2.0 * std::sin(geom::kPi / n)) : 0.0;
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
