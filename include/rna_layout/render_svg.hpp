#pragma once

/**
 * @file render_svg.hpp
 * @brief A laid-out structure as a standalone SVG figure.
 *
 * The figure renderer behind Python (`rna_draw.figure`, shown inline by
 * Jupyter). It draws what the web editor exports: the same colors, sizes and
 * label placement as `web/src/render/paint.ts` at its export scale.
 */

#include <string>
#include <vector>

#include "rna_layout/pipeline.hpp"

namespace rna_layout::render {

/// What a nucleotide's color shows.
enum class ColorMode { base, paired, element, position, data, strand, plain };

/// How a nucleotide is drawn.
enum class NucleotideStyle { disks, rings, letters, trace };

/// Number the positions at an interval chosen from the length.
constexpr int number_by_length = -1;

/// How one figure is drawn. Every default matches the editor's.
struct FigureOptions {
  ColorMode color = ColorMode::base;
  NucleotideStyle style = NucleotideStyle::disks;
  /// Colors for a dark page instead of a light one.
  bool dark = false;
  /// Fill behind the drawing as `#rrggbb`; empty for a transparent figure.
  std::string background;
  /// One value per nucleotide for `ColorMode::data`; NaN marks a missing one.
  std::vector<double> values;
  /// Last nucleotide of every strand but the final one (0-based, ascending).
  std::vector<int> strand_ends;
  /// Label every this many positions; 0 for none.
  int number_every = number_by_length;
  /// The number shown on the first nucleotide.
  int number_start = 1;
};

/// Structure element of a nucleotide, in the order of the editor's legend.
enum class Element { helix, hairpin_loop, internal_loop, multiloop, exterior };

/**
 * The element each nucleotide belongs to. A paired nucleotide is helix; an
 * unpaired one takes the kind of the loop enclosing it, by how many helices
 * branch off that loop, or exterior when no pair encloses it.
 *
 * @param pair_map Partner of each nucleotide, -1 when unpaired; nested pairs only.
 */
[[nodiscard]] std::vector<Element> structure_elements(const std::vector<int>& pair_map);

/// Where one position number is drawn, in the coordinates it was placed in.
struct NumberLabel {
  int index = 0;
  double x = 0.0;
  double y = 0.0;
};

/// A straight mark of the drawing, from one end to the other.
using Line = std::pair<Vec2, Vec2>;

/// Which positions `number_labels` numbers.
struct Numbering {
  int interval = 10;  ///< Positions between labels; values below 1 count as 1.
  int start = 1;      ///< The number of the first nucleotide.
  /// Other labels already beside the drawing (5' and 3'), which a number stays off.
  std::vector<Vec2> avoid;
  /// Lines of the drawing a number stays off: backbone, pairs, pseudoknot marks.
  std::vector<Line> lines;
  /// Each nucleotide's partner, -1 where unpaired; empty reads as all unpaired.
  std::vector<int> pair_map;
  /// The last nucleotide of every strand but the last.
  std::vector<int> strand_ends;
};

/**
 * Labels for every nucleotide whose number is a multiple of the interval. Each
 * sits on the outside of the drawing at its nucleotide: away from its partner,
 * or from the inside of the bend its strand makes. It turns from there or moves
 * out only when a disk, a placed label or a line is in the way. A number with
 * no clear spot is left out.
 *
 * @param coords    Nucleotide centers.
 * @param node_r    Disk radius, in the units of @p coords.
 * @param numbering Which positions are numbered and what the labels keep clear of.
 */
[[nodiscard]] std::vector<NumberLabel> number_labels(const Coords& coords, double node_r,
                                                     const Numbering& numbering);

/**
 * Draw @p layout as an SVG document.
 *
 * @param layout   A layout from `layout_guaranteed`.
 * @param sequence One letter per nucleotide, or empty for none.
 * @param options  Coloring, style and labels.
 * @return The SVG text, sized to the drawing with a margin for its labels. A
 *     nucleotide in one of the layout's overlaps has a red halo.
 * @throws std::invalid_argument if @p sequence or `options.values` is neither
 *     empty nor as long as the layout, or a strand end is out of range.
 */
[[nodiscard]] std::string render_svg(const LayoutResult& layout, const std::string& sequence,
                                     const FigureOptions& options = {});

}  // namespace rna_layout::render
