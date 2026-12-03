/**
 * @file render_svg.cpp
 * @brief Implements `render_svg.hpp`.
 *
 * Sizes are in output pixels with a nucleotide radius of `radius_px`, the
 * scale the editor exports at, and are the constants of its painter
 * (`web/src/render/paint.ts`) at that scale.
 */

#include "rna_layout/render_svg.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rna_layout::render {

namespace {

constexpr double pi = 3.14159265358979323846;
/// Radius of a nucleotide in the figure: large enough for letters and numbers.
constexpr double radius_px = 10.0;
/// Margin around the drawing: number labels sit 2.2 radii out, plus their digits.
constexpr double margin_px = 4.5 * radius_px;
constexpr int label_directions = 16;
constexpr double label_offset_radii = 2.2;
constexpr int ramp_steps = 32;

/// A color for each page: `[dark, light]`.
using Themed = std::array<const char*, 2>;

constexpr Themed base_a{"#5cb1ff", "#2d8fe6"};
constexpr Themed base_u{"#f3b55a", "#dd9a2f"};
constexpr Themed base_g{"#5ccb84", "#2fae5e"};
constexpr Themed base_c{"#f27a92", "#dd5876"};
constexpr Themed base_other{"#6b756f", "#8a938f"};
constexpr Themed paired_color{"#6f8fae", "#4f7399"};
constexpr Themed unpaired_color{"#b9a56a", "#b08f3c"};
constexpr Themed plain_color{"#9aa7b1", "#6f7f8c"};
constexpr Themed no_data_color{"#565f5b", "#b4bcb8"};
/// Okabe-Ito hues (distinguishable with color-vision deficiency), in `Element` order.
constexpr std::array<Themed, 5> element_colors{{{"#5aa9e6", "#0072b2"},
                                                {"#f0a94c", "#d98c00"},
                                                {"#4fc79a", "#009e73"},
                                                {"#e98bb8", "#cc79a7"},
                                                {"#a7b0ac", "#8a938f"}}};
/// The same hues, one per strand; later strands reuse them in order.
constexpr std::array<Themed, 4> strand_colors{{{"#5aa9e6", "#0072b2"},
                                               {"#f0a94c", "#d98c00"},
                                               {"#4fc79a", "#009e73"},
                                               {"#e98bb8", "#cc79a7"}}};

constexpr Themed canvas_color{"#0b0e0d", "#fbfcfc"};
constexpr Themed ink_color{"#e8ecea", "#1a1f1d"};
constexpr Themed faint_color{"#6b756f", "#8a938f"};
constexpr Themed backbone_color{"#4a5450", "#a7b0ac"};
constexpr Themed rung_color{"#6c7873", "#8e9995"};
constexpr Themed crossing_color{"#8fa7b8", "#5f7f99"};
constexpr Themed overlap_color{"#e5484d", "#d1383d"};
constexpr Themed disk_edge_color{"rgba(0,0,0,.35)", "rgba(0,0,0,.22)"};

const std::vector<std::string>& position_stops(bool dark) {
  static const std::vector<std::string> dark_stops{"#7b6ee0", "#4c8fe0", "#2fb5c4",
                                                   "#3ccf91", "#9bdc4a", "#fde725"};
  static const std::vector<std::string> light_stops{"#440154", "#482878", "#3e4a89",
                                                    "#31688e", "#26828e", "#1f9e89",
                                                    "#35b779", "#6ece58", "#a5d02c"};
  return dark ? dark_stops : light_stops;
}

const std::vector<std::string>& data_stops(bool dark) {
  static const std::vector<std::string> dark_stops{"#fff3b0", "#fecc5c", "#fd8d3c", "#f4502f",
                                                   "#e0264a"};
  static const std::vector<std::string> light_stops{"#e3cc6a", "#f8b64c", "#f58a36", "#e3432a",
                                                    "#a8102c"};
  return dark ? dark_stops : light_stops;
}

std::string themed(const Themed& color, bool dark) { return color[dark ? 0 : 1]; }

std::array<int, 3> channels_of(const std::string& hex) {
  const long value = std::stol(hex.substr(1), nullptr, 16);
  return {static_cast<int>(value >> 16), static_cast<int>((value >> 8) & 255),
          static_cast<int>(value & 255)};
}

/// @p steps colors evenly spaced along the piecewise-linear ramp through @p stops.
std::vector<std::string> ramp(const std::vector<std::string>& stops, int steps) {
  std::vector<std::string> colors;
  const int last_stop = static_cast<int>(stops.size()) - 1;
  for (int step = 0; step < steps; ++step) {
    const double along = static_cast<double>(step) / (steps - 1) * last_stop;
    const int from = std::min(static_cast<int>(along), last_stop - 1);
    const std::array<int, 3> a = channels_of(stops[from]);
    const std::array<int, 3> b = channels_of(stops[from + 1]);
    char hex[8];
    std::snprintf(hex, sizeof hex, "#%02x%02x%02x",
                  static_cast<int>(std::lround(a[0] + (b[0] - a[0]) * (along - from))),
                  static_cast<int>(std::lround(a[1] + (b[1] - a[1]) * (along - from))),
                  static_cast<int>(std::lround(a[2] + (b[2] - a[2]) * (along - from))));
    colors.emplace_back(hex);
  }
  return colors;
}

/// Dark or white text, whichever has the higher contrast (WCAG relative luminance) on @p hex.
std::string ink_on(const std::string& hex) {
  const auto linear = [](int channel) {
    const double c = channel / 255.0;
    return c <= 0.03928 ? c / 12.92 : std::pow((c + 0.055) / 1.055, 2.4);
  };
  const std::array<int, 3> rgb = channels_of(hex);
  const double luminance =
      0.2126 * linear(rgb[0]) + 0.7152 * linear(rgb[1]) + 0.0722 * linear(rgb[2]);
  // Dark ink (#0f1413, luminance 0.007) wins when the color is lighter than the crossover.
  return (luminance + 0.05) / 0.057 > 1.05 / (luminance + 0.05) ? "#0f1413" : "#ffffff";
}

/// A, U, G or C for a sequence letter (T read as U, any case), else 0.
char canonical_base(char letter) {
  const char upper = static_cast<char>(std::toupper(static_cast<unsigned char>(letter)));
  const char base = upper == 'T' ? 'U' : upper;
  return base == 'A' || base == 'U' || base == 'G' || base == 'C' ? base : '\0';
}

/// Colors binned along a ramp between the least and greatest finite value.
std::vector<std::string> ramped(const std::vector<double>& values,
                                const std::vector<std::string>& stops, bool dark) {
  double least = std::numeric_limits<double>::infinity();
  double greatest = -least;
  for (const double value : values) {
    if (std::isfinite(value)) {
      least = std::min(least, value);
      greatest = std::max(greatest, value);
    }
  }
  const double span = greatest > least ? greatest - least : 1.0;
  const std::vector<std::string> colors = ramp(stops, ramp_steps);
  std::vector<std::string> fills;
  for (const double value : values) {
    const bool measured = std::isfinite(value);
    const auto bin = measured ? std::lround((value - least) / span * (ramp_steps - 1)) : 0;
    fills.push_back(measured ? colors[static_cast<std::size_t>(bin)] : themed(no_data_color, dark));
  }
  return fills;
}

/// Which strand each nucleotide is on, given the last nucleotide of each strand.
std::vector<int> strand_of(std::size_t count, const std::vector<int>& strand_ends) {
  std::vector<int> strand(count, 0);
  for (const int end : strand_ends) {
    for (std::size_t i = static_cast<std::size_t>(end) + 1; i < count; ++i) {
      ++strand[i];
    }
  }
  return strand;
}

/// What is drawn: the layout in figure pixels (y down) with its sequence.
struct Scene {
  std::vector<double> x;
  std::vector<double> y;
  const LayoutResult* layout;
  const std::string* sequence;
  const FigureOptions* options;
  double scale;
  /// Left and top edge of the drawing, in page-oriented engine units.
  double min_x = 0.0;
  double min_y = 0.0;

  [[nodiscard]] std::size_t size() const { return x.size(); }
  /// The figure pixel of an engine point. The engine's y axis points up and
  /// the page's down: y is negated here and in `render_svg`'s bounds only.
  [[nodiscard]] Vec2 placed(double engine_x, double engine_y) const {
    return {(engine_x - min_x) * scale + margin_px, (-engine_y - min_y) * scale + margin_px};
  }
  [[nodiscard]] bool has_break_after(std::size_t i) const {
    const std::vector<int>& ends = options->strand_ends;
    return std::find(ends.begin(), ends.end(), static_cast<int>(i)) != ends.end();
  }
};

/// The fill of each nucleotide for the chosen color mode.
std::vector<std::string> fills_of(const Scene& scene) {
  const FigureOptions& options = *scene.options;
  const std::vector<int>& pair_map = scene.layout->pair_map;
  const std::size_t count = scene.size();
  const bool dark = options.dark;
  std::vector<std::string> fills(count);
  switch (options.color) {
    case ColorMode::base:
      if (!scene.sequence->empty()) {
        for (std::size_t i = 0; i < count; ++i) {
          const char base = canonical_base((*scene.sequence)[i]);
          fills[i] = themed(base == 'A'   ? base_a
                            : base == 'U' ? base_u
                            : base == 'G' ? base_g
                            : base == 'C' ? base_c
                                          : base_other,
                            dark);
        }
        return fills;
      }
      [[fallthrough]];  // without a sequence the bases cannot be told apart
    case ColorMode::paired:
      for (std::size_t i = 0; i < count; ++i) {
        fills[i] = themed(pair_map[i] >= 0 ? paired_color : unpaired_color, dark);
      }
      return fills;
    case ColorMode::element: {
      const std::vector<Element> elements = structure_elements(pair_map);
      for (std::size_t i = 0; i < count; ++i) {
        fills[i] = themed(element_colors[static_cast<std::size_t>(elements[i])], dark);
      }
      return fills;
    }
    case ColorMode::position: {
      std::vector<double> positions(count);
      for (std::size_t i = 0; i < count; ++i) {
        positions[i] = static_cast<double>(i);
      }
      return ramped(positions, position_stops(dark), dark);
    }
    case ColorMode::data: {
      const std::vector<double> missing(count, std::numeric_limits<double>::quiet_NaN());
      return ramped(options.values.empty() ? missing : options.values, data_stops(dark), dark);
    }
    case ColorMode::strand: {
      const std::vector<int> strand = strand_of(count, options.strand_ends);
      for (std::size_t i = 0; i < count; ++i) {
        fills[i] =
            themed(strand_colors[static_cast<std::size_t>(strand[i]) % strand_colors.size()], dark);
      }
      return fills;
    }
    case ColorMode::plain:
      std::fill(fills.begin(), fills.end(), themed(plain_color, dark));
      return fills;
  }
  return fills;
}

/// A coordinate as SVG text: two decimals, trailing zeros dropped.
std::string num(double value) {
  char text[32];
  std::snprintf(text, sizeof text, "%.2f", value);
  std::string out = text;
  out.erase(out.find_last_not_of('0') + 1);
  if (out.back() == '.') {
    out.pop_back();
  }
  return out == "-0" ? "0" : out;
}

std::string point(double x, double y) { return num(x) + " " + num(y); }

/// The SVG elements of a figure, in paint order.
class Svg {
 public:
  void stroke(const std::string& path, const std::string& color, double width,
              const std::string& dash = "") {
    if (path.empty()) {
      return;
    }
    elements_ += "<path d=\"" + path + "\" fill=\"none\" stroke=\"" + color + "\" stroke-width=\"" +
                 num(width) + "\" stroke-linecap=\"round\" stroke-linejoin=\"round\"" +
                 (dash.empty() ? "" : " stroke-dasharray=\"" + dash + "\"") + "/>\n";
  }

  void circle(double x, double y, double r, const std::string& paint) {
    elements_ += "<circle cx=\"" + num(x) + "\" cy=\"" + num(y) + "\" r=\"" + num(r) + "\" " +
                 paint + "/>\n";
  }

  /// Text centered on `(x, y)`; @p font is the element's font attributes.
  void text(double x, double y, const std::string& content, const std::string& font) {
    elements_ += "<text x=\"" + num(x) + "\" y=\"" + num(y) +
                 "\" text-anchor=\"middle\" dominant-baseline=\"central\" " + font + ">" + content +
                 "</text>\n";
  }

  [[nodiscard]] const std::string& elements() const { return elements_; }

 private:
  std::string elements_;
};

const char* const sans_family =
    "font-family=\"ui-sans-serif, system-ui, Helvetica, Arial, sans-serif\"";
const char* const mono_family = "font-family=\"ui-monospace, SFMono-Regular, Menlo, monospace\"";

std::string font(const char* family, double size_px, int weight, const std::string& color) {
  return std::string(family) + " font-size=\"" + num(size_px) + "\" font-weight=\"" +
         std::to_string(weight) + "\" fill=\"" + color + "\"";
}

void draw_backbone(Svg& svg, const Scene& scene) {
  std::string path;
  for (std::size_t i = 0; i < scene.size(); ++i) {
    const bool starts_strand = i == 0 || scene.has_break_after(i - 1);
    path += (starts_strand ? "M" : "L") + point(scene.x[i], scene.y[i]);
  }
  svg.stroke(path, themed(backbone_color, scene.options->dark), std::max(0.7, 2.2 * scene.scale));
}

/// Base composition of a pair: 'G' for G-C, 'A' for A-U, 'W' for a G-U wobble, else 0.
char bond_of(const Scene& scene, std::size_t i, std::size_t j) {
  if (scene.sequence->empty()) {
    return '\0';
  }
  std::string pair{canonical_base((*scene.sequence)[i]), canonical_base((*scene.sequence)[j])};
  std::sort(pair.begin(), pair.end());
  return pair == "CG" ? 'G' : pair == "AU" ? 'A' : pair == "GU" ? 'W' : '\0';
}

/// Pairs as rungs. Between bare letters the rung shows composition, as in the
/// editor: two lines for G-C, one for A-U, an open circle for a wobble and a
/// filled one for anything else.
void draw_pair_rungs(Svg& svg, const Scene& scene) {
  const bool dark = scene.options->dark;
  const bool by_composition = scene.options->style == NucleotideStyle::letters;
  const std::string color = themed(rung_color, dark);
  const double width = std::max(0.6, 1.6 * scene.scale);
  const double split = 0.2 * radius_px;
  const double marker_r = 0.36 * radius_px;
  const std::vector<int>& pair_map = scene.layout->pair_map;
  std::string rungs;
  for (std::size_t i = 0; i < scene.size(); ++i) {
    const int partner = pair_map[i];
    if (partner <= static_cast<int>(i)) {
      continue;
    }
    const auto j = static_cast<std::size_t>(partner);
    const double dx = scene.x[j] - scene.x[i];
    const double dy = scene.y[j] - scene.y[i];
    const double length = std::max(std::hypot(dx, dy), 1e-9);
    const char bond = by_composition ? bond_of(scene, i, j) : 'A';
    const double side = bond == 'G' ? split : 0.0;
    const double ox = -dy / length * side;
    const double oy = dx / length * side;
    rungs += "M" + point(scene.x[i] + ox, scene.y[i] + oy) + "L" +
             point(scene.x[j] + ox, scene.y[j] + oy);
    if (bond == 'G') {
      rungs += "M" + point(scene.x[i] - ox, scene.y[i] - oy) + "L" +
               point(scene.x[j] - ox, scene.y[j] - oy);
    }
  }
  svg.stroke(rungs, color, width);
  for (std::size_t i = 0; by_composition && i < scene.size(); ++i) {
    const int partner = pair_map[i];
    if (partner <= static_cast<int>(i)) {
      continue;
    }
    const auto j = static_cast<std::size_t>(partner);
    const char bond = bond_of(scene, i, j);
    if (bond == 'G' || bond == 'A') {
      continue;
    }
    const std::string fill = bond == 'W' ? themed(canvas_color, dark) : color;
    svg.circle((scene.x[i] + scene.x[j]) / 2, (scene.y[i] + scene.y[j]) / 2, marker_r,
               "fill=\"" + fill + "\" stroke=\"" + color + "\" stroke-width=\"" +
                   num(std::max(1.0, 0.13 * radius_px)) + "\"");
  }
}

/// Pairs of an arc plot: a half circle above the line for each.
void draw_pair_arches(Svg& svg, const Scene& scene) {
  std::string arches;
  for (std::size_t i = 0; i < scene.size(); ++i) {
    const int partner = scene.layout->pair_map[i];
    if (partner <= static_cast<int>(i)) {
      continue;
    }
    const auto j = static_cast<std::size_t>(partner);
    const std::string r = num(std::abs(scene.x[j] - scene.x[i]) / 2);
    arches += "M" + point(scene.x[i], scene.y[i]) + "A" + r + " " + r + " 0 0 1 " +
              point(scene.x[j], scene.y[i]);
  }
  svg.stroke(arches, themed(rung_color, scene.options->dark), std::max(0.6, 1.6 * scene.scale));
}

/// Pseudoknot pairs: dashed straight connectors and routed lines.
void draw_crossing_pairs(Svg& svg, const Scene& scene) {
  std::string path;
  for (const auto& [i, j] : scene.layout->crossing_pairs) {
    path += "M" +
            point(scene.x[static_cast<std::size_t>(i)], scene.y[static_cast<std::size_t>(i)]) +
            "L" + point(scene.x[static_cast<std::size_t>(j)], scene.y[static_cast<std::size_t>(j)]);
  }
  for (const RoutedLine& line : scene.layout->crossing_lines) {
    for (std::size_t k = 0; k < line.points.size(); ++k) {
      const Vec2 at = scene.placed(line.points[k].x, line.points[k].y);
      path += (k == 0 ? "M" : "L") + point(at.x, at.y);
    }
  }
  const double unit = std::max(scene.scale, 0.4);
  svg.stroke(path, themed(crossing_color, scene.options->dark), std::max(0.8, 2 * scene.scale),
             num(5 * unit) + " " + num(4 * unit));
}

/// Trace style: each nucleotide's stretch of backbone, midpoint to midpoint, in its color.
void draw_trace(Svg& svg, const Scene& scene, const std::vector<std::string>& fills) {
  for (std::size_t i = 0; i < scene.size(); ++i) {
    const std::size_t before = i > 0 && !scene.has_break_after(i - 1) ? i - 1 : i;
    const std::size_t after = i + 1 < scene.size() && !scene.has_break_after(i) ? i + 1 : i;
    svg.stroke("M" + point((scene.x[before] + scene.x[i]) / 2, (scene.y[before] + scene.y[i]) / 2) +
                   "L" + point(scene.x[i], scene.y[i]) + "L" +
                   point((scene.x[i] + scene.x[after]) / 2, (scene.y[i] + scene.y[after]) / 2),
               fills[i], std::max(1.5, 0.9 * radius_px));
  }
}

/// The style actually drawn: letters need a sequence, and fall back to disks without one.
NucleotideStyle drawn_style(const Scene& scene) {
  const NucleotideStyle wanted = scene.options->style;
  return wanted == NucleotideStyle::letters && scene.sequence->empty() ? NucleotideStyle::disks
                                                                       : wanted;
}

/// The nucleotides of an overlapping primitive: itself, both ends of a
/// backbone segment, or both ends of a pair.
std::vector<int> nucleotides_of(const overlap::PrimId& id, const std::vector<int>& pair_map) {
  const int last = static_cast<int>(pair_map.size()) - 1;
  if (id.kind == overlap::PrimKind::bb && id.index < last) {
    return {id.index, id.index + 1};
  }
  const int partner = pair_map[static_cast<std::size_t>(id.index)];
  if (id.kind == overlap::PrimKind::pair && partner >= 0) {
    return {id.index, partner};
  }
  return {id.index};
}

/// A red halo under every nucleotide in an overlap, as the editor draws: a
/// figure of a flagged layout never looks clean.
void draw_overlap_halos(Svg& svg, const Scene& scene) {
  std::set<int> overlapping;
  for (const overlap::Witness& witness : scene.layout->witnesses) {
    for (const overlap::PrimId& id : {witness.id_a, witness.id_b}) {
      const std::vector<int> touched = nucleotides_of(id, scene.layout->pair_map);
      overlapping.insert(touched.begin(), touched.end());
    }
  }
  const std::string paint =
      "fill=\"" + themed(overlap_color, scene.options->dark) + "\" opacity=\"0.25\"";
  for (const int i : overlapping) {
    const auto at = static_cast<std::size_t>(i);
    svg.circle(scene.x[at], scene.y[at], radius_px + 8 * scene.scale, paint);
  }
}

void draw_nucleotides(Svg& svg, const Scene& scene, const std::vector<std::string>& fills) {
  const bool dark = scene.options->dark;
  const NucleotideStyle style = drawn_style(scene);
  // Rings and letters sit on a canvas-colored disk that masks the lines beneath.
  const double ring = style == NucleotideStyle::rings ? std::max(1.0, 0.24 * radius_px) : 0.0;
  for (std::size_t i = 0; i < scene.size(); ++i) {
    if (style == NucleotideStyle::disks) {
      svg.circle(scene.x[i], scene.y[i], radius_px,
                 "fill=\"" + fills[i] + "\" stroke=\"" + themed(disk_edge_color, dark) +
                     "\" stroke-width=\"" + num(std::max(0.5, scene.scale)) + "\"");
    } else {
      svg.circle(
          scene.x[i], scene.y[i], radius_px - ring / 2,
          "fill=\"" + themed(canvas_color, dark) + "\"" +
              (ring > 0 ? " stroke=\"" + fills[i] + "\" stroke-width=\"" + num(ring) + "\"" : ""));
    }
  }
}

void draw_letters(Svg& svg, const Scene& scene, const std::vector<std::string>& fills) {
  if (scene.sequence->empty()) {
    return;
  }
  const NucleotideStyle style = drawn_style(scene);
  const bool bare = style == NucleotideStyle::letters;
  const double size = radius_px * (bare ? 1.75 : style == NucleotideStyle::rings ? 1.05 : 1.15);
  for (std::size_t i = 0; i < scene.size(); ++i) {
    const std::string color = style == NucleotideStyle::disks ? ink_on(fills[i])
                              : bare                          ? fills[i]
                                     : themed(ink_color, scene.options->dark);
    svg.text(scene.x[i], scene.y[i] + radius_px * 0.06, std::string(1, (*scene.sequence)[i]),
             font(sans_family, size, bare ? 700 : 600, color));
  }
}

/// Numbering interval by length (the editor's display defaults).
int interval_for(std::size_t length) {
  return length < 300 ? 10 : length < 1000 ? 20 : length < 3000 ? 50 : 100;
}

/// A 5' or 3' label and where it is drawn.
struct EndLabel {
  Vec2 at;
  const char* text;
  std::size_t nucleotide;
};

/**
 * Around a loop the two ends at a break point across each other, which would
 * put each label over the other strand's end: such a pair trades places.
 */
void settle_breaks(std::vector<EndLabel>& labels, const Scene& scene) {
  const auto gap = [&](const EndLabel& label, std::size_t i) {
    return std::hypot(label.at.x - scene.x[i], label.at.y - scene.y[i]);
  };
  for (std::size_t k = 0; k + 1 < labels.size(); ++k) {
    EndLabel& three = labels[k];
    EndLabel& five = labels[k + 1];
    const bool is_break = five.nucleotide == three.nucleotide + 1;
    if (is_break && gap(three, five.nucleotide) < gap(three, three.nucleotide) &&
        gap(five, three.nucleotide) < gap(five, five.nucleotide)) {
      std::swap(three.at, five.at);
    }
    // In a small loop both can land on one spot: they move apart, side by side like their ends.
    const double apart = radius_px * 2.6;
    if (is_break && std::hypot(three.at.x - five.at.x, three.at.y - five.at.y) < apart) {
      const double dx = scene.x[five.nucleotide] - scene.x[three.nucleotide];
      const double dy = scene.y[five.nucleotide] - scene.y[three.nucleotide];
      const double half = apart / 2 / std::max(std::hypot(dx, dy), 1e-9);
      const Vec2 middle{(three.at.x + five.at.x) / 2, (three.at.y + five.at.y) / 2};
      three.at = {middle.x - dx * half, middle.y - dy * half};
      five.at = {middle.x + dx * half, middle.y + dy * half};
    }
  }
}

/// 5' and 3' beside the ends of every strand, pointing away from the strand.
std::vector<EndLabel> strand_end_labels(const Scene& scene) {
  const std::size_t count = scene.size();
  std::vector<EndLabel> labels;
  const auto label = [&](std::size_t at, std::size_t toward, const char* text) {
    const double dx = scene.x[at] - scene.x[toward];
    const double dy = scene.y[at] - scene.y[toward];
    const double reach = radius_px * 2.3 / std::max(std::hypot(dx, dy), 1e-9);
    labels.push_back({{scene.x[at] + dx * reach, scene.y[at] + dy * reach}, text, at});
  };
  for (std::size_t i = 0; i < count; ++i) {
    const bool first = i == 0 || scene.has_break_after(i - 1);
    const bool last = i + 1 == count || scene.has_break_after(i);
    // A strand of one nucleotide has no direction to label.
    if (first && !last) {
      label(i, i + 1, "5\xE2\x80\xB2");
    }
    if (last && !first) {
      label(i, i - 1, "3\xE2\x80\xB2");
    }
  }
  settle_breaks(labels, scene);
  return labels;
}

void draw_strand_ends(Svg& svg, const std::vector<EndLabel>& ends, bool dark) {
  const std::string style =
      font(sans_family, std::max(10.0, radius_px * 1.05), 600, themed(ink_color, dark));
  for (const EndLabel& end : ends) {
    svg.text(end.at.x, end.at.y, end.text, style);
  }
}

/// Position numbers, each clear of the strand end labels @p ends.
void draw_numbers(Svg& svg, const Scene& scene, const std::vector<EndLabel>& ends) {
  const FigureOptions& options = *scene.options;
  if (options.number_every == 0) {
    return;
  }
  Numbering numbering{options.number_every > 0 ? options.number_every : interval_for(scene.size()),
                      options.number_start,
                      {}};
  for (const EndLabel& end : ends) {
    numbering.avoid.push_back(end.at);
  }
  const std::string style =
      font(mono_family, std::max(9.0, radius_px * 0.95), 400, themed(faint_color, options.dark));
  for (const NumberLabel& label : number_labels({scene.x, scene.y}, radius_px, numbering)) {
    svg.text(label.x, label.y, std::to_string(label.index + options.number_start), style);
  }
}

void validate(const LayoutResult& layout, const std::string& sequence,
              const FigureOptions& options) {
  const std::size_t count = layout.coords.x.size();
  if (!sequence.empty() && sequence.size() != count) {
    throw std::invalid_argument("The sequence has " + std::to_string(sequence.size()) +
                                " letters but the structure has " + std::to_string(count) +
                                " positions");
  }
  if (!options.values.empty() && options.values.size() != count) {
    throw std::invalid_argument("There are " + std::to_string(options.values.size()) +
                                " data values but the structure has " + std::to_string(count) +
                                " positions");
  }
  for (const int end : options.strand_ends) {
    if (end < 0 || static_cast<std::size_t>(end) + 1 >= count) {
      throw std::invalid_argument("A strand cannot end at position " + std::to_string(end + 1));
    }
  }
}

}  // namespace

std::vector<Element> structure_elements(const std::vector<int>& pair_map) {
  const std::size_t count = pair_map.size();
  constexpr int no_owner = -1;
  std::vector<int> owner(count, no_owner);  // opening nucleotide of the enclosing pair
  std::vector<int> branches(count, 0);
  std::vector<int> open;
  for (std::size_t i = 0; i < count; ++i) {
    const int partner = pair_map[i];
    if (partner < 0) {
      owner[i] = open.empty() ? no_owner : open.back();
    } else if (partner > static_cast<int>(i)) {
      if (!open.empty()) {
        ++branches[static_cast<std::size_t>(open.back())];
      }
      open.push_back(static_cast<int>(i));
    } else if (!open.empty()) {
      open.pop_back();
    }
  }
  std::vector<Element> elements(count, Element::helix);
  for (std::size_t i = 0; i < count; ++i) {
    if (pair_map[i] >= 0) {
      continue;
    }
    if (owner[i] == no_owner) {
      elements[i] = Element::exterior;
      continue;
    }
    const int helices_off_loop = branches[static_cast<std::size_t>(owner[i])];
    elements[i] = helices_off_loop == 0   ? Element::hairpin_loop
                  : helices_off_loop == 1 ? Element::internal_loop
                                          : Element::multiloop;
  }
  return elements;
}

std::vector<NumberLabel> number_labels(const Coords& coords, double node_r,
                                       const Numbering& numbering) {
  const int start = numbering.start;
  const std::vector<double>& x = coords.x;
  const std::vector<double>& y = coords.y;
  const std::size_t count = x.size();
  if (count == 0) {
    return {};
  }
  double center_x = 0.0;
  double center_y = 0.0;
  for (std::size_t i = 0; i < count; ++i) {
    center_x += x[i] / static_cast<double>(count);
    center_y += y[i] / static_cast<double>(count);
  }
  const int step = std::max(1, numbering.interval);
  const double offset = node_r * label_offset_radii;
  const double reach = offset + node_r * 2;  // only disks this close can touch a label
  const auto is_near = [&](double ax, double ay, double bx, double by) {
    return std::abs(ax - bx) < reach && std::abs(ay - by) < reach;
  };
  std::vector<NumberLabel> labels;
  for (std::size_t i = 0; i < count; ++i) {
    if ((static_cast<int>(i) + start) % step != 0) {
      continue;
    }
    const double outward = std::max(std::hypot(x[i] - center_x, y[i] - center_y), 1e-12);
    const double out_x = (x[i] - center_x) / outward;
    const double out_y = (y[i] - center_y) / outward;
    NumberLabel best{static_cast<int>(i), x[i] + out_x * offset, y[i] + out_y * offset};
    double best_score = -1.0;
    for (int k = 0; k < label_directions; ++k) {
      const double angle = 2 * pi * k / label_directions;
      const double px = x[i] + std::cos(angle) * offset;
      const double py = y[i] + std::sin(angle) * offset;
      double clear = reach;
      for (std::size_t j = 0; j < count; ++j) {
        if (j != i && is_near(x[j], y[j], x[i], y[i])) {
          clear = std::min(clear, std::hypot(px - x[j], py - y[j]));
        }
      }
      // A number is wider than a disk, so a placed label counts as a radius nearer.
      for (const NumberLabel& placed : labels) {
        if (is_near(placed.x, placed.y, x[i], y[i])) {
          clear = std::min(clear, std::hypot(px - placed.x, py - placed.y) - node_r);
        }
      }
      for (const Vec2& other : numbering.avoid) {
        if (is_near(other.x, other.y, x[i], y[i])) {
          clear = std::min(clear, std::hypot(px - other.x, py - other.y) - node_r);
        }
      }
      const double score =
          clear + node_r * 0.5 * (std::cos(angle) * out_x + std::sin(angle) * out_y);
      if (score > best_score) {
        best_score = score;
        best.x = px;
        best.y = py;
      }
    }
    labels.push_back(best);
  }
  return labels;
}

std::string render_svg(const LayoutResult& layout, const std::string& sequence,
                       const FigureOptions& options) {
  validate(layout, sequence, options);
  const std::size_t count = layout.coords.x.size();
  Scene scene{{}, {}, &layout, &sequence, &options, count ? radius_px / layout.node_r : 1.0};

  constexpr double unset = std::numeric_limits<double>::infinity();
  double min_x = unset, max_x = -unset, min_y = unset, max_y = -unset;
  const auto widen = [&](double px, double py) {
    min_x = std::min(min_x, px);
    max_x = std::max(max_x, px);
    min_y = std::min(min_y, py);
    max_y = std::max(max_y, py);
  };
  for (std::size_t i = 0; i < count; ++i) {
    widen(layout.coords.x[i], -layout.coords.y[i]);
  }
  for (const RoutedLine& line : layout.crossing_lines) {
    for (const Vec2& p : line.points) {
      widen(p.x, -p.y);
    }
  }
  if (count == 0) {
    min_x = max_x = min_y = max_y = 0.0;
  }
  const bool arches = layout.diagram == Diagram::ArcPlot;
  if (arches) {
    min_y -= (max_x - min_x) / 2;  // the widest pair's arch rises by half its span
  }
  scene.min_x = min_x;
  scene.min_y = min_y;
  for (std::size_t i = 0; i < count; ++i) {
    const Vec2 at = scene.placed(layout.coords.x[i], layout.coords.y[i]);
    scene.x.push_back(at.x);
    scene.y.push_back(at.y);
  }
  const int width = static_cast<int>(std::ceil((max_x - min_x) * scene.scale + 2 * margin_px));
  const int height = static_cast<int>(std::ceil((max_y - min_y) * scene.scale + 2 * margin_px));

  Svg svg;
  const std::vector<std::string> fills = fills_of(scene);
  const bool trace = options.style == NucleotideStyle::trace;
  if (count > 0) {
    if (!trace) {
      draw_backbone(svg, scene);
    }
    arches ? draw_pair_arches(svg, scene) : draw_pair_rungs(svg, scene);
    draw_crossing_pairs(svg, scene);
    draw_overlap_halos(svg, scene);
    if (trace) {
      draw_trace(svg, scene, fills);
    } else {
      draw_nucleotides(svg, scene, fills);
      draw_letters(svg, scene, fills);
    }
    const std::vector<EndLabel> ends = strand_end_labels(scene);
    draw_numbers(svg, scene, ends);
    draw_strand_ends(svg, ends, options.dark);
  }

  const std::string size =
      "width=\"" + std::to_string(width) + "\" height=\"" + std::to_string(height) + "\"";
  std::string out = "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " +
                    std::to_string(width) + " " + std::to_string(height) + "\" " + size + ">\n";
  if (!options.background.empty()) {
    out += "<rect " + size + " fill=\"" + options.background + "\"/>\n";
  }
  return out + svg.elements() + "</svg>\n";
}

}  // namespace rna_layout::render
