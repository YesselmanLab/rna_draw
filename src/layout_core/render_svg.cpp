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
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <queue>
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
/// Margin on every side of what is drawn.
constexpr double margin_px = 1.5 * radius_px;
constexpr int label_directions = 16;
/// The most turns from the direction asked for that still point to its side: under a quarter
/// circle.
constexpr int label_outward_turns = label_directions / 4 - 1;
/// Half the width of a label per character, and half its height, in radii.
constexpr double label_half_character = 0.29;
constexpr double label_half_height = 0.4;
/// Half the width of the widest line drawn, in radii: the backbone of the trace style.
constexpr double label_line_half = 0.45;
/// Gaps tried between a nucleotide and its label, in radii: the next only when the one before
/// leaves no clear spot.
constexpr std::array<double, 3> label_gaps = {0.6, 1.4, 2.2};
/// A label with this much room around it, in radii, is clear.
constexpr double label_clear = 0.15;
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
constexpr Themed backbone_color{"#616966", "#888f8c"};
constexpr Themed rung_color{"#6c7873", "#7a8480"};
constexpr Themed crossing_color{"#8fa7b8", "#5f7f99"};
constexpr Themed overlap_color{"#e5484d", "#d1383d"};
/// How far toward black the rim of a disk is from its fill.
constexpr std::array<double, 2> disk_edge_shade{0.35, 0.22};  // dark page, light page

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

/// WCAG relative luminance of a color.
double luminance_of(const std::string& hex) {
  const auto linear = [](int channel) {
    const double c = channel / 255.0;
    return c <= 0.03928 ? c / 12.92 : std::pow((c + 0.055) / 1.055, 2.4);
  };
  const std::array<int, 3> rgb = channels_of(hex);
  return 0.2126 * linear(rgb[0]) + 0.7152 * linear(rgb[1]) + 0.0722 * linear(rgb[2]);
}

double contrast(double a, double b) { return (std::max(a, b) + 0.05) / (std::min(a, b) + 0.05); }

/// Dark or white text, whichever has the higher contrast on @p hex.
std::string ink_on(const std::string& hex) {
  const double fill = luminance_of(hex);
  return contrast(fill, luminance_of("#0f1413")) > contrast(fill, 1.0) ? "#0f1413" : "#ffffff";
}

/// The contrast a color drawn bare on the canvas must reach (WCAG 1.4.11, graphics and large text).
constexpr double bare_contrast = 3.0;
/// Steps from a color to black or white among which `legible` picks.
constexpr int legible_steps = 16;

/// @p rgb moved @p fraction of the way to the gray level @p toward, as `#rrggbb`.
std::string mixed(const std::array<int, 3>& rgb, int toward, double fraction) {
  char text[8];
  const auto mix = [&](int channel) {
    return static_cast<int>(std::lround(channel + (toward - channel) * fraction));
  };
  std::snprintf(text, sizeof text, "#%02x%02x%02x", mix(rgb[0]), mix(rgb[1]), mix(rgb[2]));
  return text;
}

/**
 * @p hex as drawn with no disk behind it (a letter, ring or trace on the canvas): itself when it
 * shows well enough, else moved toward black on a light canvas or white on a dark one, by the
 * fewest sixteenths that do. Mirrors `legible` in color.ts.
 */
std::string legible(const std::string& hex, bool dark) {
  const double ground = luminance_of(themed(canvas_color, dark));
  const int toward = ground > 0.18 ? 0 : 255;
  const std::array<int, 3> rgb = channels_of(hex);
  for (int step = 0; step <= legible_steps; ++step) {
    const std::string moved = mixed(rgb, toward, static_cast<double>(step) / legible_steps);
    if (contrast(luminance_of(moved), ground) >= bare_contrast) {
      return moved;
    }
  }
  return hex;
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
                 "\" text-anchor=\"middle\" dominant-baseline=\"central\" " + font + ">";
    for (const char symbol :
         content) {  // a letter the file format reserves is written as its entity
      elements_ += symbol == '&'   ? "&amp;"
                   : symbol == '<' ? "&lt;"
                   : symbol == '>' ? "&gt;"
                                   : std::string(1, symbol);
    }
    elements_ += "</text>\n";
  }

  /**
   * Hide what is drawn so far inside a circle. With a @p cover color the circle is filled
   * with it; with none (a picture with no background) the circle is cut out instead, so
   * the page shows through. Holes cut one after another share a mask.
   */
  void hide(double x, double y, double r, const std::string& cover) {
    if (!cover.empty()) {
      circle(x, y, r, "fill=\"" + cover + "\"");
      return;
    }
    if (elements_.size() != cut_size_) {
      masks_.emplace_back();
      elements_ =
          "<g mask=\"url(#cut" + std::to_string(masks_.size()) + ")\">\n" + elements_ + "</g>\n";
      cut_size_ = elements_.size();
    }
    masks_.back() += "<circle cx=\"" + num(x) + "\" cy=\"" + num(y) + "\" r=\"" + num(r) + "\"/>";
  }

  /// Everything drawn, with the masks its holes are cut by.
  [[nodiscard]] std::string elements() const {
    std::string out;
    for (std::size_t k = 0; k < masks_.size(); ++k) {
      out += "<mask id=\"cut" + std::to_string(k + 1) +
             "\"><rect x=\"-1e6\" y=\"-1e6\" width=\"2e6\" height=\"2e6\" fill=\"#fff\"/>" +
             masks_[k] + "</mask>\n";
    }
    return out + elements_;
  }

 private:
  std::string elements_;
  std::vector<std::string> masks_;            ///< The holes of each mask, as black circles.
  std::size_t cut_size_ = std::string::npos;  ///< Length of `elements_` when the last hole was cut.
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
  // An open marker hides the rung beneath it; all are hidden first, then every marker is drawn.
  for (const bool hiding : {true, false}) {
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
      const double x = (scene.x[i] + scene.x[j]) / 2;
      const double y = (scene.y[i] + scene.y[j]) / 2;
      if (hiding) {
        if (bond == 'W') {
          svg.hide(x, y, marker_r, scene.options->background);
        }
        continue;
      }
      svg.circle(x, y, marker_r,
                 "fill=\"" + (bond == 'W' ? std::string("none") : color) + "\" stroke=\"" + color +
                     "\" stroke-width=\"" + num(std::max(1.0, 0.13 * radius_px)) + "\"");
    }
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

using Polyline = std::vector<Vec2>;

/// How far beside its residues the line along a pseudoknot run sits, in radii.
constexpr double run_line_radii = 1.5;

/// How far from the nucleotides a dashed pseudoknot line keeps, in radii: a radius outside a run
/// line where there is room, else beside it, else just off the nucleotides.
constexpr std::array<double, 3> link_radii{run_line_radii + 1, run_line_radii, 1.0};

/// One pseudoknot pair as drawn before bundling: its residues and the path between them.
struct CrossingLink {
  std::size_t five;
  std::size_t three;
  Polyline path;  ///< From `five` to `three`, in figure coordinates.
};

/// Every pseudoknot pair of the layout, 5' residue first, in chain order.
std::vector<CrossingLink> crossing_links(const Scene& scene) {
  std::vector<CrossingLink> links;
  const auto add = [&](int i, int j, Polyline path) {
    if (i > j) {
      std::swap(i, j);
      std::reverse(path.begin(), path.end());
    }
    links.push_back({static_cast<std::size_t>(i), static_cast<std::size_t>(j), std::move(path)});
  };
  for (const auto& [i, j] : scene.layout->crossing_pairs) {
    const auto a = static_cast<std::size_t>(i);
    const auto b = static_cast<std::size_t>(j);
    if (scene.layout->pair_map[a] == j) {
      continue;  // Placed as a helix: its rung is drawn with the other pairs.
    }
    add(i, j, {{scene.x[a], scene.y[a]}, {scene.x[b], scene.y[b]}});
  }
  for (const RoutedLine& line : scene.layout->crossing_lines) {
    Polyline path;
    for (const Vec2& at : line.points) {
      path.push_back(scene.placed(at.x, at.y));
    }
    if (path.size() >= 2) {
      add(line.i, line.j, std::move(path));
    }
  }
  std::sort(links.begin(), links.end(),
            [](const CrossingLink& a, const CrossingLink& b) { return a.five < b.five; });
  return links;
}

/// Unit vector from @p from to @p to; zero when they coincide.
Vec2 unit(const Vec2& from, const Vec2& to) {
  const double length = std::hypot(to.x - from.x, to.y - from.y);
  return length < 1e-9 ? Vec2{} : Vec2{(to.x - from.x) / length, (to.y - from.y) / length};
}

/// Normal of the backbone at residue @p i (its neighbours give the tangent).
Vec2 backbone_normal(const Scene& scene, std::size_t i) {
  const std::size_t before = i > 0 ? i - 1 : i;
  const std::size_t after = i + 1 < scene.size() ? i + 1 : i;
  const Vec2 tangent = unit({scene.x[before], scene.y[before]}, {scene.x[after], scene.y[after]});
  return {-tangent.y, tangent.x};
}

/**
 * The direction out of the closed loop residue @p i lies in: away from the
 * middle of the loop's residues. Zero on the exterior loop, which has no inside.
 */
Vec2 out_of_loop(const Scene& scene, std::size_t i) {
  const std::vector<int>& pair_map = scene.layout->pair_map;
  const int at = static_cast<int>(i);
  int opener = at - 1;
  while (opener >= 0 && pair_map[static_cast<std::size_t>(opener)] <= at) {
    --opener;
  }
  if (opener < 0) {
    return {};
  }
  const int closer = pair_map[static_cast<std::size_t>(opener)];
  Vec2 sum{};
  int count = 0;
  const auto add = [&](int k) {
    sum.x += scene.x[static_cast<std::size_t>(k)];
    sum.y += scene.y[static_cast<std::size_t>(k)];
    ++count;
  };
  add(opener);
  add(closer);
  for (int k = opener + 1; k < closer; ++k) {
    add(k);
    // A helix leaving the loop adds its two nearest residues and is stepped over.
    const int partner = pair_map[static_cast<std::size_t>(k)];
    if (partner > k && partner < closer) {
      add(partner);
      k = partner;
    }
  }
  return unit({sum.x / count, sum.y / count}, {scene.x[i], scene.y[i]});
}

/**
 * The line beside the residues @p first .. @p last of a pseudoknot run, on
 * the side @p toward points to from the residue @p anchor.
 */
Polyline run_line(const Scene& scene, std::size_t first, std::size_t last, std::size_t anchor,
                  const Vec2& toward) {
  const Vec2 at_anchor = backbone_normal(scene, anchor);
  const double side = at_anchor.x * toward.x + at_anchor.y * toward.y < 0 ? -1.0 : 1.0;
  const double offset = side * radius_px * run_line_radii;
  Polyline line;
  for (std::size_t i = first; i <= last; ++i) {
    const Vec2 normal = backbone_normal(scene, i);
    line.push_back({scene.x[i] + normal.x * offset, scene.y[i] + normal.y * offset});
  }
  // The line covers its end residues whole: a radius past each center, along the backbone.
  const auto extended = [&](std::size_t i, double along) {
    const Vec2 normal = backbone_normal(scene, i);
    return Vec2{scene.x[i] + normal.x * offset + normal.y * along,
                scene.y[i] + normal.y * offset - normal.x * along};
  };
  line.insert(line.begin(), extended(first, -radius_px));
  line.push_back(extended(last, radius_px));
  return line;
}

/**
 * The pair of the stack `links[start, end)` whose path joins the two runs:
 * the routed one nearest the middle, since a routed path goes around the
 * drawing, or the middle pair when none was routed.
 */
std::size_t joining_link(const std::vector<CrossingLink>& links, std::size_t start,
                         std::size_t end) {
  const std::size_t middle = start + (end - start) / 2;
  std::size_t best = middle;
  std::size_t best_gap = end;
  for (std::size_t k = start; k < end; ++k) {
    const std::size_t gap = k > middle ? k - middle : middle - k;
    if (links[k].path.size() > 2 && gap < best_gap) {
      best = k;
      best_gap = gap;
    }
  }
  return best;
}

/// The point halfway along @p line.
Vec2 midpoint(const Polyline& line) {
  double length = 0.0;
  for (std::size_t k = 0; k + 1 < line.size(); ++k) {
    length += std::hypot(line[k + 1].x - line[k].x, line[k + 1].y - line[k].y);
  }
  double left = length / 2;
  for (std::size_t k = 0; k + 1 < line.size(); ++k) {
    const double piece = std::hypot(line[k + 1].x - line[k].x, line[k + 1].y - line[k].y);
    if (piece >= left && piece > 1e-9) {
      const double t = left / piece;
      return {line[k].x + (line[k + 1].x - line[k].x) * t,
              line[k].y + (line[k + 1].y - line[k].y) * t};
    }
    left -= piece;
  }
  return line.back();
}

/// Unit vector from the residue of `first..last` nearest @p at to @p at: straight out from a run to
/// its line.
Vec2 outward(const Scene& scene, std::size_t first, std::size_t last, const Vec2& at) {
  std::size_t nearest = first;
  for (std::size_t i = first; i <= last; ++i) {
    if (std::hypot(scene.x[i] - at.x, scene.y[i] - at.y) <
        std::hypot(scene.x[nearest] - at.x, scene.y[nearest] - at.y)) {
      nearest = i;
    }
  }
  return unit({scene.x[nearest], scene.y[nearest]}, at);
}

/**
 * Move the end @p end of @p path to @p target, a point on a run line that
 * @p out points straight away from. The vertex @p next shifts sideways with
 * it, so a routed line's first piece keeps its direction; one leaving more
 * than 45 degrees off @p out first steps straight out, so it never runs along
 * the run line.
 */
void attach(Polyline& path, std::size_t end, std::size_t next, const Vec2& target,
            const Vec2& out) {
  if (path.size() == 2) {
    path[end] = target;
    return;
  }
  const Vec2 along = unit(path[end], path[next]);
  const double length = std::hypot(path[next].x - path[end].x, path[next].y - path[end].y);
  const auto shifted = [&](const Vec2& start) {
    const Vec2 delta{start.x - path[end].x, start.y - path[end].y};
    return delta.x * along.x + delta.y * along.y;
  };
  const double step = radius_px * run_line_radii;
  Vec2 start{target.x + out.x * step, target.y + out.y * step};
  // The step needs a first piece long enough to take it.
  const bool steps_out =
      along.x * out.x + along.y * out.y < std::cos(pi / 4) && shifted(start) < length;
  if (!steps_out) {
    start = target;
  }
  const double forward = shifted(start);
  path[next] = {path[next].x + start.x - path[end].x - along.x * forward,
                path[next].y + start.y - path[end].y - along.y * forward};
  path[end] = start;
  if (steps_out) {
    path.insert(end == 0 ? path.begin() : path.end(), target);
  }
}

/// How many squares away two points can be and still be joined or too close (the widest of
/// `link_radii` and half a square, rounded up): a line no longer than that is checked against
/// these squares only.
constexpr int reach = 3;

/// The places a line may turn at, and which of them each square holds. The first two are left
/// for the ends of the line.
struct Turns {
  std::vector<Vec2> stops;
  std::vector<std::vector<std::size_t>> at;
};

/// A drawing cut into squares one radius wide, with the nucleotides in each: what lies near a
/// point is found without a search.
struct Squares {
  const Scene* scene;
  double left = 0.0;
  double top = 0.0;
  int columns = 0;
  int rows = 0;
  std::vector<std::vector<std::size_t>> held;
  /// The turns by how far a line keeps from the nucleotides: found once for each distance.
  mutable std::map<double, Turns> turns;

  explicit Squares(const Scene& drawn) : scene(&drawn) {
    const auto [min_x, max_x] = std::minmax_element(drawn.x.begin(), drawn.x.end());
    const auto [min_y, max_y] = std::minmax_element(drawn.y.begin(), drawn.y.end());
    // Room around the drawing for a line to go around it.
    const double margin = 2 * reach * radius_px;
    left = *min_x - margin;
    top = *min_y - margin;
    columns = static_cast<int>(std::ceil((*max_x - *min_x + 2 * margin) / radius_px)) + 1;
    rows = static_cast<int>(std::ceil((*max_y - *min_y + 2 * margin) / radius_px)) + 1;
    held.resize(static_cast<std::size_t>(columns) * static_cast<std::size_t>(rows));
    for (std::size_t i = 0; i < drawn.size(); ++i) {
      held[square_of({drawn.x[i], drawn.y[i]})].push_back(i);
    }
  }

  [[nodiscard]] std::size_t square_of(const Vec2& at) const {
    const int row = std::clamp(static_cast<int>(std::floor((at.y - top) / radius_px)), 0, rows - 1);
    const int column =
        std::clamp(static_cast<int>(std::floor((at.x - left) / radius_px)), 0, columns - 1);
    return static_cast<std::size_t>(row) * static_cast<std::size_t>(columns) +
           static_cast<std::size_t>(column);
  }

  /// The squares within `reach` of @p square.
  [[nodiscard]] std::vector<std::size_t> around(std::size_t square) const {
    const int column = static_cast<int>(square % static_cast<std::size_t>(columns));
    const int row = static_cast<int>(square / static_cast<std::size_t>(columns));
    std::vector<std::size_t> near;
    for (int r = std::max(0, row - reach); r <= std::min(rows - 1, row + reach); ++r) {
      for (int c = std::max(0, column - reach); c <= std::min(columns - 1, column + reach); ++c) {
        near.push_back(static_cast<std::size_t>(r) * static_cast<std::size_t>(columns) +
                       static_cast<std::size_t>(c));
      }
    }
    return near;
  }

  /// Whether @p at is @p radius from the center of every nucleotide.
  [[nodiscard]] bool free(const Vec2& at, double radius) const {
    for (const std::size_t square : around(square_of(at))) {
      for (const std::size_t i : held[square]) {
        if (std::hypot(scene->x[i] - at.x, scene->y[i] - at.y) < radius) {
          return false;
        }
      }
    }
    return true;
  }

  /// Whether the piece @p a - @p b keeps @p radius from the center of every nucleotide. One
  /// nearer than that to an end of the piece is only stayed out of, no deeper than that end
  /// already is: a line has to leave where it starts.
  [[nodiscard]] bool clear(const Vec2& a, const Vec2& b, double radius) const {
    const double dx = b.x - a.x;
    const double dy = b.y - a.y;
    const double length2 = dx * dx + dy * dy > 0.0 ? dx * dx + dy * dy : 1.0;
    const int steps = static_cast<int>(std::ceil(std::hypot(dx, dy) / radius_px));
    for (int step = 0; step <= steps; ++step) {
      const double along = steps > 0 ? static_cast<double>(step) / steps : 0.0;
      for (const std::size_t square : around(square_of({a.x + dx * along, a.y + dy * along}))) {
        for (const std::size_t i : held[square]) {
          const double cx = scene->x[i];
          const double cy = scene->y[i];
          const double t = std::clamp(((cx - a.x) * dx + (cy - a.y) * dy) / length2, 0.0, 1.0);
          const double from_end =
              std::min(std::hypot(cx - a.x, cy - a.y), std::hypot(cx - b.x, cy - b.y));
          const double allowed = from_end < radius ? std::min(radius_px, from_end) : radius;
          if (std::hypot(a.x + t * dx - cx, a.y + t * dy - cy) < allowed * (1 - 1e-9)) {
            return false;
          }
        }
      }
    }
    return true;
  }

  /// How many backbone bonds and pairs the piece @p a - @p b crosses.
  [[nodiscard]] int crossed(const Vec2& a, const Vec2& b) const {
    const auto side = [](const Vec2& p, const Vec2& q, const Vec2& r) {
      const double turn = (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x);
      return turn > 0.0 ? 1 : turn < 0.0 ? -1 : 0;
    };
    const std::vector<int>& pair_map = scene->layout->pair_map;
    const int count = static_cast<int>(scene->size());
    std::set<std::pair<int, int>> found;
    const int steps = static_cast<int>(std::ceil(std::hypot(b.x - a.x, b.y - a.y) / radius_px));
    for (int step = 0; step <= steps; ++step) {
      const double along = steps > 0 ? static_cast<double>(step) / steps : 0.0;
      const Vec2 at{a.x + (b.x - a.x) * along, a.y + (b.y - a.y) * along};
      for (const std::size_t square : around(square_of(at))) {
        for (const std::size_t held_i : held[square]) {
          const int i = static_cast<int>(held_i);
          const Vec2 here{scene->x[held_i], scene->y[held_i]};
          // A line from a nucleotide's own center crosses none of its lines.
          for (const int j : {i + 1, i - 1, pair_map[held_i]}) {
            if (j < 0 || j >= count) {
              continue;
            }
            const auto other_at = static_cast<std::size_t>(j);
            const Vec2 other{scene->x[other_at], scene->y[other_at]};
            if (side(a, b, here) * side(a, b, other) < 0 &&
                side(here, other, a) * side(here, other, b) < 0) {
              found.insert({std::min(i, j), std::max(i, j)});
            }
          }
        }
      }
    }
    return static_cast<int>(found.size());
  }
};

/// The places a line keeping @p radius from the nucleotides may turn at.
Turns& turns_of(const Squares& squares, double radius) {
  const auto found = squares.turns.find(radius);
  if (found != squares.turns.end()) {
    return found->second;
  }
  const Scene& scene = *squares.scene;
  Turns& turns = squares.turns[radius];
  turns.stops.assign(2, Vec2{});
  turns.at.resize(squares.held.size());
  const auto add = [&](const Vec2& stop) {
    if (squares.free(stop, radius)) {
      turns.at[squares.square_of(stop)].push_back(turns.stops.size());
      turns.stops.push_back(stop);
    }
  };
  const auto columns = static_cast<std::size_t>(squares.columns);
  for (std::size_t square = 0; square < turns.at.size(); ++square) {
    add({squares.left + (static_cast<double>(square % columns) + 0.5) * radius_px,
         squares.top + (static_cast<double>(square / columns) + 0.5) * radius_px});
  }
  for (std::size_t i = 0; i + 1 < scene.size(); ++i) {
    const Vec2 tangent = unit({scene.x[i], scene.y[i]}, {scene.x[i + 1], scene.y[i + 1]});
    const Vec2 middle{(scene.x[i] + scene.x[i + 1]) / 2, (scene.y[i] + scene.y[i + 1]) / 2};
    // Where two nucleotides touch, the only way between them is straight across the middle of
    // their bond.
    for (const double side : {-radius_px, radius_px}) {
      add({middle.x - tangent.y * side, middle.y + tangent.x * side});
    }
  }
  return turns;
}

/// How many backbone bonds and pairs @p line crosses.
int crossings(const Squares& squares, const Polyline& line) {
  int count = 0;
  for (std::size_t k = 1; k < line.size(); ++k) {
    count += squares.crossed(line[k - 1], line[k]);
  }
  return count;
}

/**
 * A short way from @p a to @p b that keeps @p radius from the nucleotides. It
 * steps between the free square centers and, only when there is no way around,
 * across a backbone bond or a pair; the steps are then pulled into as few
 * straight pieces as keep that far. Empty when there is none.
 */
Polyline detour(const Squares& squares, const Vec2& a, const Vec2& b, double radius) {
  Turns& turns = turns_of(squares, radius);
  std::vector<Vec2>& stops = turns.stops;
  stops[0] = a;
  stops[1] = b;
  std::vector<std::size_t>& ending = turns.at[squares.square_of(b)];
  ending.push_back(1);
  const auto span = [&](std::size_t k, std::size_t m) {
    return std::hypot(stops[k].x - stops[m].x, stops[k].y - stops[m].y);
  };
  // Crossing a bond or a pair costs more than the longest way around, so a line crosses one only
  // when it must.
  const double toll = static_cast<double>(stops.size()) * (reach + 1) * 2 * radius_px;
  const double unreached = std::numeric_limits<double>::infinity();
  std::vector<double> cost(stops.size(), unreached);
  std::vector<std::size_t> from(stops.size(), 0);
  // The stops to go on from, nearest the end first: cost so far + straight line to the end.
  using Open = std::pair<double, std::size_t>;
  std::priority_queue<Open, std::vector<Open>, std::greater<>> open;
  cost[0] = 0.0;
  open.emplace(0.0, 0);
  while (!open.empty()) {
    const auto [reached, stop] = open.top();
    open.pop();
    if (stop == 1) {
      break;
    }
    if (reached > cost[stop] + span(stop, 1)) {
      continue;  // Reached more cheaply since.
    }
    for (const std::size_t square : squares.around(squares.square_of(stops[stop]))) {
      for (const std::size_t next : turns.at[square]) {
        const double through = cost[stop] + span(stop, next);
        if (through >= cost[next] || !squares.clear(stops[stop], stops[next], radius)) {
          continue;
        }
        const double tolled = through + toll * squares.crossed(stops[stop], stops[next]);
        if (tolled >= cost[next]) {
          continue;
        }
        cost[next] = tolled;
        from[next] = stop;
        open.emplace(tolled + span(next, 1), next);
      }
    }
  }
  ending.pop_back();
  if (cost[1] == unreached) {
    return {};
  }
  Polyline steps;
  for (std::size_t k = 1; k != 0; k = from[k]) {
    steps.insert(steps.begin(), stops[k]);
  }
  Polyline way{a};
  for (std::size_t k = 0; k < steps.size();) {
    std::size_t m = k;
    while (m + 1 < steps.size() && squares.clear(way.back(), steps[m + 1], radius) &&
           squares.crossed(way.back(), steps[m + 1]) == 0) {
      ++m;
    }
    way.push_back(steps[m]);
    k = m + 1;
  }
  return way;
}

/// Whether every piece of @p line keeps @p radius from the nucleotides.
bool keeps(const Squares& squares, const Polyline& line, double radius) {
  for (std::size_t k = 1; k < line.size(); ++k) {
    if (!squares.clear(line[k - 1], line[k], radius)) {
      return false;
    }
  }
  return true;
}

/// Where the piece @p p - @p q carried on past @p q meets the piece @p r - @p s carried on past
/// @p s, if it does.
std::optional<Vec2> meet(const Vec2& p, const Vec2& q, const Vec2& r, const Vec2& s) {
  const Vec2 a{q.x - p.x, q.y - p.y};
  const Vec2 b{s.x - r.x, s.y - r.y};
  const double cross = a.x * b.y - a.y * b.x;
  if (std::abs(cross) < 1e-9) {
    return std::nullopt;
  }
  const double t = ((r.x - p.x) * b.y - (r.y - p.y) * b.x) / cross;
  const double u = ((r.x - p.x) * a.y - (r.y - p.y) * a.x) / cross;
  if (t < 1.0 || u < 1.0) {
    return std::nullopt;
  }
  return Vec2{p.x + a.x * t, p.y + a.y * t};
}

double length_of(const Polyline& line) {
  double length = 0.0;
  for (std::size_t k = 1; k < line.size(); ++k) {
    length += std::hypot(line[k].x - line[k - 1].x, line[k].y - line[k - 1].y);
  }
  return length;
}

/**
 * @p line in as few straight pieces as keep @p radius from the nucleotides. A
 * turn is left out where the points either side of it can be joined, and two
 * turns in a row become one where the pieces before and after them meet inside
 * the room around the drawing, the one adding the least length first.
 */
Polyline fewest_turns(const Squares& squares, Polyline line, double radius) {
  const auto inside = [&](const Vec2& at) {
    return at.x >= squares.left && at.y >= squares.top &&
           at.x <= squares.left + squares.columns * radius_px &&
           at.y <= squares.top + squares.rows * radius_px;
  };
  // Whether `pieces` can stand in for `line[from, to]`.
  const auto fits = [&](const Polyline& pieces, std::size_t from, std::size_t to) {
    const Polyline old(line.begin() + static_cast<std::ptrdiff_t>(from),
                       line.begin() + static_cast<std::ptrdiff_t>(to) + 1);
    return keeps(squares, pieces, radius) && crossings(squares, pieces) <= crossings(squares, old);
  };
  for (;;) {
    std::size_t spare = 0;
    for (std::size_t k = 1; k + 1 < line.size() && spare == 0; ++k) {
      if (fits({line[k - 1], line[k + 1]}, k - 1, k + 1)) {
        spare = k;
      }
    }
    if (spare > 0) {
      line.erase(line.begin() + static_cast<std::ptrdiff_t>(spare));
      continue;
    }
    std::size_t first = 0;
    Vec2 corner{};
    double least = std::numeric_limits<double>::infinity();
    for (std::size_t k = 1; k + 2 < line.size(); ++k) {
      const std::optional<Vec2> at = meet(line[k - 1], line[k], line[k + 2], line[k + 1]);
      if (!at || !inside(*at) || !squares.free(*at, radius)) {
        continue;
      }
      const Polyline pieces{line[k - 1], *at, line[k + 2]};
      const double added =
          length_of(pieces) - length_of({line[k - 1], line[k], line[k + 1], line[k + 2]});
      if (added < least && fits(pieces, k - 1, k + 2)) {
        first = k;
        corner = *at;
        least = added;
      }
    }
    if (first == 0) {
      return line;
    }
    line[first] = corner;
    line.erase(line.begin() + static_cast<std::ptrdiff_t>(first) + 1);
  }
}

/**
 * The straight pieces from one end of @p path to the other: @p path if it keeps
 * its distance from the nucleotides and crosses no bond or pair, else the way
 * that does, giving the nucleotides as much room as there is and then turning
 * as few times as it can. With no way around, the one crossing the fewest.
 */
Polyline spaced(const Squares& squares, const Polyline& path) {
  Polyline best = path;
  int fewest = std::numeric_limits<int>::max();
  double room = radius_px;
  for (const double radii : link_radii) {
    const double radius = radii * radius_px;
    const Polyline kept = keeps(squares, path, radius) ? path : Polyline{};
    for (const Polyline& line : {kept, detour(squares, path.front(), path.back(), radius)}) {
      if (!line.empty() && crossings(squares, line) < fewest) {
        best = line;
        fewest = crossings(squares, line);
        room = radius;
      }
    }
    if (fewest == 0) {
      break;
    }
  }
  return fewest_turns(squares, std::move(best), room);
}

/**
 * The line beside the run @p first..@p last: outside its loop, so the line
 * joining it need not cross the loop (a run on the exterior takes the side
 * @p toward). Where that line would pass through other nucleotides and the one
 * on the other side would not, it takes the other side.
 */
Polyline beside_run(const Squares& squares, std::size_t first, std::size_t last, std::size_t anchor,
                    const Vec2& toward) {
  const Scene& scene = *squares.scene;
  Vec2 out = out_of_loop(scene, anchor);
  if (out.x == 0.0 && out.y == 0.0) {
    out = toward;
  }
  Polyline outside = run_line(scene, first, last, anchor, out);
  if (keeps(squares, outside, radius_px)) {
    return outside;
  }
  Polyline inside = run_line(scene, first, last, anchor, {-out.x, -out.y});
  return keeps(squares, inside, radius_px) ? inside : outside;
}

/// What is drawn for the pseudoknot pairs: solid lines beside runs, dashed lines between.
struct CrossingMarks {
  std::vector<Polyline> runs;
  std::vector<Polyline> links;
};

/**
 * Pairs that stack are drawn as one, the way Rfam marks a pseudoknot: a line
 * beside each run of residues and a single line joining the middles of the
 * two, along the path of the stack's middle pair. A lone pair keeps its own line.
 */
CrossingMarks crossing_marks(const Scene& scene) {
  const std::vector<CrossingLink> links = crossing_links(scene);
  CrossingMarks marks;
  if (links.empty()) {
    return marks;
  }
  const Squares squares(scene);
  for (std::size_t start = 0; start < links.size();) {
    std::size_t end = start + 1;
    while (end < links.size() && links[end].five == links[end - 1].five + 1 &&
           links[end].three + 1 == links[end - 1].three) {
      ++end;
    }
    const CrossingLink& middle = links[joining_link(links, start, end)];
    Polyline path = middle.path;
    if (end - start > 1) {
      const Vec2 leaves = unit(path.front(), path[1]);
      const Vec2 arrives = unit(path.back(), path[path.size() - 2]);
      marks.runs.push_back(
          beside_run(squares, links[start].five, links[end - 1].five, middle.five, leaves));
      marks.runs.push_back(
          beside_run(squares, links[end - 1].three, links[start].three, middle.three, arrives));
      // The joining line runs from the middle of one run line to the middle of the other.
      const Vec2 from = midpoint(marks.runs[marks.runs.size() - 2]);
      const Vec2 to = midpoint(marks.runs.back());
      attach(path, path.size() - 1, path.size() - 2, to,
             outward(scene, links[end - 1].three, links[start].three, to));
      attach(path, 0, 1, from, outward(scene, links[start].five, links[end - 1].five, from));
    }
    marks.links.push_back(spaced(squares, path));
    start = end;
  }
  return marks;
}

/// SVG path through @p line, its corners rounded by up to @p radius.
std::string rounded_path(const Polyline& line, double radius) {
  std::string path = "M" + point(line.front().x, line.front().y);
  for (std::size_t k = 1; k + 1 < line.size(); ++k) {
    const Vec2& corner = line[k];
    const double before = std::hypot(corner.x - line[k - 1].x, corner.y - line[k - 1].y);
    const double after = std::hypot(line[k + 1].x - corner.x, line[k + 1].y - corner.y);
    const double cut = std::min({radius, before / 2, after / 2});
    const Vec2 in = unit(corner, line[k - 1]);
    const Vec2 out = unit(corner, line[k + 1]);
    path += "L" + point(corner.x + in.x * cut, corner.y + in.y * cut) + "Q" +
            point(corner.x, corner.y) + " " + point(corner.x + out.x * cut, corner.y + out.y * cut);
  }
  return path + "L" + point(line.back().x, line.back().y);
}

void draw_crossing_marks(Svg& svg, const Scene& scene, const CrossingMarks& marks) {
  const std::string color = themed(crossing_color, scene.options->dark);
  const double unit_px = std::max(scene.scale, 0.4);
  std::string runs;
  for (const Polyline& line : marks.runs) {
    runs += rounded_path(line, radius_px);
  }
  svg.stroke(runs, color, std::max(0.8, 2 * scene.scale));
  std::string links;
  for (const Polyline& line : marks.links) {
    links += rounded_path(line, radius_px);
  }
  svg.stroke(links, color, std::max(0.8, 2 * scene.scale),
             num(5 * unit_px) + " " + num(4 * unit_px));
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

/// A red ring around every nucleotide in an overlap, as the editor draws: a
/// figure of a flagged layout never looks clean.
void draw_overlap_rings(Svg& svg, const Scene& scene) {
  std::set<int> overlapping;
  for (const overlap::Witness& witness : scene.layout->witnesses) {
    for (const overlap::PrimId& id : {witness.id_a, witness.id_b}) {
      const std::vector<int> touched = nucleotides_of(id, scene.layout->pair_map);
      overlapping.insert(touched.begin(), touched.end());
    }
  }
  const double width = std::max(1.5, 0.16 * radius_px);
  const std::string paint = "fill=\"none\" stroke=\"" + themed(overlap_color, scene.options->dark) +
                            "\" stroke-width=\"" + num(width) + "\"";
  for (const int i : overlapping) {
    const auto at = static_cast<std::size_t>(i);
    svg.circle(scene.x[at], scene.y[at], radius_px + width, paint);
  }
}

void draw_nucleotides(Svg& svg, const Scene& scene, const std::vector<std::string>& fills) {
  const bool dark = scene.options->dark;
  const NucleotideStyle style = drawn_style(scene);
  // Rings and letters hide the lines beneath them: behind each, the background, or a hole
  // where the picture has none.
  const double ring = style == NucleotideStyle::rings ? std::max(1.0, 0.24 * radius_px) : 0.0;
  for (std::size_t i = 0; style != NucleotideStyle::disks && i < scene.size(); ++i) {
    svg.hide(scene.x[i], scene.y[i], radius_px - ring / 2, scene.options->background);
  }
  for (std::size_t i = 0; i < scene.size(); ++i) {
    if (style == NucleotideStyle::disks) {
      // The rim lies wholly on the disk: half of it on the page reads as a blur around the disk.
      const double rim = std::max(0.5, scene.scale);
      svg.circle(scene.x[i], scene.y[i], radius_px - rim / 2,
                 "fill=\"" + fills[i] + "\" stroke=\"" +
                     mixed(channels_of(fills[i]), 0, disk_edge_shade[dark ? 0 : 1]) +
                     "\" stroke-width=\"" + num(rim) + "\"");
    } else if (ring > 0) {
      svg.circle(scene.x[i], scene.y[i], radius_px - ring / 2,
                 "fill=\"none\" stroke=\"" + fills[i] + "\" stroke-width=\"" + num(ring) + "\"");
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
};

/// What a label keeps clear of.
struct LabelField {
  const std::vector<double>& x;  ///< Nucleotide centers.
  const std::vector<double>& y;
  double node_r;
  const std::vector<Vec2>&
      labels;  ///< Labels already placed, by their centers; each counts as a disk.
  const std::vector<Line>& lines;  ///< Every line drawn: backbone, pairs, pseudoknot marks.
};

/// The box around what is drawn, grown point by point.
struct Box {
  double min_x = std::numeric_limits<double>::infinity();
  double min_y = std::numeric_limits<double>::infinity();
  double max_x = -std::numeric_limits<double>::infinity();
  double max_y = -std::numeric_limits<double>::infinity();

  void add(const Vec2& at, double half_width = 0.0, double half_height = 0.0) {
    min_x = std::min(min_x, at.x - half_width);
    min_y = std::min(min_y, at.y - half_height);
    max_x = std::max(max_x, at.x + half_width);
    max_y = std::max(max_y, at.y + half_height);
  }
  /// A label @p characters long centered on @p at.
  void add_label(const Vec2& at, std::size_t characters) {
    add(at, radius_px * label_half_character * static_cast<double>(characters),
        radius_px * label_half_height);
  }
};

/// Where a label goes, and whether it is clear of everything there.
struct LabelSpot {
  Vec2 at;
  bool clear;
};

double distance_to(const Line& line, double px, double py) {
  const double dx = line.second.x - line.first.x;
  const double dy = line.second.y - line.first.y;
  const double length_sq = dx * dx + dy * dy;
  const double along =
      length_sq < 1e-18
          ? 0.0
          : std::clamp(((px - line.first.x) * dx + (py - line.first.y) * dy) / length_sq, 0.0, 1.0);
  return std::hypot(px - line.first.x - dx * along, py - line.first.y - dy * along);
}

/**
 * Where the label of nucleotide @p i, @p characters long, goes. It sits in the
 * direction @p prefer, at the nearest gap from the disk, whenever its box is
 * clear there of the other disks, the placed labels and the lines. Only when
 * something is in the way does it turn, a sixteenth of a circle at a time to
 * either side, or move out a gap: first among the directions on the side
 * @p prefer points to, then among the rest. When every spot touches
 * something, the one touching least.
 */
LabelSpot clearest_spot(const LabelField& field, std::size_t i, std::size_t characters,
                        const Vec2& prefer) {
  const double r = field.node_r;
  const double half_width = r * label_half_character * static_cast<double>(characters);
  const double half_height = r * label_half_height;
  const double reach = r * (4 + label_gaps.back()) + 2 * half_width;
  const double cx = field.x[i];
  const double cy = field.y[i];
  // Only what is this close to the nucleotide can touch its label.
  std::vector<Vec2> disks;
  for (std::size_t j = 0; j < field.x.size(); ++j) {
    if (j != i && std::abs(field.x[j] - cx) < reach && std::abs(field.y[j] - cy) < reach) {
      disks.push_back({field.x[j], field.y[j]});
    }
  }
  for (const Vec2& placed : field.labels) {
    if (std::abs(placed.x - cx) < reach && std::abs(placed.y - cy) < reach) {
      disks.push_back(placed);
    }
  }
  std::vector<const Line*> lines;
  for (const Line& line : field.lines) {
    if (std::min(line.first.x, line.second.x) < cx + reach &&
        std::max(line.first.x, line.second.x) > cx - reach &&
        std::min(line.first.y, line.second.y) < cy + reach &&
        std::max(line.first.y, line.second.y) > cy - reach) {
      lines.push_back(&line);
    }
  }
  LabelSpot fallback{{cx + prefer.x * r * 2, cy + prefer.y * r * 2}, false};
  double clearest = -std::numeric_limits<double>::infinity();
  const double preferred = std::atan2(prefer.y, prefer.x);
  // Turns of less than a quarter circle keep the label on the side asked for;
  // they are tried at every gap first.
  const std::array<std::pair<int, int>, 2> tiers = {
      {{0, label_outward_turns}, {label_outward_turns + 1, label_directions / 2}}};
  for (const auto& [from, to] : tiers) {
    for (const double gap : label_gaps) {
      for (int turn = from; turn <= to; ++turn) {
        const int sides = turn == 0 || turn == label_directions / 2 ? 1 : 2;
        for (int side = 0; side < sides; ++side) {
          const double angle = preferred + (side == 0 ? 1 : -1) * turn * 2 * pi / label_directions;
          const double dx = std::cos(angle);
          const double dy = std::sin(angle);
          const double out = r * (1 + gap) + half_width * std::abs(dx) + half_height * std::abs(dy);
          const Vec2 at{cx + dx * out, cy + dy * out};
          double room = std::numeric_limits<double>::infinity();
          for (const Vec2& disk : disks) {
            room = std::min(room, std::hypot(std::max(std::abs(disk.x - at.x) - half_width, 0.0),
                                             std::max(std::abs(disk.y - at.y) - half_height, 0.0)) -
                                      r);
          }
          for (const Line* line : lines) {
            // Along the label's midline, no further apart than the label is tall: a line cannot
            // cross between two of them unseen.
            const int samples = static_cast<int>(std::ceil(2 * half_width / half_height));
            for (int k = 0; k <= samples; ++k) {
              room = std::min(
                  room, distance_to(*line, at.x - half_width + 2 * half_width * k / samples, at.y) -
                            half_height - r * label_line_half);
            }
          }
          if (room >= r * label_clear) {
            return {at, true};
          }
          if (room > clearest) {
            clearest = room;
            fallback.at = at;
          }
        }
      }
    }
  }
  return fallback;
}

/// Every line drawn, for labels to keep off: pseudoknot marks, backbone, pairs.
std::vector<Line> lines_of(const Scene& scene, const CrossingMarks& marks) {
  std::vector<Line> lines;
  const std::vector<int>& pair_map = scene.layout->pair_map;
  for (std::size_t i = 0; i < scene.size(); ++i) {
    if (i + 1 < scene.size() && !scene.has_break_after(i)) {
      lines.emplace_back(Vec2{scene.x[i], scene.y[i]}, Vec2{scene.x[i + 1], scene.y[i + 1]});
    }
    if (pair_map[i] > static_cast<int>(i)) {
      const auto j = static_cast<std::size_t>(pair_map[i]);
      lines.emplace_back(Vec2{scene.x[i], scene.y[i]}, Vec2{scene.x[j], scene.y[j]});
    }
  }
  for (const std::vector<Polyline>* group : {&marks.runs, &marks.links}) {
    for (const Polyline& line : *group) {
      for (std::size_t k = 0; k + 1 < line.size(); ++k) {
        lines.emplace_back(line[k], line[k + 1]);
      }
    }
  }
  return lines;
}

/**
 * 5' and 3' beside the ends of every strand. Each points away from its strand
 * unless a nucleotide, a pseudoknot line or another end label is in the way.
 */
std::vector<EndLabel> strand_end_labels(const Scene& scene, const std::vector<Line>& lines) {
  const std::size_t count = scene.size();
  std::vector<EndLabel> labels;
  std::vector<Vec2> placed;
  const LabelField field{scene.x, scene.y, radius_px, placed, lines};
  const auto label = [&](std::size_t at, std::size_t toward, const char* text) {
    const Vec2 away = unit({scene.x[toward], scene.y[toward]}, {scene.x[at], scene.y[at]});
    // The prime is three bytes of one character.
    const Vec2 spot = clearest_spot(field, at, 2, away).at;
    labels.push_back({spot, text});
    placed.push_back(spot);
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
  return labels;
}

void draw_strand_ends(Svg& svg, const std::vector<EndLabel>& ends, bool dark) {
  const std::string style =
      font(sans_family, std::max(10.0, radius_px * 1.05), 600, themed(ink_color, dark));
  for (const EndLabel& end : ends) {
    svg.text(end.at.x, end.at.y, end.text, style);
  }
}

/// Position numbers, each clear of the strand end labels @p ends and of @p lines; @p ink grows to
/// hold them.
void draw_numbers(Svg& svg, const Scene& scene, const std::vector<EndLabel>& ends,
                  const std::vector<Line>& lines, Box& ink) {
  const FigureOptions& options = *scene.options;
  if (options.number_every == 0) {
    return;
  }
  Numbering numbering{options.number_every > 0 ? options.number_every : interval_for(scene.size()),
                      options.number_start,
                      {},
                      lines,
                      scene.layout->pair_map,
                      options.strand_ends};
  for (const EndLabel& end : ends) {
    numbering.avoid.push_back(end.at);
  }
  const std::string style =
      font(mono_family, std::max(9.0, radius_px * 0.95), 400, themed(faint_color, options.dark));
  for (const NumberLabel& label : number_labels({scene.x, scene.y}, radius_px, numbering)) {
    const std::string text = std::to_string(label.index + options.number_start);
    svg.text(label.x, label.y, text, style);
    ink.add_label({label.x, label.y}, text.size());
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

namespace {

/**
 * The outside of the drawing at nucleotide @p i, as a unit vector: away from
 * its partner when it is paired, away from the inside of the bend its strand
 * makes when it is not, and where the strand runs straight, the side of it
 * that faces away from the middle of the drawing @p center.
 */
Vec2 outside(const Coords& coords, double node_r, const Numbering& numbering, std::size_t i,
             const Vec2& center) {
  const std::vector<double>& x = coords.x;
  const std::vector<double>& y = coords.y;
  const auto direction = [&](double dx, double dy, Vec2& out) {
    const double length = std::hypot(dx, dy);
    if (length <= 1e-6 * node_r) {
      return false;
    }
    out = {dx / length, dy / length};
    return true;
  };
  const auto ends_strand = [&](std::size_t at) {
    return std::find(numbering.strand_ends.begin(), numbering.strand_ends.end(),
                     static_cast<int>(at)) != numbering.strand_ends.end();
  };
  const std::size_t before = i > 0 && !ends_strand(i - 1) ? i - 1 : i;
  const std::size_t after = i + 1 < x.size() && !ends_strand(i) ? i + 1 : i;
  Vec2 away{0.0, -1.0};
  direction(x[i] - center.x, y[i] - center.y, away);
  Vec2 out;
  Vec2 along;
  const bool runs = direction(x[after] - x[before], y[after] - y[before], along);
  const int partner = i < numbering.pair_map.size() ? numbering.pair_map[i] : -1;
  const auto j = static_cast<std::size_t>(std::max(partner, 0));
  // A partner along the strand itself (an arc plot's line) has no side to be away from.
  const bool across =
      partner >= 0 &&
      (!runs || std::abs(along.x * (y[j] - y[i]) - along.y * (x[j] - x[i])) > 1e-3 * node_r);
  if (across) {
    if (direction(x[i] - x[j], y[i] - y[j], out)) {
      return out;
    }
  } else if (before != i && after != i) {
    const double bend_x = x[i] - (x[before] + x[after]) / 2;
    const double bend_y = y[i] - (y[before] + y[after]) / 2;
    // A bend of under a thousandth of a radius is a straight run.
    if (std::hypot(bend_x, bend_y) > 1e-3 * node_r && direction(bend_x, bend_y, out)) {
      return out;
    }
  }
  if (runs) {
    return -along.y * away.x + along.x * away.y >= 0 ? Vec2{-along.y, along.x}
                                                     : Vec2{along.y, -along.x};
  }
  return away;
}

}  // namespace

std::vector<NumberLabel> number_labels(const Coords& coords, double node_r,
                                       const Numbering& numbering) {
  const int start = numbering.start;
  const std::vector<double>& x = coords.x;
  const std::vector<double>& y = coords.y;
  const std::size_t count = x.size();
  if (count == 0) {
    return {};
  }
  Vec2 center{0.0, 0.0};
  for (std::size_t i = 0; i < count; ++i) {
    center.x += x[i] / static_cast<double>(count);
    center.y += y[i] / static_cast<double>(count);
  }
  const int step = std::max(1, numbering.interval);
  std::vector<Vec2> placed = numbering.avoid;
  const LabelField field{x, y, node_r, placed, numbering.lines};
  std::vector<NumberLabel> labels;
  for (std::size_t i = 0; i < count; ++i) {
    if ((static_cast<int>(i) + start) % step != 0) {
      continue;
    }
    const std::size_t digits = std::to_string(static_cast<int>(i) + start).size();
    const LabelSpot spot =
        clearest_spot(field, i, digits, outside(coords, node_r, numbering, i, center));
    if (!spot.clear) {
      continue;
    }
    labels.push_back({static_cast<int>(i), spot.at.x, spot.at.y});
    placed.push_back(spot.at);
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
  // Disks, and an arc plot's arches above them (the top of the placed area).
  Box ink;
  for (std::size_t i = 0; i < count; ++i) {
    ink.add({scene.x[i], scene.y[i]}, radius_px, radius_px);
  }
  if (arches && count > 0) {
    ink.add({scene.x[0], margin_px});
  }
  if (count == 0) {
    ink.add({0.0, 0.0});
  }

  Svg svg;
  std::vector<std::string> fills = fills_of(scene);
  if (drawn_style(scene) != NucleotideStyle::disks) {
    // Without a disk behind it, a color has to show against the canvas itself.
    for (std::string& fill : fills) {
      fill = legible(fill, options.dark);
    }
  }
  const bool trace = options.style == NucleotideStyle::trace;
  if (count > 0) {
    if (!trace) {
      draw_backbone(svg, scene);
    }
    arches ? draw_pair_arches(svg, scene) : draw_pair_rungs(svg, scene);
    const CrossingMarks marks = crossing_marks(scene);
    draw_crossing_marks(svg, scene, marks);
    for (const std::vector<Polyline>* group : {&marks.runs, &marks.links}) {
      for (const Polyline& line : *group) {
        for (const Vec2& at : line) {
          ink.add(at);
        }
      }
    }
    if (trace) {
      draw_trace(svg, scene, fills);
    } else {
      draw_nucleotides(svg, scene, fills);
    }
    draw_overlap_rings(svg, scene);
    if (!trace) {
      draw_letters(svg, scene, fills);
    }
    const std::vector<Line> lines = lines_of(scene, marks);
    const std::vector<EndLabel> ends = strand_end_labels(scene, lines);
    draw_numbers(svg, scene, ends, lines, ink);
    draw_strand_ends(svg, ends, options.dark);
    for (const EndLabel& end : ends) {
      ink.add_label(end.at, 2);
    }
  }

  // The picture is what is drawn plus the same margin on every side.
  const double left = std::floor(ink.min_x - margin_px);
  const double top = std::floor(ink.min_y - margin_px);
  const int width = static_cast<int>(std::ceil(ink.max_x + margin_px - left));
  const int height = static_cast<int>(std::ceil(ink.max_y + margin_px - top));
  const std::string size =
      "width=\"" + std::to_string(width) + "\" height=\"" + std::to_string(height) + "\"";
  const std::string corner =
      std::to_string(static_cast<int>(left)) + " " + std::to_string(static_cast<int>(top));
  std::string out = "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"" + corner + " " +
                    std::to_string(width) + " " + std::to_string(height) + "\" " + size + ">\n";
  if (!options.background.empty()) {
    out += "<rect x=\"" + std::to_string(static_cast<int>(left)) + "\" y=\"" +
           std::to_string(static_cast<int>(top)) + "\" " + size + " fill=\"" + options.background +
           "\"/>\n";
  }
  return out + svg.elements() + "</svg>\n";
}

}  // namespace rna_layout::render
