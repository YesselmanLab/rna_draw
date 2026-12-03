// ctest: `rna_layout::render` (`render_svg.hpp`) and `io::split_strands`.
// Plain `main()` returning failures, matching `structure_io_test.cpp`.

#include "rna_layout/render_svg.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rna_layout/structure_io.hpp"

using namespace rna_layout;          // NOLINT(google-build-using-namespace)
using namespace rna_layout::render;  // NOLINT(google-build-using-namespace)

namespace {

int g_failures = 0;

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

std::size_t count_of(const std::string& text, const std::string& part) {
  std::size_t count = 0;
  for (std::size_t at = text.find(part); at != std::string::npos; at = text.find(part, at + 1)) {
    ++count;
  }
  return count;
}

template <typename Call>
bool throws_invalid_argument(Call&& call) {
  try {
    call();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

const std::string hairpin = "((((....))))..";
const std::string hairpin_sequence = "GGCAGAAAUGCCAA";

void test_elements() {
  //                                   0123456789012345678901
  const std::string structure = "..((..((...))..((...))..))";
  const std::vector<Element> elements = structure_elements(io::strict_pair_map(structure));
  expect_true(elements[0] == Element::exterior, "an unenclosed nucleotide is exterior");
  expect_true(elements[2] == Element::helix, "a paired nucleotide is helix");
  expect_true(elements[4] == Element::multiloop, "a loop with two helices off it is a multiloop");
  expect_true(elements[9] == Element::hairpin_loop, "a loop with no helix off it is a hairpin");
  const std::vector<Element> bulge = structure_elements(io::strict_pair_map("((.((...))))"));
  expect_true(bulge[2] == Element::internal_loop, "a loop with one helix off it is internal");
}

void test_number_labels() {
  const LayoutResult layout = layout_guaranteed(std::string(40, '.'));
  const std::vector<NumberLabel> labels =
      number_labels(layout.coords, layout.node_r, {10, 1, {}, {}});
  expect_true(labels.size() == 4, "every tenth of 40 positions is labelled");
  expect_true(labels.front().index == 9, "labels go by number, not index");
  bool clear = true;
  for (const NumberLabel& label : labels) {
    for (std::size_t i = 0; i < layout.coords.x.size(); ++i) {
      const double gap = std::hypot(label.x - layout.coords.x[i], label.y - layout.coords.y[i]);
      clear = clear && gap > layout.node_r;
    }
  }
  expect_true(clear, "no label sits on a nucleotide");
}

void test_figure() {
  const LayoutResult layout = layout_guaranteed(hairpin);
  const std::string svg = render_svg(layout, hairpin_sequence);
  expect_true(svg.rfind("<svg xmlns", 0) == 0 && svg.find("</svg>") != std::string::npos,
              "the figure is one SVG document");
  expect_true(count_of(svg, "<circle") == hairpin.size(), "one disk per nucleotide");
  expect_true(svg.find("#2d8fe6") != std::string::npos, "an A takes the base color");
  expect_true(svg.find(">5\xE2\x80\xB2<") != std::string::npos &&
                  svg.find(">3\xE2\x80\xB2<") != std::string::npos,
              "both ends are labelled");
  expect_true(svg.find(">10<") != std::string::npos, "position 10 is numbered");
  expect_true(svg.find("<rect") == std::string::npos, "the background is transparent by default");

  FigureOptions options;
  options.background = "#ffffff";
  options.number_every = 0;
  options.style = NucleotideStyle::trace;
  const std::string trace = render_svg(layout, "", options);
  expect_true(trace.find("<rect") != std::string::npos, "a background is drawn when asked for");
  expect_true(count_of(trace, "<circle") == 0 && trace.find(">10<") == std::string::npos,
              "the trace style draws no disks, and numbers can be turned off");
}

void test_overlap_halos() {
  LayoutResult layout = layout_guaranteed(hairpin);
  const std::string halo = "fill=\"#d1383d\" opacity=\"0.25\"";
  expect_true(count_of(render_svg(layout, hairpin_sequence), halo) == 0,
              "a clean layout has no halo");
  // Nucleotide 2 on the backbone segment 5-6, and pair 0-11 on nucleotide 2 again.
  layout.witnesses.push_back(
      {overlap::OverlapKind::disk_capsule, {overlap::PrimKind::nt, 2}, {overlap::PrimKind::bb, 5}});
  layout.witnesses.push_back({overlap::OverlapKind::disk_capsule,
                              {overlap::PrimKind::pair, 0},
                              {overlap::PrimKind::nt, 2}});
  expect_true(count_of(render_svg(layout, hairpin_sequence), halo) == 5,
              "one halo per nucleotide in an overlap: 0, 2, 5, 6 and 11");
}

void test_data_colors() {
  const LayoutResult layout = layout_guaranteed(hairpin);
  FigureOptions options;
  options.color = ColorMode::data;
  options.values.assign(hairpin.size(), 0.0);
  options.values[4] = 1.0;
  options.values[5] = std::nan("");
  const std::string svg = render_svg(layout, hairpin_sequence, options);
  expect_true(count_of(svg, "fill=\"#a8102c\"") == 1,
              "the greatest value takes the top of the ramp");
  expect_true(count_of(svg, "fill=\"#b4bcb8\"") == 1, "a missing value takes the no-data color");
  options.values.pop_back();
  expect_true(throws_invalid_argument([&] { (void)render_svg(layout, hairpin_sequence, options); }),
              "values of the wrong length are refused");
  expect_true(throws_invalid_argument([&] { (void)render_svg(layout, "GG"); }),
              "a sequence of the wrong length is refused");
}

void test_strands() {
  const io::Strands strands = io::split_strands("((((+))))", "GGCC&GGCC");
  expect_true(strands.structure == "(((())))" && strands.sequence == "GGCCGGCC",
              "separators are not nucleotides");
  expect_true(strands.strand_ends == std::vector<int>{3}, "the first strand ends before the +");
  expect_true(io::split_strands("(((...)))").strand_ends.empty(), "one strand has no ends");
  expect_true(throws_invalid_argument([] { (void)io::split_strands("+(())"); }) &&
                  throws_invalid_argument([] { (void)io::split_strands("(())+"); }) &&
                  throws_invalid_argument([] { (void)io::split_strands("((++))"); }),
              "an empty strand is refused");
  expect_true(throws_invalid_argument([] { (void)io::split_strands("((+))", "G+GCC"); }),
              "a sequence split elsewhere is refused");

  const LayoutResult layout = layout_guaranteed(strands.structure);
  FigureOptions options;
  options.color = ColorMode::strand;
  options.strand_ends = strands.strand_ends;
  const std::string svg = render_svg(layout, strands.sequence, options);
  expect_true(count_of(svg, ">5\xE2\x80\xB2<") == 2 && count_of(svg, ">3\xE2\x80\xB2<") == 2,
              "each strand has its own end labels");
  expect_true(count_of(svg, "fill=\"#0072b2\"") == 4 && count_of(svg, "fill=\"#d98c00\"") == 4,
              "each strand has its own color");
  const std::string joined = render_svg(layout, strands.sequence);
  const auto moves = [](const std::string& text) {
    const std::size_t from = text.find("<path d=\"") + 9;
    const std::string backbone = text.substr(from, text.find('"', from) - from);
    return std::count(backbone.begin(), backbone.end(), 'M');
  };
  expect_true(moves(joined) == 1 && moves(svg) == 2, "the backbone stops at a strand break");
  options.strand_ends = {7};
  expect_true(throws_invalid_argument([&] { (void)render_svg(layout, "", options); }),
              "a strand cannot end on the last nucleotide");
}

}  // namespace

int main() {
  test_elements();
  test_number_labels();
  test_figure();
  test_overlap_halos();
  test_data_colors();
  test_strands();
  if (g_failures == 0) {
    std::cout << "render_svg_test: all checks passed\n";
  }
  return g_failures == 0 ? 0 : 1;
}
