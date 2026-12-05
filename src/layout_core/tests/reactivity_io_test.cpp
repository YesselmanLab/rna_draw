// ctest: `rna_layout::io` (`reactivity_io.hpp`), the reactivity table reader.
// The web suite also runs it against the frozen Python results
// (`web/src/io/format_fixtures.json`); this covers each rule and each error
// message. Plain `main()` returning failures, matching `structure_io_test.cpp`.

#include "rna_layout/reactivity_io.hpp"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace rna_layout::io;  // NOLINT(google-build-using-namespace)

namespace {

int g_failures = 0;
const double missing = std::numeric_limits<double>::quiet_NaN();

void expect_true(bool condition, const char* what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

void expect_text(const std::string& got, const std::string& want) {
  if (got != want) {
    std::cerr << "FAIL expected: " << want << "\n          got: " << got << "\n";
    ++g_failures;
  }
}

/// The message @p call throws, or "" when it does not throw.
template <typename Call>
std::string error_of(Call&& call) {
  try {
    call();
  } catch (const std::invalid_argument& error) {
    return error.what();
  }
  return "";
}

std::string parse_error(const std::string& text, const ColumnSpec& spec = {}) {
  return error_of([&] { (void)parse_reactivity(text, spec); });
}

/// A structure to fit a file to; an empty sequence is none.
struct Structure {
  int length;
  std::string sequence;
};

std::string align_error(const std::string& text, const Structure& structure,
                        const ColumnSpec& spec = {}) {
  return error_of([&] {
    (void)align_to_structure(parse_reactivity(text, spec), structure.length, structure.sequence);
  });
}

Alignment aligned(const std::string& text, const Structure& structure,
                  const ColumnSpec& spec = {}) {
  return align_to_structure(parse_reactivity(text, spec), structure.length, structure.sequence);
}

/// Equal value for value, with `NaN` equal to `NaN`.
bool same_values(const std::vector<double>& got, const std::vector<double>& want) {
  if (got.size() != want.size()) {
    return false;
  }
  for (std::size_t k = 0; k < got.size(); ++k) {
    const bool is_same = std::isnan(want[k]) ? std::isnan(got[k]) : got[k] == want[k];
    if (!is_same) {
      return false;
    }
  }
  return true;
}

/// The position of a resolved column, or -1 for a role the file lacks.
int column(const std::optional<ColumnRef>& role) { return role ? std::get<int>(*role) : -1; }

/// The four resolved columns in the order index, value, error, sequence.
std::vector<int> columns_of(const ReactivityData& data) {
  const ColumnSpec& resolved = data.resolved;
  return {column(resolved.index), column(resolved.value), column(resolved.error),
          column(resolved.sequence)};
}

ColumnSpec with_base(int base) {
  ColumnSpec spec;
  spec.base = base;
  return spec;
}

ColumnSpec with_columns(ColumnRef index, ColumnRef value) {
  ColumnSpec spec;
  spec.index = std::move(index);
  spec.value = std::move(value);
  return spec;
}

void test_delimiter_is_sniffed() {
  const std::vector<int> index_then_value{0, 1, -1, -1};
  for (const char* text : {"1\t0.1\n2\t0.2\n", "1,0.1\n2,0.2\n", "1;0.1\n2;0.2\n",
                           "1   0.1\n 2 0.2 \n", "1 , 0.1\r\n2 , 0.2\r\n"}) {
    const ReactivityData data = parse_reactivity(text);
    expect_true(columns_of(data) == index_then_value, "two columns in any separator");
    expect_true(data.values.at(1) == 0.1 && data.values.at(2) == 0.2, "values by index");
    expect_true(data.resolved.delimiter.empty(), "a sniffed separator is not reported as chosen");
  }
  ColumnSpec headerless;
  headerless.has_header = false;
  expect_text(parse_error("1\t0,5\n2\t0,7\n", headerless),
              "<string>: line 1: cannot parse '0,5' as a number: '1\\t0,5'");

  ColumnSpec bars;
  bars.delimiter = "|";
  const ReactivityData stated = parse_reactivity("1|0.1\n2|0.2\n", bars);
  expect_true(stated.resolved.delimiter == "|" && stated.values.at(2) == 0.2,
              "a stated separator is used and reported");
}

void test_lines_are_numbered_as_in_the_file() {
  expect_text(parse_error("# a comment\n\n// another\n@ and one\n1\t0.1\n2\tx\n"),
              "<string>: line 6: cannot parse 'x' as a number: '2\\tx'");
  expect_text(parse_error("1\t0.1\r\n2\tx\r\n"),
              "<string>: line 2: cannot parse 'x' as a number: '2\\tx'");
  std::string ragged;
  for (int row = 1; row <= 10; ++row) {
    ragged += std::to_string(row) + "\t0.5\n";
  }
  expect_text(parse_error(ragged + "11\t0.5\t9\n"),
              "<string>: line 11: expected 2 field(s), got 3: '11\\t0.5\\t9'");
  expect_text(parse_error("# nothing\n\n"), "<string>: no data lines to parse");
  expect_text(parse_error("reactivity\n"), "<string>: a header row but no data rows");
  // R's write.table: the column of row names has no name.
  std::string unnamed = "reactivity\tstderr\n";
  for (int row = 1; row <= 12; ++row) {
    unnamed += std::to_string(row) + "\t0.5\t0.1\n";
  }
  expect_text(parse_error(unnamed),
              "<string>: the header names 2 column(s) but the rows have 3; name every column (a "
              "column of row names too)");
  expect_text(error_of([] { (void)parse_reactivity("", {}, "run.shape"); }),
              "run.shape: no data lines to parse");
}

void test_header_names_give_the_roles() {
  const ReactivityData shapemapper = parse_reactivity(
      "Nucleotide\tSequence\tNorm_profile\tNorm_stderr\n1\tG\t0.5\t0.1\n2\tC\tnan\t0.2\n");
  expect_true(columns_of(shapemapper) == std::vector<int>({0, 2, 3, 1}),
              "a Nucleotide column of integers is the index");
  expect_true(shapemapper.resolved.has_header == true && !shapemapper.resolved.base,
              "a header is reported; indices from 1 prove no base");
  expect_true(std::isnan(shapemapper.values.at(2)), "nan is a missing value");
  expect_true(shapemapper.errors.at(2) == 0.2 && shapemapper.letters.at(1) == "G",
              "errors and letters are kept by index");

  const ReactivityData letters = parse_reactivity("pos,nucleotide,shape\n1,G,0.5\n");
  expect_true(columns_of(letters) == std::vector<int>({0, 2, -1, 1}),
              "a Nucleotide column of letters is the sequence");
  const ReactivityData ranked = parse_reactivity("pos,norm,Reactivity_profile\n1,9,0.5\n");
  expect_true(column(ranked.resolved.value) == 2, "the best-ranked value name wins");
  const ReactivityData byte_order_mark = parse_reactivity(
      "\xEF\xBB\xBF"
      "pos,reactivity\n1,0.5\n");
  expect_true(column(byte_order_mark.resolved.index) == 0, "a byte-order mark is not a name");

  expect_text(parse_error("pos,shape,dms\n1,0.1,0.2\n"),
              "columns 'shape', 'dms' tie for the reactivity value role; pass "
              "ColumnSpec(value=...) to disambiguate");
  expect_text(parse_error("label,reactivity\nx,0.1\n"),
              "could not identify the residue-index column; pass ColumnSpec(index=...)");
  expect_text(parse_error("pos,other\n1,0.1\n"),
              "could not identify the reactivity value column; pass ColumnSpec(value=...)");
}

void test_columns_without_a_header_go_by_content() {
  expect_true(
      columns_of(parse_reactivity("1\tG\t0.5\n2\tC\t0.7\n")) == std::vector<int>({0, 2, -1, 1}),
      "counter, letters, value");
  expect_true(
      columns_of(parse_reactivity("3 0.5 0.1\n7 0.7 0.2\n")) == std::vector<int>({0, 1, 2, -1}),
      "counter, value, error");
  expect_text(parse_error("0.5\t0.1\n0.4\t0.2\n"),
              "cannot tell which column is the residue index: the first column is not a counter "
              "(strictly increasing integers) -- pass ColumnSpec(index=..., value=...) to "
              "disambiguate. NOT assumed to be (value, error).");
  expect_text(parse_error("1 0.5 0.1 0.2\n2 0.7 0.2 0.3\n"),
              "3 unnamed numeric columns remain after the index/sequence columns; pass "
              "ColumnSpec(value=...) to say which is reactivity");
  ColumnSpec headerless;
  headerless.has_header = false;
  expect_text(
      parse_error("1\tfoo\t0.1\n2\tbar\t0.2\n", headerless),
      "column 1 is neither letter-like nor numeric; first lines:\n1, foo, 0.1\n2, bar, 0.2");
}

void test_chosen_columns_override_the_sniffing() {
  const ReactivityData by_position = parse_reactivity("1 0.5 0.1 0.2\n", with_columns(0, 3));
  expect_true(by_position.values.at(1) == 0.2 && !by_position.resolved.error,
              "columns by position; nothing else is guessed");
  const ReactivityData by_name = parse_reactivity("pos,a,b\n1,0.1,0.2\n", with_columns(0, "b"));
  expect_true(by_name.values.at(1) == 0.2, "a column by header name");

  expect_text(parse_error("pos,a,b\n1,0.1,0.2\n", with_columns(0, "Nope")),
              "column name 'Nope' not found in header ['pos', 'a', 'b']");
  expect_text(parse_error("pos,it's\n1,0.1\n", with_columns(0, "\"q\"")),
              "column name '\"q\"' not found in header ['pos', \"it's\"]");
  expect_text(parse_error("1\t0.1\n", with_columns(0, "reactivity")),
              "column name 'reactivity' given but the file has no header row");
  expect_text(parse_error("1\t0.1\n2\t0.2\n", with_columns(0, 2)),
              "column 2 given for the value role, but the file has columns 0 to 1");
  expect_text(parse_error("1\t0.1\n", with_columns(-1, 1)),
              "column -1 given for the index role, but the file has columns 0 to 1");
  expect_text(parse_error("1.5\t0.1\n", with_columns(0, 1)),
              "<string>: line 1: index column value '1.5' is not an integer: '1.5\\t0.1'");
}

void test_a_single_column_is_read_in_line_order() {
  const ReactivityData data = parse_reactivity("0.1\nNA\n-999\n-999.0\n-1e6\n-1\ninf\n-Infinity\n");
  expect_true(data.is_in_line_order && columns_of(data) == std::vector<int>(4, -1),
              "no columns are resolved");
  expect_true(data.values.at(0) == 0.1 && data.values.at(5) == -1.0, "values, negative ones too");
  for (const long long row : {1, 2, 3, 4}) {
    expect_true(std::isnan(data.values.at(row)), "missing markers read as missing");
  }
  expect_true(std::isinf(data.values.at(6)) && data.values.at(7) < 0, "infinity is a value");
  expect_true(data.warnings.empty(), "nothing to warn about");
  expect_true(parse_reactivity("reactivity\n0.1\n0.2\n").values.size() == 2, "a header is skipped");

  const ReactivityData counter = parse_reactivity("1\n2\n3\n");
  expect_true(counter.warnings ==
                  std::vector<std::string>{
                      "single column looks like a strictly-increasing index list, not reactivity "
                      "values -- treating each line as a value in line order"},
              "a column that looks like indices is flagged");

  ColumnSpec one_column;
  one_column.has_header = false;
  one_column.delimiter = "\t";
  for (const std::string word : {"0x10", "1e", "1 000", "Infinit", "--1", "1.5.2", "."}) {
    const std::string message = parse_error("0.1\n" + word + "\n", one_column);
    const bool is_refused =
        word == "." ? message.empty() : message.find("cannot parse") != std::string::npos;
    expect_true(is_refused, "only a whole decimal number is a number; a lone point is missing");
  }
}

void test_repeated_indices_are_refused() {
  expect_text(parse_error("pos,reactivity\n1,0.1\n1,0.2\n2,0.3\n2,0.4\n3,0.5\n"),
              "<string>: duplicate reactivity index/indices: 1, 2");
  std::string many;
  for (int index = 1; index <= 7; ++index) {
    many += std::to_string(index) + "\t0.1\n" + std::to_string(index) + "\t0.2\n";
  }
  expect_text(parse_error(many, with_columns(0, 1)),
              "<string>: duplicate reactivity index/indices: 1, 2, 3, 4, 5");
}

void test_the_base_comes_from_the_file_the_length_or_the_letters() {
  const ReactivityData from_zero = parse_reactivity("0\t0.1\n1\t0.2\n");
  expect_true(from_zero.resolved.base == 0, "an index of 0 proves a 0-based file");
  expect_true(same_values(aligned("0\t0.1\n1\t0.2\n", {2, ""}).values, {0.1, 0.2}), "0-based");
  expect_true(same_values(aligned("1\t0.1\n2\t0.2\n3\t0.3\n", {3, ""}).values, {0.1, 0.2, 0.3}),
              "only the 1-based reading fits the length");

  const std::string two_rows = "1\tG\t0.1\n2\tC\t0.2\n";
  expect_true(same_values(aligned(two_rows, {3, "GCA"}).values, {0.1, 0.2, missing}),
              "the letters settle a 1-based file");
  expect_true(same_values(aligned(two_rows, {3, "AGC"}).values, {missing, 0.1, 0.2}),
              "the letters settle a 0-based file");
  expect_true(
      same_values(aligned("1\tt\t0.1\n2\tN\t0.2\n", {3, "UCA"}).values, {0.1, 0.2, missing}),
      "T reads as U, and N agrees with anything");
  expect_true(
      same_values(aligned("1\t0.1\n2\t0.2\n", {3, ""}, with_base(1)).values, {0.1, 0.2, missing}),
      "a stated base is used");

  expect_text(align_error("1\t0.1\n2\t0.2\n", {3, "GCA"}),
              "index base is ambiguous (both 0-based and 1-based readings fit this structure's "
              "length) and the file has no sequence column to cross-check; re-load stating the "
              "base explicitly (base=0 or base=1)");
  expect_text(align_error("1\tG\t0.1\n2\tG\t0.2\n", {3, "GGG"}),
              "index base is ambiguous: the file's sequence column matches the structure under "
              "BOTH 0-based and 1-based readings; re-load stating the base explicitly (base=0 or "
              "base=1)");
  expect_text(align_error(two_rows, {3, "AAA"}),
              "index base is ambiguous and the file's sequence column matches NEITHER a 0-based "
              "nor a 1-based reading; check the file and structure sequence");
  expect_text(align_error("1\t0.1\n5\t0.2\n", {3, ""}),
              "reactivity indices 1..5 do not fit structure length 3 under either a 0-based or "
              "1-based reading");
  expect_text(align_error("1\t0.1\n2\t0.2\n3\t0.3\n", {3, ""}, with_base(0)),
              "reactivity index 3 (base=0) is past the last residue; structure length is 3; these "
              "indices fit a 1-based reading -- re-load with base=1");
  expect_text(align_error("1\t0.1\n9\t0.3\n", {3, ""}, with_base(1)),
              "reactivity index 9 (base=1) is past the last residue; structure length is 3");
}

void test_letters_that_disagree_are_refused() {
  const std::string rows = "1\tG\t0.1\n2\tC\t0.2\n3\tA\t0.3\n4\tU\t0.4\n";
  expect_text(align_error(rows, {5, "AGCAU"}, with_base(1)),
              "sequence mismatch: file says G at residue 1, structure has A; file says C at "
              "residue 2, structure has G; file says A at residue 3, structure has C; the letters "
              "match perfectly under a 0-based reading -- re-load with base=0");
  expect_text(align_error(rows, {4, "GCAA"}),
              "sequence mismatch: file says U at residue 4, structure has A");
  expect_true(align_error(rows, {4, ""}).empty(), "no sequence, nothing to check");
}

void test_fitting_warns_and_refuses() {
  expect_text(align_error("1\tNA\n2\t-999\n", {2, ""}),
              "all reactivity values are missing (-999/NA); nothing to color");
  expect_text(align_error("0.1\n0.2\n0.3\n", {7, ""}),
              "file has 3 values, structure has 7 residues");

  const Alignment partial = aligned("1\tNA\n2\t0.5\n", {4, ""}, with_base(1));
  expect_true(same_values(partial.values, {missing, 0.5, missing, missing}), "the rest is missing");
  expect_true(
      partial.warnings ==
          std::vector<std::string>(
              {"1 of 4 residues have values (2 rows supplied, 1 missing); the rest are uncoloured",
               "1/2 covered residues are missing (-999/NA)"}),
      "partial coverage and mostly-missing files are flagged");
  expect_true(aligned("1\t0.1\n2\t0.2\n", {2, ""}).warnings.empty(), "a full fit warns of nothing");
  expect_true(aligned("1\n2\n3\n", {3, ""}).warnings.size() == 1,
              "what the reader flagged is carried along");
}

}  // namespace

int main() {
  test_delimiter_is_sniffed();
  test_lines_are_numbered_as_in_the_file();
  test_header_names_give_the_roles();
  test_columns_without_a_header_go_by_content();
  test_chosen_columns_override_the_sniffing();
  test_a_single_column_is_read_in_line_order();
  test_repeated_indices_are_refused();
  test_the_base_comes_from_the_file_the_length_or_the_letters();
  test_letters_that_disagree_are_refused();
  test_fitting_warns_and_refuses();
  if (g_failures == 0) {
    std::cout << "reactivity_io_test: all passed\n";
  }
  return g_failures;
}
