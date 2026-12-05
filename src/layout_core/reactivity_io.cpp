/**
 * @file reactivity_io.cpp
 * @brief Implements `reactivity_io.hpp`.
 */

#include "rna_layout/reactivity_io.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace rna_layout::io {

namespace {

/*===========================================================================
 *  What the reader recognizes
 *==========================================================================*/

constexpr std::array<std::string_view, 9> missing_tokens{"",     "na", "n/a", "nan", "none",
                                                         "null", ".",  "-",   "?"};
/// Exact numbers some pipelines write for "no data" (`-999.0` too). Other
/// negative values are real data: background-subtracted reactivities go below zero.
constexpr std::array<double, 2> missing_numbers{-999.0, -1e6};
constexpr std::array<std::string_view, 3> comment_prefixes{"#", "//", "@"};
constexpr std::string_view whitespace_delimiter = "whitespace";
/// Separators tried in this order; a file none of them splits consistently is a single column.
constexpr std::array<std::string_view, 4> delimiters{"\t", ",", ";", whitespace_delimiter};
/// How many lines the separator is sniffed from.
constexpr std::size_t sample_lines = 20;
/// The share of sampled lines that must split into the same number of fields.
constexpr double consistent_share = 0.9;
/// The share of a file's rows that may be missing before the user is warned.
constexpr double mostly_missing_share = 0.5;
/// How much of a list an error message shows.
constexpr std::size_t shown_rows = 3;
constexpr std::size_t shown_duplicates = 5;
constexpr std::size_t shown_mismatches = 3;
/// Indices count as no larger than this, far past any structure, so that
/// arithmetic on them cannot overflow.
constexpr long long largest_index = 1'000'000'000'000'000'000;
constexpr std::string_view nucleotide_letters = "acgutn";

constexpr std::array<std::string_view, 13> index_names{
    "i",       "n",      "index", "position", "pos",     "resnum", "res",
    "residue", "seqpos", "site",  "ntnum",    "basenum", "number"};
/// ShapeMapper's `Nucleotide` column holds numbers, so content decides between index and letters.
constexpr std::array<std::string_view, 6> sequence_names{"nucleotide", "base", "seq",
                                                         "sequence",   "nt",   "residuetype"};
constexpr std::array<std::string_view, 10> error_names{
    "stderr", "stderror",   "std",      "stdev", "error",
    "err",    "normstderr", "hqstderr", "sem",   "uncertainty"};

struct ValueName {
  std::string_view name;
  int tier;
};
/// Value column names with their rank, best (0) first: the raw ShapeMapper
/// profile outranks the normalized one.
constexpr std::array<ValueName, 16> value_names{{{"reactivity", 0},
                                                 {"reactivityprofile", 0},
                                                 {"normprofile", 1},
                                                 {"hqprofile", 2},
                                                 {"shape", 3},
                                                 {"dms", 3},
                                                 {"normalized", 4},
                                                 {"normreactivity", 4},
                                                 {"value", 5},
                                                 {"norm", 5},
                                                 {"data", 5},
                                                 {"profile", 5},
                                                 {"mutrate", 6},
                                                 {"mutationrate", 6},
                                                 {"subrate", 6},
                                                 {"ratio", 6}}};

/// The line breaks of Python's `str.splitlines`, in UTF-8: the line numbers
/// in messages count them all. `\r\n` comes first so it is taken as one break.
constexpr std::array<std::string_view, 11> line_breaks{
    "\r\n", "\n",   "\r",       "\v",           "\f",          "\x1c",
    "\x1d", "\x1e", "\xC2\x85", "\xE2\x80\xA8", "\xE2\x80\xA9"};
/// White space as JavaScript's `trim` strips it, in UTF-8. Beyond the ASCII
/// six this matters for the no-break space and for the byte-order mark that
/// spreadsheet exports start with, which would otherwise spoil the first field.
constexpr std::array<std::string_view, 25> spaces{" ",
                                                  "\t",
                                                  "\n",
                                                  "\v",
                                                  "\f",
                                                  "\r",
                                                  "\xC2\xA0",
                                                  "\xE1\x9A\x80",
                                                  "\xE2\x80\x80",
                                                  "\xE2\x80\x81",
                                                  "\xE2\x80\x82",
                                                  "\xE2\x80\x83",
                                                  "\xE2\x80\x84",
                                                  "\xE2\x80\x85",
                                                  "\xE2\x80\x86",
                                                  "\xE2\x80\x87",
                                                  "\xE2\x80\x88",
                                                  "\xE2\x80\x89",
                                                  "\xE2\x80\x8A",
                                                  "\xE2\x80\xA8",
                                                  "\xE2\x80\xA9",
                                                  "\xE2\x80\xAF",
                                                  "\xE2\x81\x9F",
                                                  "\xE3\x80\x80",
                                                  "\xEF\xBB\xBF"};

const double not_a_number = std::numeric_limits<double>::quiet_NaN();

/*===========================================================================
 *  Text
 *==========================================================================*/

using Fields = std::vector<std::string_view>;

// ASCII digits and case only: the C library's versions follow the process
// locale, which under Python is the user's, and would rewrite bytes of UTF-8 text.
constexpr bool is_digit(char c) { return c >= '0' && c <= '9'; }
constexpr bool is_lower(char c) { return c >= 'a' && c <= 'z'; }
constexpr char lower(char c) { return c >= 'A' && c <= 'Z' ? static_cast<char>(c + 'a' - 'A') : c; }

template <typename Item, std::size_t Count>
bool is_any_of(const Item& item, const std::array<Item, Count>& items) {
  return std::find(items.begin(), items.end(), item) != items.end();
}

/// Byte length of the first of @p marks that @p text starts with, or 0.
template <std::size_t Count>
std::size_t prefix_length(std::string_view text, const std::array<std::string_view, Count>& marks) {
  for (const std::string_view mark : marks) {
    if (text.substr(0, mark.size()) == mark) {
      return mark.size();
    }
  }
  return 0;
}

/// Bytes of white space @p text starts with.
std::size_t space_run(std::string_view text) {
  std::size_t run = 0;
  while (const std::size_t length = prefix_length(text.substr(run), spaces)) {
    run += length;
  }
  return run;
}

/// Bytes before the first white space in @p text.
std::size_t ink_run(std::string_view text) {
  std::size_t run = 0;
  while (run < text.size() && prefix_length(text.substr(run), spaces) == 0) {
    ++run;
  }
  return run;
}

std::string_view trimmed(std::string_view text) {
  text.remove_prefix(space_run(text));
  std::size_t kept = 0;
  for (std::size_t at = 0; at < text.size(); at += space_run(text.substr(at))) {
    at += ink_run(text.substr(at));
    kept = at;
  }
  return text.substr(0, kept);
}

std::string lowered(std::string_view text) {
  std::string word(text);
  std::transform(word.begin(), word.end(), word.begin(), lower);
  return word;
}

std::string joined(const std::vector<std::string>& parts, std::string_view separator) {
  std::string text;
  for (std::size_t at = 0; at < parts.size(); ++at) {
    text += at == 0 ? "" : separator;
    text += parts[at];
  }
  return text;
}

/// Python's `repr` of a string, so messages match the Python loader's.
std::string repr(std::string_view text) {
  const bool has_single = text.find('\'') != std::string_view::npos;
  const bool has_double = text.find('"') != std::string_view::npos;
  const char quote = has_single && !has_double ? '"' : '\'';
  std::string quoted(1, quote);
  for (const char c : text) {
    switch (c) {
      case '\t':
        quoted += "\\t";
        break;
      case '\n':
        quoted += "\\n";
        break;
      case '\r':
        quoted += "\\r";
        break;
      default:
        quoted += (c == '\\' || c == quote) ? "\\" : "";
        quoted += c;
    }
  }
  return quoted + quote;
}

/// Python's `repr` of a list of strings.
std::string repr(const Fields& items) {
  std::vector<std::string> quoted;
  for (const std::string_view item : items) {
    quoted.push_back(repr(item));
  }
  return "[" + joined(quoted, ", ") + "]";
}

std::string_view without_sign(std::string_view word) {
  const bool is_signed = !word.empty() && (word.front() == '+' || word.front() == '-');
  return word.substr(is_signed ? 1 : 0);
}

/// How many decimal digits @p word starts with.
std::size_t digit_run(std::string_view word) {
  return static_cast<std::size_t>(std::find_if_not(word.begin(), word.end(), is_digit) -
                                  word.begin());
}

bool is_missing(std::string_view field) {
  const std::string token = lowered(trimmed(field));
  return is_any_of(std::string_view(token), missing_tokens);
}

bool is_integer(std::string_view field) {
  const std::string_view digits = without_sign(trimmed(field));
  return !digits.empty() && digit_run(digits) == digits.size();
}

bool is_letter(std::string_view field) {
  const std::string_view letter = trimmed(field);
  return letter.size() == 1 && nucleotide_letters.find(lower(letter.front())) != std::string::npos;
}

/// Whether @p field is a decimal number: digits with an optional point and
/// exponent, or `inf`, `infinity`, `nan`. Stricter than `strtod`, which would
/// also take hexadecimal and a number followed by other text.
bool is_float(std::string_view field) {
  const std::string word = lowered(trimmed(field));
  std::string_view rest = without_sign(word);
  if (rest == "inf" || rest == "infinity" || rest == "nan") {
    return true;
  }
  const std::size_t whole = digit_run(rest);
  rest.remove_prefix(whole);
  const bool has_point = !rest.empty() && rest.front() == '.';
  rest.remove_prefix(has_point ? 1 : 0);
  const std::size_t fraction = has_point ? digit_run(rest) : 0;
  rest.remove_prefix(fraction);
  if (whole + fraction == 0 || rest.empty()) {
    return whole + fraction > 0;
  }
  const std::string_view exponent = without_sign(rest.substr(1));
  return rest.front() == 'e' && !exponent.empty() && digit_run(exponent) == exponent.size();
}

/// The number in one field, `NaN` for a missing marker, or nothing if it is neither.
std::optional<double> number_of(std::string_view field) {
  if (is_missing(field)) {
    return not_a_number;
  }
  if (!is_float(field)) {
    return std::nullopt;
  }
  const double value = std::strtod(std::string(trimmed(field)).c_str(), nullptr);
  return is_any_of(value, missing_numbers) ? not_a_number : value;
}

/// The integer in @p field, which `is_integer`; one too long to hold saturates.
long long integer_of(std::string_view field) {
  return std::strtoll(std::string(trimmed(field)).c_str(), nullptr, 10);
}

/*===========================================================================
 *  Lines and fields
 *==========================================================================*/

/// One line of the file: its 1-based number there and its text.
struct Line {
  std::size_t number;
  std::string_view raw;
};

/// The lines of @p text that hold data: not blank and not a comment.
std::vector<Line> data_lines(std::string_view text) {
  std::vector<Line> lines;
  std::size_t start = 0;
  for (std::size_t number = 1; start <= text.size(); ++number) {
    std::size_t end = start;
    while (end < text.size() && prefix_length(text.substr(end), line_breaks) == 0) {
      ++end;
    }
    const std::string_view raw = text.substr(start, end - start);
    const std::string_view content = trimmed(raw);
    if (!content.empty() && prefix_length(content, comment_prefixes) == 0) {
      lines.push_back({number, raw});
    }
    start = end + std::max<std::size_t>(prefix_length(text.substr(end), line_breaks), 1);
  }
  return lines;
}

/// @p line split at each @p delimiter; `"whitespace"` splits at runs of white
/// space, and no delimiter leaves the line as one field. Fields come back trimmed.
Fields fields_of(std::string_view line, std::string_view delimiter) {
  if (delimiter.empty()) {
    return {trimmed(line)};
  }
  Fields fields;
  if (delimiter == whitespace_delimiter) {
    for (line.remove_prefix(space_run(line)); !line.empty(); line.remove_prefix(space_run(line))) {
      fields.push_back(line.substr(0, ink_run(line)));
      line.remove_prefix(fields.back().size());
    }
    return fields;
  }
  for (std::size_t start = 0; start != std::string_view::npos;) {
    const std::size_t end = line.find(delimiter, start);
    fields.push_back(trimmed(line.substr(start, end - start)));
    start = end == std::string_view::npos ? end : end + delimiter.size();
  }
  return fields;
}

/// Whether one field count, of two or more, holds on nearly every sampled line.
bool is_consistent(const std::vector<std::size_t>& counts) {
  std::map<std::size_t, std::size_t> tally;
  for (const std::size_t count : counts) {
    if (count >= 2) {
      ++tally[count];
    }
  }
  if (tally.empty()) {
    return false;
  }
  // The most common count; of several, the smallest (the map runs in ascending order).
  const auto most_common = std::max_element(
      tally.begin(), tally.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
  const auto matching = std::count(counts.begin(), counts.end(), most_common->first);
  return static_cast<double>(matching) / static_cast<double>(counts.size()) >= consistent_share;
}

/// The separator the first lines agree on; empty for a single-column file.
std::string sniffed_delimiter(const std::vector<Line>& lines) {
  const std::size_t sampled = std::min(lines.size(), sample_lines);
  for (const std::string_view delimiter : delimiters) {
    std::vector<std::size_t> counts;
    for (std::size_t at = 0; at < sampled; ++at) {
      counts.push_back(fields_of(lines[at].raw, delimiter).size());
    }
    if (is_consistent(counts)) {
      return std::string(delimiter);
    }
  }
  return "";
}

/*===========================================================================
 *  The table and its column roles
 *==========================================================================*/

enum class Role { index, value, error, sequence };

struct NamedRole {
  Role role;
  int tier;  ///< Rank among value names; 0 for the other roles.
};

/// The role a header names, matched whole after dropping case and punctuation:
/// matching parts of names would make `err` claim `Std_err` and `Norm_stderr` alike.
std::optional<NamedRole> role_of(std::string_view header) {
  std::string name;
  for (const char c : lowered(header)) {
    if (is_lower(c) || is_digit(c)) {
      name += c;
    }
  }
  const std::string_view key = name;
  if (is_any_of(key, index_names)) {
    return NamedRole{Role::index, 0};
  }
  if (is_any_of(key, sequence_names)) {
    return NamedRole{Role::sequence, 0};
  }
  const auto ranked = std::find_if(value_names.begin(), value_names.end(),
                                   [key](const ValueName& known) { return known.name == key; });
  if (ranked != value_names.end()) {
    return NamedRole{Role::value, ranked->tier};
  }
  if (is_any_of(key, error_names)) {
    return NamedRole{Role::error, 0};
  }
  return std::nullopt;
}

/// A first row is a header if a field is a known column name or cannot be a data cell.
bool looks_like_header(const Fields& fields) {
  return std::any_of(fields.begin(), fields.end(), [](std::string_view field) {
    const bool is_data_cell = is_missing(field) || is_letter(field) || is_float(field);
    return role_of(field).has_value() || !is_data_cell;
  });
}

/// A file split into fields: its header, if it has one, and its data rows.
struct Table {
  std::string source;
  std::optional<Fields> header;
  std::vector<Line> lines;  ///< The line each row came from.
  std::vector<Fields> rows;

  [[nodiscard]] std::size_t width() const { return rows.front().size(); }
  /// How messages name row @p row.
  [[nodiscard]] std::string label(std::size_t row) const {
    return source + ": line " + std::to_string(lines[row].number);
  }
};

/// Split @p text into a table whose rows all have the same width.
Table read_table(std::string_view text, const ColumnSpec& spec, const std::string& source) {
  Table table{source, std::nullopt, data_lines(text), {}};
  if (table.lines.empty()) {
    throw std::invalid_argument(source + ": no data lines to parse");
  }
  const std::string delimiter =
      spec.delimiter.empty() ? sniffed_delimiter(table.lines) : spec.delimiter;
  for (const Line& line : table.lines) {
    table.rows.push_back(fields_of(line.raw, delimiter));
  }
  if (spec.has_header.value_or(looks_like_header(table.rows.front()))) {
    table.header = std::move(table.rows.front());
    table.rows.erase(table.rows.begin());
    table.lines.erase(table.lines.begin());
  }
  if (table.rows.empty()) {
    throw std::invalid_argument(source + ": a header row but no data rows");
  }
  if (table.header && table.header->size() != table.width()) {
    // R's write.table leaves the row-name column out of the header: read as it stands, every column
    // would be off by one.
    throw std::invalid_argument(source + ": the header names " +
                                std::to_string(table.header->size()) +
                                " column(s) but the rows have " + std::to_string(table.width()) +
                                "; name every column (a column of row names too)");
  }
  for (std::size_t row = 0; row < table.rows.size(); ++row) {
    if (table.rows[row].size() != table.width()) {
      throw std::invalid_argument(table.label(row) + ": expected " + std::to_string(table.width()) +
                                  " field(s), got " + std::to_string(table.rows[row].size()) +
                                  ": " + repr(table.lines[row].raw));
    }
  }
  return table;
}

Fields column_of(const Table& table, std::size_t column) {
  Fields fields;
  for (const Fields& row : table.rows) {
    fields.push_back(row[column]);
  }
  return fields;
}

template <typename Predicate>
bool is_every(const Fields& fields, Predicate&& holds) {
  return std::all_of(fields.begin(), fields.end(), holds);
}

/// All integers, strictly increasing, from any start and with any step.
bool is_counter(const Fields& fields) {
  const auto is_not_after = [](std::string_view earlier, std::string_view later) {
    return integer_of(later) <= integer_of(earlier);
  };
  return is_every(fields, is_integer) &&
         std::adjacent_find(fields.begin(), fields.end(), is_not_after) == fields.end();
}

/// The number in @p field of row @p row.
///
/// @throws std::invalid_argument If it is neither a number nor a missing marker.
double number_at(const Table& table, std::size_t row, std::string_view field) {
  const std::optional<double> value = number_of(field);
  if (!value) {
    throw std::invalid_argument(table.label(row) + ": cannot parse " + repr(field) +
                                " as a number: " + repr(table.lines[row].raw));
  }
  return *value;
}

/// The column of each role, where the file has one.
struct Roles {
  std::optional<int> index;
  std::optional<int> value;
  std::optional<int> error;
  std::optional<int> sequence;
};

/// A value-named column and the rank of its name.
struct RankedColumn {
  int column;
  int tier;
};

/// The best-named value column, if any is named.
///
/// @throws std::invalid_argument If two columns share the best rank.
std::optional<int> value_column(const Fields& header, const std::vector<RankedColumn>& ranked) {
  if (ranked.empty()) {
    return std::nullopt;
  }
  const auto by_tier = [](const RankedColumn& a, const RankedColumn& b) { return a.tier < b.tier; };
  const int best = std::min_element(ranked.begin(), ranked.end(), by_tier)->tier;
  std::vector<int> winners;
  std::vector<std::string> names;
  for (const RankedColumn& candidate : ranked) {
    if (candidate.tier == best) {
      winners.push_back(candidate.column);
      names.push_back(repr(header[static_cast<std::size_t>(candidate.column)]));
    }
  }
  if (winners.size() > 1) {
    throw std::invalid_argument("columns " + joined(names, ", ") +
                                " tie for the reactivity value role; pass ColumnSpec(value=...) "
                                "to disambiguate");
  }
  return winners.front();
}

/// Roles from the header's names. A sequence-named column of integers is the
/// index (ShapeMapper's `Nucleotide`): content decides, not the name.
Roles named_roles(const Table& table) {
  const Fields& header = *table.header;
  Roles roles;
  std::vector<RankedColumn> ranked;
  std::vector<int> sequence_named;
  for (int column = 0; column < static_cast<int>(header.size()); ++column) {
    const std::optional<NamedRole> found = role_of(header[static_cast<std::size_t>(column)]);
    if (!found) {
      continue;
    }
    switch (found->role) {
      case Role::value:
        ranked.push_back({column, found->tier});
        break;
      case Role::sequence:
        sequence_named.push_back(column);
        break;
      case Role::index:
        roles.index = roles.index.value_or(column);
        break;
      case Role::error:
        roles.error = roles.error.value_or(column);
        break;
    }
  }
  roles.value = value_column(header, ranked);
  for (const int column : sequence_named) {
    // A header wider than the rows names a column that is not there; it stays
    // a sequence column so that the range check in `resolved_roles` refuses it.
    const auto at = static_cast<std::size_t>(column);
    const bool is_numbering =
        !roles.index && at < table.width() && is_every(column_of(table, at), is_integer);
    if (is_numbering) {
      roles.index = column;
    } else {
      roles.sequence = roles.sequence.value_or(column);
    }
  }
  return roles;
}

/// The first rows as an error message shows them.
std::string preview(const Table& table) {
  std::vector<std::string> shown;
  for (std::size_t row = 0; row < std::min(table.rows.size(), shown_rows); ++row) {
    const Fields& fields = table.rows[row];
    shown.push_back(joined(std::vector<std::string>(fields.begin(), fields.end()), ", "));
  }
  return joined(shown, "\n");
}

/// Roles from column content alone, for a file of two or more columns without
/// a header. Two columns are never read as (value, error): that is the classic
/// way to misalign a file.
Roles headerless_roles(const Table& table) {
  if (!is_counter(column_of(table, 0))) {
    throw std::invalid_argument(
        "cannot tell which column is the residue index: the first column is not a counter "
        "(strictly increasing integers) -- pass ColumnSpec(index=..., value=...) to "
        "disambiguate. NOT assumed to be (value, error).");
  }
  Roles roles;
  roles.index = 0;
  if (table.width() == 2) {
    roles.value = 1;
    return roles;
  }
  std::vector<int> numeric;
  for (int column = 1; column < static_cast<int>(table.width()); ++column) {
    const Fields fields = column_of(table, static_cast<std::size_t>(column));
    if (!roles.sequence && is_every(fields, is_letter)) {
      roles.sequence = column;
    } else if (is_every(fields, [](std::string_view f) { return is_missing(f) || is_float(f); })) {
      numeric.push_back(column);
    } else {
      throw std::invalid_argument("column " + std::to_string(column) +
                                  " is neither letter-like nor numeric; first lines:\n" +
                                  preview(table));
    }
  }
  if (numeric.size() > 2) {
    throw std::invalid_argument(std::to_string(numeric.size()) +
                                " unnamed numeric columns remain after the index/sequence "
                                "columns; pass ColumnSpec(value=...) to say which is reactivity");
  }
  if (!numeric.empty()) {
    roles.value = numeric[0];
  }
  if (numeric.size() == 2) {
    roles.error = numeric[1];
  }
  return roles;
}

/// The column @p chosen means, or @p sniffed when the caller left the role open.
///
/// @throws std::invalid_argument If a column is chosen by a name the header lacks.
std::optional<int> column_for(const std::optional<ColumnRef>& chosen, const Table& table,
                              std::optional<int> sniffed) {
  if (!chosen) {
    return sniffed;
  }
  if (const int* position = std::get_if<int>(&*chosen)) {
    return *position;
  }
  const std::string& name = std::get<std::string>(*chosen);
  if (!table.header) {
    throw std::invalid_argument("column name " + repr(name) +
                                " given but the file has no header row");
  }
  const auto found = std::find(table.header->begin(), table.header->end(), name);
  if (found == table.header->end()) {
    throw std::invalid_argument("column name " + repr(name) + " not found in header " +
                                repr(*table.header));
  }
  return static_cast<int>(found - table.header->begin());
}

bool has_column_choice(const ColumnSpec& spec) {
  return spec.index || spec.value || spec.error || spec.sequence;
}

/// Every role's column: sniffed, then overridden by @p spec, then checked to be in the file.
Roles resolved_roles(const Table& table, const ColumnSpec& spec) {
  Roles roles;
  if (table.header) {
    roles = named_roles(table);
  } else if (!has_column_choice(spec)) {
    roles = headerless_roles(table);
  }
  roles.index = column_for(spec.index, table, roles.index);
  roles.value = column_for(spec.value, table, roles.value);
  roles.error = column_for(spec.error, table, roles.error);
  roles.sequence = column_for(spec.sequence, table, roles.sequence);
  if (!roles.index) {
    throw std::invalid_argument(
        "could not identify the residue-index column; pass ColumnSpec(index=...)");
  }
  if (!roles.value) {
    throw std::invalid_argument(
        "could not identify the reactivity value column; pass ColumnSpec(value=...)");
  }
  const int width = static_cast<int>(table.width());
  const std::array<std::pair<const char*, std::optional<int>>, 4> named{{{"index", roles.index},
                                                                         {"value", roles.value},
                                                                         {"error", roles.error},
                                                                         {"seq", roles.sequence}}};
  for (const auto& [role, column] : named) {
    if (column && (*column < 0 || *column >= width)) {
      throw std::invalid_argument("column " + std::to_string(*column) + " given for the " + role +
                                  " role, but the file has columns 0 to " +
                                  std::to_string(width - 1));
    }
  }
  return roles;
}

/*===========================================================================
 *  Reading the rows
 *==========================================================================*/

/// A single-column file: values in line order, to be matched by exact length.
ReactivityData line_order_data(const Table& table, const ColumnSpec& spec) {
  ReactivityData data;
  data.is_in_line_order = true;
  data.resolved.delimiter = spec.delimiter;
  data.resolved.has_header = spec.has_header;
  const Fields column = column_of(table, 0);
  for (std::size_t row = 0; row < column.size(); ++row) {
    data.values.emplace(static_cast<long long>(row), number_at(table, row, column[row]));
  }
  if (is_counter(column)) {
    data.warnings.emplace_back(
        "single column looks like a strictly-increasing index list, not reactivity values -- "
        "treating each line as a value in line order");
  }
  return data;
}

std::optional<ColumnRef> as_ref(std::optional<int> column) {
  return column ? std::optional<ColumnRef>(*column) : std::nullopt;
}

/// What was decided about a file with an index column, but for its base.
ColumnSpec resolved_spec(const Table& table, const Roles& roles, const ColumnSpec& spec) {
  ColumnSpec resolved;
  resolved.delimiter = spec.delimiter;
  resolved.index = as_ref(roles.index);
  resolved.value = as_ref(roles.value);
  resolved.error = as_ref(roles.error);
  resolved.sequence = as_ref(roles.sequence);
  resolved.has_header = table.header.has_value();
  resolved.base = spec.base;
  return resolved;
}

/// A file with an index column: every row keyed by its own index.
///
/// @throws std::invalid_argument On an index that is not an integer or is
///     repeated, or a value that is not a number.
ReactivityData indexed_data(const Table& table, const Roles& roles, const ColumnSpec& spec) {
  ReactivityData data;
  std::vector<std::string> duplicates;
  const auto at = [](std::optional<int> role) { return static_cast<std::size_t>(*role); };
  for (std::size_t row = 0; row < table.rows.size(); ++row) {
    const Fields& fields = table.rows[row];
    const std::string_view index_field = fields[at(roles.index)];
    if (!is_integer(index_field)) {
      throw std::invalid_argument(table.label(row) + ": index column value " + repr(index_field) +
                                  " is not an integer: " + repr(table.lines[row].raw));
    }
    const long long index = integer_of(index_field);
    const double value = number_at(table, row, fields[at(roles.value)]);
    const double error =
        roles.error ? number_at(table, row, fields[at(roles.error)]) : not_a_number;
    const bool is_repeat = !data.values.emplace(index, value).second;
    const std::string shown = std::to_string(index);
    if (is_repeat && std::find(duplicates.begin(), duplicates.end(), shown) == duplicates.end()) {
      duplicates.push_back(shown);
    }
    if (!std::isnan(error)) {
      data.errors[index] = error;
    }
    if (roles.sequence) {
      data.letters[index] = std::string(fields[at(roles.sequence)]);
    }
  }
  if (!duplicates.empty()) {
    duplicates.resize(std::min(duplicates.size(), shown_duplicates));
    throw std::invalid_argument(
        table.source + ": duplicate reactivity index/indices: " + joined(duplicates, ", "));
  }
  data.resolved = resolved_spec(table, roles, spec);
  // A 0 among the indices proves the file counts from 0; anything else waits
  // for the structure's length, since "starts at 1" proves nothing.
  if (!data.resolved.base && data.values.begin()->first == 0) {
    data.resolved.base = 0;
  }
  return data;
}

/*===========================================================================
 *  Fitting to a structure
 *==========================================================================*/

/// The structure a file is fitted to; an empty sequence is none.
struct Target {
  long long length;
  std::string_view sequence;
};

/// A letter as compared: one case, T read as U, white space as no letter.
std::string canonical(std::string_view letter) {
  std::string word = lowered(trimmed(letter));
  const std::size_t thymine = word.find('t');
  if (thymine != std::string::npos) {
    word[thymine] = 'u';
  }
  return word;
}

/// `N` or a blank on either side agrees with anything.
bool letters_agree(std::string_view file_letter, std::string_view structure_letter) {
  const std::string in_file = canonical(file_letter);
  const std::string in_structure = canonical(structure_letter);
  const auto is_open = [](const std::string& letter) { return letter.empty() || letter == "n"; };
  return is_open(in_file) || is_open(in_structure) || in_file == in_structure;
}

/// Where index @p index falls in the structure when the file counts from @p base.
long long position_of(long long index, long long base) {
  return std::clamp(index, -largest_index, largest_index) - base;
}

/// The letter of @p sequence at @p position; empty when outside it.
std::string_view letter_at(std::string_view sequence, long long position) {
  const bool is_inside = position >= 0 && position < static_cast<long long>(sequence.size());
  return is_inside ? sequence.substr(static_cast<std::size_t>(position), 1) : std::string_view{};
}

/// Whether every letter in the file agrees with @p sequence when the file counts from @p base.
bool sequence_matches(const ReactivityData& data, long long base, std::string_view sequence) {
  return std::all_of(data.letters.begin(), data.letters.end(), [&](const auto& entry) {
    const std::string_view letter = letter_at(sequence, position_of(entry.first, base));
    return !letter.empty() && letters_agree(entry.second, letter);
  });
}

/// The lowest and highest index in the file.
struct Span {
  long long low;
  long long high;
};

Span span_of(const ReactivityData& data) {
  if (data.values.empty()) {
    throw std::invalid_argument("the reactivity data has no indices");
  }
  return {data.values.begin()->first, data.values.rbegin()->first};
}

/// Whether indices @p span, counted from @p base, all lie inside the structure.
bool fits(Span span, long long base, long long length) {
  return position_of(span.low, base) >= 0 && position_of(span.high, base) < length;
}

/// The base that the structure's length, and failing that its sequence, leaves possible.
///
/// @throws std::invalid_argument If neither or both readings remain.
long long inferred_base(const ReactivityData& data, const Target& target) {
  const Span span = span_of(data);
  const bool fits_zero = fits(span, 0, target.length);
  const bool fits_one = fits(span, 1, target.length);
  if (!fits_zero && !fits_one) {
    throw std::invalid_argument("reactivity indices " + std::to_string(span.low) + ".." +
                                std::to_string(span.high) + " do not fit structure length " +
                                std::to_string(target.length) +
                                " under either a 0-based or 1-based reading");
  }
  if (fits_zero != fits_one) {
    return fits_zero ? 0 : 1;
  }
  if (data.letters.empty() || target.sequence.empty()) {
    throw std::invalid_argument(
        "index base is ambiguous (both 0-based and 1-based readings fit this structure's length) "
        "and the file has no sequence column to cross-check; re-load stating the base explicitly "
        "(base=0 or base=1)");
  }
  const bool matches_zero = sequence_matches(data, 0, target.sequence);
  const bool matches_one = sequence_matches(data, 1, target.sequence);
  if (matches_zero && matches_one) {
    throw std::invalid_argument(
        "index base is ambiguous: the file's sequence column matches the structure under BOTH "
        "0-based and 1-based readings; re-load stating the base explicitly (base=0 or base=1)");
  }
  if (!matches_zero && !matches_one) {
    throw std::invalid_argument(
        "index base is ambiguous and the file's sequence column matches NEITHER a 0-based nor a "
        "1-based reading; check the file and structure sequence");
  }
  return matches_zero ? 0 : 1;
}

/// The file's base: stated, proven by the file, or inferred; checked to fit the structure.
long long base_of(const ReactivityData& data, const Target& target) {
  const long long base = data.resolved.base ? static_cast<long long>(*data.resolved.base)
                                            : inferred_base(data, target);
  const Span span = span_of(data);
  if (fits(span, base, target.length)) {
    return base;
  }
  const long long other = 1 - base;
  const std::string hint = fits(span, other, target.length)
                               ? "; these indices fit a " + std::to_string(other) +
                                     "-based reading -- re-load with base=" + std::to_string(other)
                               : "";
  throw std::invalid_argument(
      "reactivity index " + std::to_string(span.high) + " (base=" + std::to_string(base) +
      ") is past the last residue; structure length is " + std::to_string(target.length) + hint);
}

/// Refuse a file whose letters disagree with the structure's: the strongest
/// off-by-one check there is.
void check_sequence(const ReactivityData& data, long long base, std::string_view sequence) {
  std::vector<std::string> mismatches;
  for (const auto& [index, letter] : data.letters) {
    const long long position = position_of(index, base);
    const std::string_view expected = letter_at(sequence, position);
    const bool is_mismatch = !expected.empty() && !letters_agree(letter, expected);
    if (is_mismatch && mismatches.size() < shown_mismatches) {
      mismatches.push_back("file says " + letter + " at residue " + std::to_string(position + 1) +
                           ", structure has " + std::string(expected));
    }
  }
  if (mismatches.empty()) {
    return;
  }
  const long long other = 1 - base;
  const std::string hint = sequence_matches(data, other, sequence)
                               ? "; the letters match perfectly under a " + std::to_string(other) +
                                     "-based reading -- re-load with base=" + std::to_string(other)
                               : "";
  throw std::invalid_argument("sequence mismatch: " + joined(mismatches, "; ") + hint);
}

}  // namespace

ReactivityData parse_reactivity(const std::string& text, const ColumnSpec& spec,
                                const std::string& source) {
  const Table table = read_table(text, spec, source);
  if (table.width() == 1 && !has_column_choice(spec)) {
    return line_order_data(table, spec);
  }
  return indexed_data(table, resolved_roles(table, spec), spec);
}

Alignment align_to_structure(const ReactivityData& data, int length, const std::string& sequence) {
  const std::size_t covered = data.values.size();
  long long base = 0;
  if (!data.is_in_line_order) {
    base = base_of(data, {length, sequence});
    check_sequence(data, base, sequence);
  } else if (static_cast<long long>(covered) != length) {
    throw std::invalid_argument("file has " + std::to_string(covered) + " values, structure has " +
                                std::to_string(length) + " residues");
  }
  Alignment alignment{std::vector<double>(static_cast<std::size_t>(length), not_a_number),
                      data.warnings};
  std::size_t missing = 0;
  for (const auto& [index, value] : data.values) {
    const long long position = position_of(index, base);
    if (position < 0 || position >= length) {
      throw std::invalid_argument("reactivity index " + std::to_string(index) +
                                  " is outside the structure");
    }
    alignment.values[static_cast<std::size_t>(position)] = value;
    missing += std::isnan(value) ? 1 : 0;
  }
  if (length > 0 && missing == covered) {
    throw std::invalid_argument("all reactivity values are missing (-999/NA); nothing to color");
  }
  if (static_cast<long long>(covered) < length) {
    // Rows that hold no measurement are told apart from residues the file leaves out.
    const std::string rows = missing > 0 ? " (" + std::to_string(covered) + " rows supplied, " +
                                               std::to_string(missing) + " missing)"
                                         : "";
    alignment.warnings.push_back(std::to_string(covered - missing) + " of " +
                                 std::to_string(length) + " residues have values" + rows +
                                 "; the rest are uncoloured");
  }
  const bool is_mostly_missing =
      covered > 0 &&
      static_cast<double>(missing) / static_cast<double>(covered) >= mostly_missing_share;
  if (is_mostly_missing) {
    alignment.warnings.push_back(std::to_string(missing) + "/" + std::to_string(covered) +
                                 " covered residues are missing (-999/NA)");
  }
  return alignment;
}

}  // namespace rna_layout::io
