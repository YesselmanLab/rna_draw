/**
 * @file structure_io.cpp
 * @brief Implements `structure_io.hpp`.
 */

#include "rna_layout/structure_io.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <exception>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace rna_layout::io {

namespace {

constexpr std::string_view openers = "([{<ABCDEFGHIJKLMNOPQRSTUVWXYZ";
constexpr std::string_view closers = ")]}>abcdefghijklmnopqrstuvwxyz";
constexpr std::string_view unpaired_marks = ".,:-_~";
constexpr std::string_view strand_separators = "+&";
constexpr std::string_view nucleotide_letters = "ACGUTNRYKMSWBDHVacgutnrykmswbdhv";
/// The families a table's pairs are written in, in order of preference.
constexpr std::array<std::string_view, 4> table_families{"()", "[]", "{}", "<>"};
/// How much of an unreadable line the error message quotes.
constexpr std::size_t quoted_line_length = 40;

using Row = std::vector<std::string>;

bool is_any_of(char c, std::string_view set) { return set.find(c) != std::string_view::npos; }

bool is_letter(char c) { return std::isalpha(static_cast<unsigned char>(c)) != 0; }

std::string trimmed(const std::string& line) {
  const auto is_space = [](unsigned char c) { return std::isspace(c) != 0; };
  const auto first = std::find_if_not(line.begin(), line.end(), is_space);
  const auto last = std::find_if_not(line.rbegin(), std::make_reverse_iterator(first), is_space);
  return {first, last.base()};
}

/// The trimmed, non-blank lines of @p text that are not `#` comments.
std::vector<std::string> content_lines(const std::string& text) {
  std::vector<std::string> lines;
  // A byte-order mark, which some editors put first in a file, is not content.
  std::istringstream stream(text.rfind("\xEF\xBB\xBF", 0) == 0 ? text.substr(3) : text);
  for (std::string raw; std::getline(stream, raw);) {
    std::string line = trimmed(raw);
    if (!line.empty() && line.front() != '#') {
      lines.push_back(std::move(line));
    }
  }
  return lines;
}

Row words_of(const std::string& line) {
  std::istringstream stream(line);
  Row words;
  for (std::string word; stream >> word;) {
    words.push_back(std::move(word));
  }
  return words;
}

/// Whitespace-split lines, without blank, `#` and `>` lines.
std::vector<Row> data_rows(const std::string& text) {
  std::vector<Row> rows;
  for (const std::string& line : content_lines(text)) {
    if (line.front() != '>') {
      rows.push_back(words_of(line));
    }
  }
  return rows;
}

/// @p word as an integer (`[+-]digits`), or nothing. A number too long for
/// `long` saturates: it is a row index or a length, far past any structure.
std::optional<long> integer_of(const std::string& word) {
  const std::size_t start = (word[0] == '+' || word[0] == '-') ? 1 : 0;
  const bool is_digits = word.size() > start &&
                         std::all_of(word.begin() + static_cast<std::ptrdiff_t>(start), word.end(),
                                     [](unsigned char c) { return std::isdigit(c) != 0; });
  if (!is_digits) {
    return std::nullopt;
  }
  try {
    return std::stol(word);
  } catch (const std::out_of_range&) {
    return word[0] == '-' ? std::numeric_limits<long>::min() : std::numeric_limits<long>::max();
  }
}

bool is_sequence(const std::string& word) {
  return std::all_of(word.begin(), word.end(), [](char c) {
    return is_any_of(c, nucleotide_letters) || is_any_of(c, strand_separators);
  });
}

bool is_structure(const std::string& word) {
  const bool has_plain_mark = word.find_first_of("().") != std::string::npos;
  return has_plain_mark && std::all_of(word.begin(), word.end(), [](char c) {
           return is_letter(c) || is_any_of(c, "()[]{}<>") || is_any_of(c, unpaired_marks) ||
                  is_any_of(c, strand_separators);
         });
}

/// Letters in upper case with T written as U, as the editor shows RNA.
std::string as_rna(std::string letters) {
  for (char& letter : letters) {
    letter = static_cast<char>(std::toupper(static_cast<unsigned char>(letter)));
    letter = letter == 'T' ? 'U' : letter;
  }
  return letters;
}

/// The start of @p line for an error message, cut on a character boundary.
std::string quoted_start(const std::string& line) {
  std::size_t cut = std::min(line.size(), quoted_line_length);
  const auto continues_character = [&line](std::size_t at) {
    return (static_cast<unsigned char>(line[at]) & 0xC0U) == 0x80U;
  };
  while (cut > 0 && cut < line.size() && continues_character(cut)) {
    --cut;
  }
  return line.substr(0, cut);
}

std::invalid_argument at_position(const char* what, char c, std::size_t index) {
  return std::invalid_argument(std::string(what) + " '" + c + "' at position " +
                               std::to_string(index + 1));
}

bool crosses(std::pair<int, int> a, std::pair<int, int> b) {
  return (a.first < b.first && b.first < a.second && a.second < b.second) ||
         (b.first < a.first && a.first < b.second && b.second < a.second);
}

/// One row of a table file: its letter and 1-based index and partner. A connectivity table also
/// names the rows before and after along the strand, 0 where the strand ends.
struct TableRow {
  std::string letter;
  long index = 0;
  long partner = 0;
  long before = -1;
  long after = -1;
};

std::string partner_text(const TableRow& row) {
  return "row " + std::to_string(row.index) +
         (row.partner > 0 ? " pairs with " + std::to_string(row.partner) : " is unpaired");
}

/// Renumbers a table from 1 in file order, so a file that starts at another number (a fragment
/// numbered 11 to 16) keeps its pairs. Refuses a number used twice and a partner the file lacks.
void renumber(std::vector<TableRow>& rows) {
  std::map<long, long> position;
  for (std::size_t at = 0; at < rows.size(); ++at) {
    if (!position.emplace(rows[at].index, static_cast<long>(at) + 1).second) {
      throw std::invalid_argument("Two rows are numbered " + std::to_string(rows[at].index));
    }
  }
  for (TableRow& row : rows) {
    if (row.partner > 0 && position.count(row.partner) == 0) {
      throw std::invalid_argument("Row " + std::to_string(row.index) + " pairs with " +
                                  std::to_string(row.partner) + ", which the file does not hold");
    }
  }
  for (const TableRow& row : rows) {
    if (row.partner > 0) {
      const TableRow& other = rows[static_cast<std::size_t>(position.at(row.partner) - 1)];
      if (other.partner != row.index) {
        throw std::invalid_argument("The pairs do not agree: " + partner_text(row) + ", but " +
                                    partner_text(other));
      }
    }
  }
  for (TableRow& row : rows) {
    row.partner = row.partner > 0 ? position.at(row.partner) : 0;
    row.index = position.at(row.index);
  }
}

/// The letter of a table row: a nucleotide letter as written, `N` for a name the alphabet lacks
/// (m6A, PSU, P, -), so what was read can be written as text and read again.
std::string table_letter(const std::string& word) {
  return word.size() == 1 && nucleotide_letters.find(word[0]) != std::string_view::npos ? word
                                                                                        : "N";
}

/// A table's rows as a structure; each pair is taken from its 5' row. A strand ends where a row
/// has no row after it, or the next has none before it.
StructureInput from_table(std::vector<TableRow> rows, std::string name) {
  renumber(rows);
  StructureInput input;
  input.name = std::move(name);
  std::vector<std::pair<int, int>> pairs;
  const long length = static_cast<long>(rows.size());
  for (std::size_t at = 0; at + 1 < rows.size(); ++at) {
    if (rows[at].after == 0 || rows[at + 1].before == 0) {
      input.strand_ends.push_back(static_cast<int>(at));
    }
  }
  for (const TableRow& row : rows) {
    input.sequence += row.letter;
    // Renumbered above, so both ends are rows of the table and the narrowing below is safe.
    if (row.partner > row.index && row.index >= 1 && row.partner <= length) {
      pairs.emplace_back(static_cast<int>(row.index - 1), static_cast<int>(row.partner - 1));
    }
  }
  input.sequence = as_rna(std::move(input.sequence));
  input.structure = pairs_to_dot_bracket(static_cast<int>(rows.size()), std::move(pairs));
  return input;
}

std::string joined(const Row& words, std::size_t from) {
  std::string text;
  for (std::size_t at = from; at < words.size(); ++at) {
    text += (at > from ? " " : "") + words[at];
  }
  return text;
}

std::string lower_extension(const std::string& filename) {
  std::string extension = filename.substr(filename.find_last_of('.') + 1);
  std::transform(extension.begin(), extension.end(), extension.begin(),
                 [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return extension;
}

}  // namespace

std::vector<int> strict_pair_map(const std::string& structure) {
  std::vector<int> pair_map(structure.size(), -1);
  std::vector<std::vector<std::size_t>> open(openers.size());
  for (std::size_t index = 0; index < structure.size(); ++index) {
    const char c = structure[index];
    if (const std::size_t family = openers.find(c); family != std::string_view::npos) {
      open[family].push_back(index);
      continue;
    }
    const std::size_t family = closers.find(c);
    if (family == std::string_view::npos) {
      if (!is_any_of(c, unpaired_marks)) {
        throw at_position("Unexpected character", c, index);
      }
      continue;
    }
    if (open[family].empty()) {
      throw at_position("Unmatched", c, index);
    }
    pair_map[index] = static_cast<int>(open[family].back());
    pair_map[open[family].back()] = static_cast<int>(index);
    open[family].pop_back();
  }
  for (const std::vector<std::size_t>& left : open) {
    if (!left.empty()) {
      throw at_position("Unmatched", structure[left.front()], left.front());
    }
  }
  return pair_map;
}

std::string pairs_to_dot_bracket(int length, std::vector<std::pair<int, int>> pairs) {
  for (std::pair<int, int>& pair : pairs) {
    if (pair.first > pair.second) {
      std::swap(pair.first, pair.second);
    }
  }
  std::sort(pairs.begin(), pairs.end());
  pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());
  std::string structure(static_cast<std::size_t>(std::max(length, 0)), '.');
  std::array<std::vector<std::pair<int, int>>, table_families.size()> placed;
  for (const std::pair<int, int>& pair : pairs) {
    if (pair.first == pair.second || pair.first < 0 || pair.second >= length) {
      continue;
    }
    const auto is_free = [&pair](const std::vector<std::pair<int, int>>& others) {
      return std::none_of(others.begin(), others.end(), [&pair](const std::pair<int, int>& other) {
        return crosses(pair, other);
      });
    };
    const auto family = std::find_if(placed.begin(), placed.end(), is_free);
    if (family == placed.end()) {
      continue;
    }
    family->push_back(pair);
    const std::string_view marks =
        table_families[static_cast<std::size_t>(family - placed.begin())];
    structure[static_cast<std::size_t>(pair.first)] = marks[0];
    structure[static_cast<std::size_t>(pair.second)] = marks[1];
  }
  return structure;
}

namespace {

/// @p text without strand separators, and the last position before each one.
std::pair<std::string, std::vector<int>> without_separators(const std::string& text) {
  std::string chain;
  std::vector<int> ends;
  for (const char symbol : text) {
    if (!is_any_of(symbol, strand_separators)) {
      chain += symbol;
      continue;
    }
    const int end = static_cast<int>(chain.size()) - 1;
    if (end < 0 || (!ends.empty() && ends.back() == end)) {
      throw std::invalid_argument("A strand separator must have nucleotides on both sides");
    }
    ends.push_back(end);
  }
  if (!ends.empty() && ends.back() + 1 == static_cast<int>(chain.size())) {
    throw std::invalid_argument("A strand separator must have nucleotides on both sides");
  }
  return {chain, ends};
}

}  // namespace

Strands split_strands(const std::string& structure, const std::string& sequence) {
  auto [chain, strand_ends] = without_separators(structure);
  auto [letters, sequence_ends] = without_separators(sequence);
  if (!sequence_ends.empty() && sequence_ends != strand_ends) {
    throw std::invalid_argument(
        "The sequence's strands do not end where the structure's strands do");
  }
  return {std::move(chain), std::move(letters), std::move(strand_ends)};
}

StructureInput parse_structure_text(const std::string& text) {
  StructureInput input;
  bool has_name = false;
  for (const std::string& line : content_lines(text)) {
    if (line.front() == '>') {
      if (!input.structure.empty()) {
        throw std::invalid_argument(
            "The text holds several records (a second '>' line after a structure); give one at a "
            "time");
      }
      input.name = has_name ? input.name : trimmed(line.substr(1));
      has_name = true;
      continue;
    }
    // A line written in groups ("GGG AAA CCC") or holding a sequence and its
    // structure side by side is read whole; otherwise only its first word
    // counts, as with RNAfold's "(((...))) (-3.20)".
    Row words = words_of(line);
    const bool in_groups = std::all_of(words.begin(), words.end(), is_sequence) ||
                           std::all_of(words.begin(), words.end(), is_structure);
    const bool side_by_side = words.size() == 2 && is_sequence(words[0]) &&
                              is_structure(words[1]) && words[0].size() == words[1].size();
    if (!in_groups && !side_by_side) {
      words.resize(1);
    }
    for (const std::string& word : words) {
      if (is_sequence(word)) {
        input.sequence += as_rna(word);
      } else if (is_structure(word)) {
        input.structure += word;
      } else {
        throw std::invalid_argument("Cannot read line: \"" + quoted_start(line) + "\"");
      }
    }
  }
  if (input.structure.empty()) {
    throw std::invalid_argument("No dot-bracket structure found");
  }
  Strands strands = split_strands(input.structure, input.sequence);
  input.structure = std::move(strands.structure);
  input.sequence = std::move(strands.sequence);
  input.strand_ends = std::move(strands.strand_ends);
  if (!input.sequence.empty() && input.sequence.size() != input.structure.size()) {
    throw std::invalid_argument("Sequence has " + std::to_string(input.sequence.size()) +
                                " letters but the structure has " +
                                std::to_string(input.structure.size()) + " positions");
  }
  return input;
}

StructureInput parse_ct(const std::string& text) {
  const std::vector<Row> rows = data_rows(text);
  const std::optional<long> length = rows.empty() ? std::nullopt : integer_of(rows[0][0]);
  if (!length) {
    throw std::invalid_argument("The connectivity table has no length on its first line");
  }
  std::vector<TableRow> table;
  for (std::size_t at = 1; at < rows.size() && static_cast<long>(table.size()) < *length; ++at) {
    const Row& row = rows[at];
    const std::optional<long> index = row.size() < 6 ? std::nullopt : integer_of(row[0]);
    const std::optional<long> partner = row.size() < 6 ? std::nullopt : integer_of(row[4]);
    if (index && partner) {
      table.push_back({table_letter(row[1]), *index, *partner, integer_of(row[2]).value_or(-1),
                       integer_of(row[3]).value_or(-1)});
    }
  }
  if (table.empty()) {
    throw std::invalid_argument("The connectivity table has no rows");
  }
  return from_table(table, joined(rows[0], 1));
}

StructureInput parse_bpseq(const std::string& text) {
  std::vector<TableRow> table;
  for (const Row& row : data_rows(text)) {
    const std::optional<long> index = row.size() < 3 ? std::nullopt : integer_of(row[0]);
    const std::optional<long> partner = row.size() < 3 ? std::nullopt : integer_of(row[2]);
    // Any one letter is a nucleotide (a modified one too); a row is told from other lines by its
    // two numbers.
    const bool has_letter = row.size() >= 3 && row[1].size() == 1 &&
                            (row[1] == "-" || std::isalpha(static_cast<unsigned char>(row[1][0])));
    if (index && partner && has_letter) {
      table.push_back({table_letter(row[1]), *index, *partner});
    }
  }
  if (table.empty()) {
    throw std::invalid_argument("The .bpseq file has no rows");
  }
  return from_table(table, "");
}

StructureInput parse_structure_file(const std::string& text, const std::string& filename) {
  const std::string extension = lower_extension(filename);
  if (extension == "ct") {
    return parse_ct(text);
  }
  if (extension == "bpseq") {
    return parse_bpseq(text);
  }
  try {
    return parse_structure_text(text);
  } catch (const std::invalid_argument&) {
    // Not dot-bracket: a table under another file ending. Text that starts like a table (a number
    // first) reports what is wrong with the table; any other reports the dot-bracket error.
    const std::vector<Row> rows = data_rows(text);
    const bool tabular = !rows.empty() && integer_of(rows[0][0]).has_value();
    // A connectivity table's rows have six columns; a .bpseq file's have three.
    const bool is_ct = rows.size() > 1 && rows[1].size() >= 6;
    std::exception_ptr why;
    for (const auto& [parse, own] : {std::pair{parse_ct, is_ct}, std::pair{parse_bpseq, !is_ct}}) {
      try {
        return parse(text);
      } catch (const std::invalid_argument&) {
        why = own ? std::current_exception() : why;
      }
    }
    if (tabular) {
      std::rethrow_exception(why);
    }
    throw;
  }
}

}  // namespace rna_layout::io
