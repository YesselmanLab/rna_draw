#pragma once

/**
 * @file reactivity_io.hpp
 * @brief Reading reactivity (SHAPE/DMS) tables and fitting them to a structure.
 *
 * The one reader behind the web editor (`bindings_wasm.cpp`) and Python
 * (`rna_draw.reactivity`), so a data file loads the same everywhere. The
 * contract: a value reaches a nucleotide only through an explicit index
 * column, or by line order with an exact length match; a file that does not
 * fit is refused, never truncated, padded or re-based by guess.
 *
 * A file's indices can be cross-checked only when it has a letter column and
 * the structure has a sequence. Otherwise an off-by-one file of the right
 * length is not caught, and callers must not claim more checking than that.
 *
 * Every function throws `std::invalid_argument` with a message meant for the
 * user. The wording is the Python loader's, down to how it quotes text, since
 * the frozen Python results (`web/src/io/format_fixtures.json`) hold it there.
 */

#include <map>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace rna_layout::io {

/// A column chosen by 0-based position or by its header name.
using ColumnRef = std::variant<int, std::string>;

/// Column roles and reading choices; a field left empty is sniffed from the file.
struct ColumnSpec {
  std::optional<ColumnRef> index;
  std::optional<ColumnRef> value;
  std::optional<ColumnRef> error;
  std::optional<ColumnRef> sequence;  ///< The column of nucleotide letters.
  std::string delimiter;              ///< A separator, or `"whitespace"`; empty to sniff.
  std::optional<bool> has_header;
  std::optional<int> base;  ///< Number of the file's first nucleotide: 0 or 1.
};

/**
 * A file as read, keyed by its own indices: which nucleotide an index means
 * depends on the structure's length, so that waits for `align_to_structure`.
 */
struct ReactivityData {
  std::map<long long, double> values;  ///< `NaN` where the file marks a value missing.
  std::map<long long, double> errors;  ///< Standard errors, for rows that have one.
  std::map<long long, std::string> letters;
  /// What the reader decided: columns by position, and the base when the file alone proves it.
  ColumnSpec resolved;
  /// True for a single-column file: its keys are line order from 0, not indices.
  bool is_in_line_order = false;
  std::vector<std::string> warnings;
};

/// A file fitted to one structure.
struct Alignment {
  std::vector<double> values;  ///< One per nucleotide; `NaN` where there is no measurement.
  std::vector<std::string> warnings;
};

/**
 * Read a reactivity table: tab, comma, semicolon or space separated, with or
 * without a header row, columns found by header name or by content. Blank
 * lines and lines starting with `#`, `//` or `@` are skipped.
 *
 * @param text   The file's contents.
 * @param spec   Choices that override the sniffing.
 * @param source Name shown in error messages.
 * @return The table, keyed by the file's own indices.
 * @throws std::invalid_argument When the text cannot be understood: no data,
 *     ragged rows, a field that is not a number, columns that cannot be told
 *     apart, or a repeated index.
 */
[[nodiscard]] ReactivityData parse_reactivity(const std::string& text, const ColumnSpec& spec = {},
                                              const std::string& source = "<string>");

/**
 * Fit @p data to a structure of @p length nucleotides.
 *
 * @param data     A table from `parse_reactivity`.
 * @param length   The structure's nucleotide count.
 * @param sequence The structure's sequence, checked against the file's letter
 *     column when both exist; empty for none.
 * @return One value per nucleotide, and the reader's warnings followed by the fit's.
 * @throws std::invalid_argument When the file does not fit: wrong length, an
 *     unresolvable or wrong base, a sequence disagreement, or no values at all.
 */
[[nodiscard]] Alignment align_to_structure(const ReactivityData& data, int length,
                                           const std::string& sequence = "");

}  // namespace rna_layout::io
