#pragma once

/**
 * @file structure_io.hpp
 * @brief Reading secondary-structure text: dot-bracket / FASTA,
 *        connectivity tables (.ct) and .bpseq.
 *
 * The one reader behind the web editor (`bindings_wasm.cpp`) and Python
 * (`rna_draw.io_formats`), so a file opens the same everywhere. Every
 * function throws `std::invalid_argument` with a message meant for the user.
 */

#include <string>
#include <utility>
#include <vector>

namespace rna_layout::io {

/// A structure as read; `name` and `sequence` are empty when the text has none.
struct StructureInput {
  std::string name;
  std::string sequence;  ///< Upper case, with T written as U.
  std::string structure;
  /// Last nucleotide of every strand but the final one (0-based, ascending).
  std::vector<int> strand_ends;
};

/**
 * 0-indexed pair map of a dot-bracket string in full notation: the families
 * `()[]{}<>` and `Aa`..`Zz` each pair within themselves, and `.,:-_~` are
 * unpaired. Unlike `bracket_pair_map` this rejects bad input, naming the
 * 1-based position, so the editor can tell the user where the text is wrong.
 *
 * @throws std::invalid_argument On an unmatched bracket or any other character.
 */
[[nodiscard]] std::vector<int> strict_pair_map(const std::string& structure);

/**
 * @p pairs (0-based, either order) as a dot-bracket string of length @p length.
 * Each pair goes to the first of `()[]{}<>` holding no pair it crosses; a pair
 * that crosses one in all four, a repeat, a self-pair and a pair outside the
 * structure are left out.
 */
[[nodiscard]] std::string pairs_to_dot_bracket(int length, std::vector<std::pair<int, int>> pairs);

/// A structure of one or more strands, written as one chain.
struct Strands {
  std::string structure;  ///< Without the strand separators.
  std::string sequence;   ///< Without them too; empty when none was given.
  /// Last nucleotide of every strand but the final one (0-based, ascending).
  std::vector<int> strand_ends;
};

/**
 * Split dot-parens-plus notation: a `+` or `&` in @p structure separates two
 * strands and is not a nucleotide. @p sequence may carry the same separators
 * or none.
 *
 * @throws std::invalid_argument On an empty strand, or a sequence whose
 *     separators are not where the structure's are.
 */
[[nodiscard]] Strands split_strands(const std::string& structure, const std::string& sequence = "");

/**
 * Read `.dbn` / FASTA-like text: an optional `>name` line, sequence lines and
 * dot-bracket lines in any order (wrapped lines are joined). Text after the
 * first word of a line is dropped, e.g. RNAfold's trailing energy. A `+` or
 * `&` separates strands, as in `split_strands`.
 *
 * @throws std::invalid_argument On an unreadable line, no structure, an empty
 *     strand, or a sequence whose length or strands differ from the structure's.
 */
[[nodiscard]] StructureInput parse_structure_text(const std::string& text);

/**
 * Read a connectivity table: a header `length [name]`, then rows
 * `index base prev next partner ...` (1-based, partner 0 = unpaired). Only the
 * first `length` rows are read: some files hold several structures.
 */
[[nodiscard]] StructureInput parse_ct(const std::string& text);

/// Read `.bpseq`: rows `index base partner` (1-based, partner 0 = unpaired).
[[nodiscard]] StructureInput parse_bpseq(const std::string& text);

/**
 * Read a structure file by the extension of @p filename (`.ct`, `.bpseq`,
 * anything else as dot-bracket / FASTA). A mislabeled table is still read
 * when the text is one; if nothing reads it, the dot-bracket error is thrown.
 */
[[nodiscard]] StructureInput parse_structure_file(const std::string& text,
                                                  const std::string& filename);

}  // namespace rna_layout::io
