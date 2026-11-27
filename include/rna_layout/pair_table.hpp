#pragma once

/**
 * @file pair_table.hpp
 * @brief Owns the dot-bracket -> pair-table conversion, replacing the
 *        vendored `vrna_ptable` dependency (`vrna_compat.c`).
 */

#include <string>
#include <vector>

namespace rna_layout {

/**
 * Convert a well-nested `"()."`-only dot-bracket structure into a
 * 1-indexed pair table: `result[0]` is the sequence length, and
 * `result[i]` (`1 <= i <= length`) is `i`'s 1-indexed partner, or `0` if
 * `i` is unpaired.
 *
 * Ported from `vrna_ptable`/`extract_pairs`
 * (`vendor/vrna_compat.c`, itself a faithful copy of ViennaRNA 2.7.0's
 * `structure_pairtable.c`), restricted to the round-bracket alphabet
 * `"()."` this port supports (no `vrna_pt_pk_get`/angle/curly/square
 * variants -- pseudoknots are out of scope for `rna_layout`, matching
 * `rna_draw.layout.base.is_pseudoknot_free`).
 *
 * @param dot_bracket A `"()."`-only secondary structure string.
 * @return The 1-indexed pair table described above, size
 *     `dot_bracket.size() + 1`.
 * @throws std::invalid_argument If @p dot_bracket contains a character
 *     outside `"()."`, or its parentheses are unbalanced.
 */
[[nodiscard]] std::vector<int> make_pair_table(const std::string& dot_bracket);

/**
 * Convert a well-nested `"()."`-only dot-bracket structure into a
 * 0-indexed pair map: entry `i` is `i`'s partner, or `-1` if unpaired.
 * Mirrors `rna_draw.render_rna.get_pairmap_from_secstruct`, the layout
 * the Python layout tiers (and the overlap checker) take.
 *
 * @param dot_bracket A `"()."`-only secondary structure string.
 * @return The pair map, size `dot_bracket.size()`.
 * @throws std::invalid_argument Same contract as make_pair_table.
 */
[[nodiscard]] std::vector<int> make_pair_map(const std::string& dot_bracket);

/// Every bracket family `bracket_pair_map` reads by default (pseudoknot notation).
inline constexpr const char* all_bracket_families = "()[]{}<>";

/**
 * Lenient 0-indexed pair map over the bracket families in @p families
 * (consecutive opener/closer characters, e.g. `"()[]"`): each family is
 * stack-matched on its own, unmatched brackets and every other character
 * stay unpaired (`-1`). Mirrors
 * `rna_draw.layout.pseudoknot.parsing.parse_all_pairs`; never throws.
 *
 * @param structure Dot-bracket string, possibly pseudoknotted or unbalanced.
 * @param families  Opener/closer character pairs to read.
 * @return The pair map, size `structure.size()`.
 */
[[nodiscard]] std::vector<int> bracket_pair_map(const std::string& structure,
                                                const std::string& families = all_bracket_families);

}  // namespace rna_layout
