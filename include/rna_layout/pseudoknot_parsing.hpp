#pragma once

/**
 * @file pseudoknot_parsing.hpp
 * @brief Multi-bracket dot-bracket parsing and stacked-run stem grouping for
 *        the pseudoknot tier. Port of `rna_draw/layout/pseudoknot/parsing.py`.
 *
 * This is the only place the pseudoknot tier reads `[]{}<>` as base pairs;
 * every other tier sees the `()`-only view (`make_pair_map`).
 */

#include <string>
#include <utility>
#include <vector>

namespace rna_layout::pseudoknot {

/// A base pair `(i, j)`, `i < j`.
using Pair = std::pair<int, int>;

/**
 * A maximal run of stacked base pairs (one helix). Mirrors `Stem`: rung `k`
 * (`0 <= k < length`) pairs `i + k` with `j - k`.
 */
struct Stem {
  int i = 0;
  int j = 0;
  int length = 0;

  /// Every base pair of the stem, outermost rung first.
  [[nodiscard]] std::vector<Pair> pairs() const;
};

[[nodiscard]] bool operator==(const Stem& lhs, const Stem& rhs);

/**
 * Every base pair across the four bracket families. Mirrors `parse_all_pairs`.
 *
 * @return Every `(i, j)`, `i < j`, sorted by `i`; unmatched brackets stay unpaired.
 * @throws std::invalid_argument With Python's `ValueError` message if
 *     @p structure has a character outside `.()[]{}<>`.
 */
[[nodiscard]] std::vector<Pair> parse_all_pairs(const std::string& structure);

/**
 * Group pairs into maximal stacked runs: `(i, j)` and `(i + 1, j - 1)` join
 * one stem whatever their bracket family. Mirrors `group_stems`.
 *
 * @param pairs Base pairs, each `i < j`, every index in at most one pair.
 * @return One stem per run, sorted by `i`.
 */
[[nodiscard]] std::vector<Stem> group_stems(std::vector<Pair> pairs);

/// Every pair of every stem, in stem order then outermost first. Mirrors `stem_pairs`.
[[nodiscard]] std::vector<Pair> stem_pairs(const std::vector<Stem>& stems);

/**
 * A `()`-only dot-bracket string of length @p n from non-crossing pairs.
 * Mirrors `nested_secstruct`; `make_pair_map` of the result reproduces
 * @p retained_pairs.
 */
[[nodiscard]] std::string nested_secstruct(int n, const std::vector<Pair>& retained_pairs);

}  // namespace rna_layout::pseudoknot
