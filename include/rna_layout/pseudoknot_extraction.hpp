#pragma once

/**
 * @file pseudoknot_extraction.hpp
 * @brief Split parsed stems into a maximum-weight nested subset (laid out as
 *        a tree) and the crossing stems (the pseudoknot). Port of
 *        `rna_draw/layout/pseudoknot/extraction.py`.
 *
 * Maximum Weight Independent Set on the stem-crossing conflict graph, exact
 * by branch-and-bound over the stems that cross anything (the corpus has at
 * most 9 such stems; Python's docstring cites 7 over 316 structures), with a
 * greedy max-degree removal above `exact_cover_limit`.
 */

#include <vector>

#include "rna_layout/pseudoknot_parsing.hpp"

namespace rna_layout::pseudoknot {

/// `EXACT_COVER_LIMIT`: the most crossing-involved stems branch-and-bound takes on.
inline constexpr int exact_cover_limit = 22;

/// Result of `max_nested_subset`.
struct NestedSplit {
  std::vector<Stem> retained;  ///< Pairwise non-crossing, maximum total pair count.
  std::vector<Stem> crossing;  ///< Every other stem, in input order.
};

/// Whether the outer pairs of @p a and @p b interleave. Mirrors `stems_cross`.
[[nodiscard]] bool stems_cross(const Stem& a, const Stem& b);

/**
 * Split @p stems into a maximum-weight nested subset and the crossing rest.
 * Mirrors `max_nested_subset`.
 *
 * @param stems       Every stem of the structure (`group_stems`).
 * @param cover_limit Above this many crossing-involved stems the greedy
 *     fallback replaces the exact search (Python's module constant, a
 *     parameter so the tests can force the greedy path).
 * @return `retained` in input order, `crossing` in input order.
 */
[[nodiscard]] NestedSplit max_nested_subset(const std::vector<Stem>& stems,
                                            int cover_limit = exact_cover_limit);

}  // namespace rna_layout::pseudoknot
