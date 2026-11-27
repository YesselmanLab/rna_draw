#pragma once

/**
 * @file structure_tree.hpp
 * @brief Loop/branch decomposition of a pseudoknot-free structure. Port of
 *        `rna_draw/layout/structure_tree.py`.
 *
 * A topological view only (no coordinates): which contiguous index slice a
 * branch owns, and which loop and child branches two nucleotides share
 * (their lowest common ancestor). The post-pass (`postpass.hpp`) generates
 * its candidate moves from this tree, so loop creation order, member order
 * and child order are IDENTICAL to Python's -- the golden fixtures
 * (`tests/resources/golden_port/structure_tree.json`) pin them.
 *
 * Python builds loops by recursive descent and appends each loop when it
 * CLOSES (post-order), so the exterior loop is the LAST entry of `loops`.
 * The C++ descent uses an explicit stack (a 3,995-nt rRNA nests more than
 * a thousand pairs deep, beyond a WASM call stack) with the same order.
 */

#include <optional>
#include <utility>
#include <vector>

namespace rna_layout::structure_tree {

/// A base pair `(i, j)`, `i < j`.
using Pair = std::pair<int, int>;

/// A stem, and everything nested inside it, hanging off a loop. Mirrors `Branch`.
struct Branch {
  Pair closing_pair;
  int start = 0;  ///< First owned index (equals `closing_pair.first`).
  int end = 0;    ///< Last owned index (equals `closing_pair.second`).
};

[[nodiscard]] bool operator==(const Branch& lhs, const Branch& rhs);

/**
 * The flat ring of nucleotides directly inside a closing pair. Mirrors `Loop`.
 *
 * `members` is in structure order: the closing pair's own indices first and
 * last (if any), every unpaired nucleotide directly in the loop, and the
 * first index of each child branch.
 */
struct Loop {
  std::optional<Pair> closing_pair;  ///< `nullopt` = exterior loop.
  std::vector<int> members;
  std::vector<Branch> children;
};

/// The full loop/branch decomposition. Mirrors `StructureTree`.
struct StructureTree {
  /// Every loop in Python's creation (post-order close) order; exterior last.
  std::vector<Loop> loops;
  /// `enclosing_pairs[k]`: pairs whose range contains `k`, outermost first;
  /// a pair endpoint's own pair is its innermost (last) entry.
  std::vector<std::vector<Pair>> enclosing_pairs;
  /// `loop_by_opener[i]`: index into `loops` of the loop closed by the pair
  /// opening at `i`, or `-1`. Replaces Python's `loop_by_closing_pair` dict.
  std::vector<int> loop_by_opener;

  /// The exterior loop (`loops.back()`).
  [[nodiscard]] const Loop& exterior() const;

  /**
   * The loop closed by @p closing (`nullopt` = exterior).
   *
   * @throws std::out_of_range If no loop is closed by @p closing (Python's
   *     `KeyError`).
   */
  [[nodiscard]] const Loop& loop_for(const std::optional<Pair>& closing) const;
};

/**
 * Build the loop/branch tree of a pseudoknot-free structure.
 *
 * @param pair_map Entry `i` is `i`'s partner or `-1` (see `make_pair_map`).
 * @return The tree; an empty @p pair_map gives a lone empty exterior loop.
 * @throws std::invalid_argument If @p pair_map is not well-nested (Python
 *     assumes this and would loop or mis-build; the port refuses instead).
 */
[[nodiscard]] StructureTree build_structure_tree(const std::vector<int>& pair_map);

/**
 * Walk a run of consecutive stacked pairs to the loop that branches.
 *
 * A loop is a pure stack continuation when it has exactly one child and
 * exactly three members (`[i, child.start, j]`).
 *
 * @param tree       The tree containing @p start_pair.
 * @param start_pair The outermost pair of the stem to walk.
 * @return `(depth, loop)`: stacked-pair count and the first real branch
 *     point (hairpin, interior loop/bulge or multiloop).
 * @throws std::out_of_range If @p start_pair closes no loop.
 */
[[nodiscard]] std::pair<int, const Loop*> collapse_stem(const StructureTree& tree, Pair start_pair);

/**
 * Centroid of @p members at their current coordinates. Mirrors `loop_center`
 * (left-to-right sum, then one division, for bit parity).
 *
 * @return `(cx, cy)`.
 * @throws std::invalid_argument If @p members is empty.
 */
[[nodiscard]] std::pair<double, double> loop_center(const std::vector<int>& members,
                                                    const std::vector<double>& x,
                                                    const std::vector<double>& y);

/// Result of `lca_loop_and_branches`.
struct LcaResult {
  const Loop* loop = nullptr;       ///< The lowest common ancestor loop.
  std::optional<Branch> branch_a;   ///< Side A's child branch, or bare member.
  std::optional<Branch> branch_b;   ///< Side B's child branch, or bare member.
};

/**
 * Lowest common ancestor loop of two nucleotides, plus the child branch of
 * that loop each side diverges into. Mirrors `lca_loop_and_branches`; an
 * index outside the structure has an empty enclosing stack (Python's
 * `dict.get(k, [])`).
 */
[[nodiscard]] LcaResult lca_loop_and_branches(const StructureTree& tree, int ka, int kb);

}  // namespace rna_layout::structure_tree
