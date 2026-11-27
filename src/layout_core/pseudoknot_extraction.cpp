/**
 * @file pseudoknot_extraction.cpp
 * @brief Implements `pseudoknot_extraction.hpp`, following
 *        `rna_draw/layout/pseudoknot/extraction.py`.
 */

#include "rna_layout/pseudoknot_extraction.hpp"

#include <algorithm>
#include <set>

namespace rna_layout::pseudoknot {

namespace {

using ConflictGraph = std::vector<std::set<int>>;

/// `_conflict_graph`: `conflict[k]` is every stem index crossing stem `k`.
ConflictGraph conflict_graph(const std::vector<Stem>& stems) {
  ConflictGraph conflict(stems.size());
  for (std::size_t a = 0; a < stems.size(); ++a) {
    for (std::size_t b = a + 1; b < stems.size(); ++b) {
      if (stems_cross(stems[a], stems[b])) {
        conflict[a].insert(static_cast<int>(b));
        conflict[b].insert(static_cast<int>(a));
      }
    }
  }
  return conflict;
}

/// `_BranchState`: the search's shared accumulators.
struct BranchState {
  const std::vector<Stem>* stems;
  const ConflictGraph* conflict;
  int best_value = 0;
  std::set<int> best_chosen;
};

/// `_branch`: exclude-then-include search with a weight-sum bound. Depth is
/// at most `cover_limit` (22), so recursion is safe here.
void branch(const std::vector<int>& remaining, std::set<int>& chosen, int value,
            BranchState& state) {
  if (value > state.best_value) {
    state.best_value = value;
    state.best_chosen = chosen;
  }
  if (remaining.empty()) {
    return;
  }
  int bound = value;
  for (const int idx : remaining) {
    bound += (*state.stems)[idx].length;
  }
  if (bound <= state.best_value) {
    return;
  }
  const int node = remaining.front();
  const std::vector<int> rest(remaining.begin() + 1, remaining.end());
  branch(rest, chosen, value, state);

  std::vector<int> non_conflicting;
  for (const int idx : rest) {
    if ((*state.conflict)[node].count(idx) == 0) {
      non_conflicting.push_back(idx);
    }
  }
  chosen.insert(node);
  branch(non_conflicting, chosen, value + (*state.stems)[node].length, state);
  chosen.erase(node);
}

/// `_mwis_exact`: heaviest stems first (stable, as Python's `sorted`).
std::set<int> mwis_exact(const std::vector<Stem>& stems, const ConflictGraph& conflict,
                         std::vector<int> involved) {
  std::stable_sort(involved.begin(), involved.end(),
                   [&stems](int a, int b) { return stems[a].length > stems[b].length; });
  BranchState state{&stems, &conflict};
  std::set<int> chosen;
  branch(involved, chosen, 0, state);
  return state.best_chosen;
}

/**
 * `_mwis_greedy`: drop the stem of highest degree (ties: shortest) until
 * nothing crosses. Remaining ties go to the lowest index; Python takes the
 * first in its set's hash order, which is ascending for small indices (the
 * corpus never reaches this path: at most 9 involved stems).
 */
std::set<int> mwis_greedy(const std::vector<Stem>& stems, const ConflictGraph& conflict,
                          const std::vector<int>& involved) {
  std::set<int> remaining(involved.begin(), involved.end());
  while (true) {
    int drop = -1;
    int drop_degree = 0;
    for (const int idx : remaining) {
      int degree = 0;
      for (const int other : conflict[idx]) {
        degree += static_cast<int>(remaining.count(other));
      }
      const bool beats = degree > drop_degree || (degree == drop_degree && drop >= 0 &&
                                                  stems[idx].length < stems[drop].length);
      if (degree > 0 && beats) {
        drop = idx;
        drop_degree = degree;
      }
    }
    if (drop < 0) {
      return remaining;
    }
    remaining.erase(drop);
  }
}

}  // namespace

bool stems_cross(const Stem& a, const Stem& b) {
  return (a.i < b.i && b.i < a.j && a.j < b.j) || (b.i < a.i && a.i < b.j && b.j < a.j);
}

NestedSplit max_nested_subset(const std::vector<Stem>& stems, int cover_limit) {
  const ConflictGraph conflict = conflict_graph(stems);
  std::vector<int> involved;
  std::set<int> retained_idx;
  for (std::size_t idx = 0; idx < stems.size(); ++idx) {
    if (conflict[idx].empty()) {
      retained_idx.insert(static_cast<int>(idx));
    } else {
      involved.push_back(static_cast<int>(idx));
    }
  }
  const std::set<int> kept = static_cast<int>(involved.size()) <= cover_limit
                                 ? mwis_exact(stems, conflict, involved)
                                 : mwis_greedy(stems, conflict, involved);
  retained_idx.insert(kept.begin(), kept.end());

  NestedSplit split;
  for (std::size_t idx = 0; idx < stems.size(); ++idx) {
    auto& side = retained_idx.count(static_cast<int>(idx)) > 0 ? split.retained : split.crossing;
    side.push_back(stems[idx]);
  }
  return split;
}

}  // namespace rna_layout::pseudoknot
