/**
 * @file pseudoknot_parsing.cpp
 * @brief Implements `pseudoknot_parsing.hpp`, following
 *        `rna_draw/layout/pseudoknot/parsing.py`.
 */

#include "rna_layout/pseudoknot_parsing.hpp"

#include <algorithm>
#include <set>
#include <stdexcept>

#include "rna_layout/pair_table.hpp"

namespace rna_layout::pseudoknot {

namespace {

/// Python's `repr` of a one-character string (`'a'`, `"'"`, `'\\'`).
std::string python_char_repr(char symbol) {
  if (symbol == '\'') {
    return "\"'\"";
  }
  if (symbol == '\\') {
    return "'\\\\'";
  }
  return std::string("'") + symbol + "'";
}

/// `ValueError` unless every character is `.` or a bracket.
void reject_unsupported_characters(const std::string& structure) {
  const std::string allowed = std::string(".") + all_bracket_families;
  std::set<char> bad;
  for (const char symbol : structure) {
    if (allowed.find(symbol) == std::string::npos) {
      bad.insert(symbol);
    }
  }
  if (bad.empty()) {
    return;
  }
  std::string listed;
  for (const char symbol : bad) {
    listed += (listed.empty() ? "" : ", ") + python_char_repr(symbol);
  }
  throw std::invalid_argument("secstruct contains unsupported character(s): [" + listed + "]");
}

}  // namespace

std::vector<Pair> Stem::pairs() const {
  std::vector<Pair> out;
  out.reserve(static_cast<std::size_t>(length));
  for (int k = 0; k < length; ++k) {
    out.emplace_back(i + k, j - k);
  }
  return out;
}

bool operator==(const Stem& lhs, const Stem& rhs) {
  return lhs.i == rhs.i && lhs.j == rhs.j && lhs.length == rhs.length;
}

std::vector<Pair> parse_all_pairs(const std::string& structure) {
  reject_unsupported_characters(structure);
  // Each family stack-matched on its own, as `_parse_one_type` does.
  const std::vector<int> pair_map = bracket_pair_map(structure);
  std::vector<Pair> pairs;
  for (int i = 0; i < static_cast<int>(pair_map.size()); ++i) {
    if (pair_map[i] > i) {
      pairs.emplace_back(i, pair_map[i]);
    }
  }
  return pairs;
}

std::vector<Stem> group_stems(std::vector<Pair> pairs) {
  std::sort(pairs.begin(), pairs.end());
  int size = 0;
  for (const auto& [i, j] : pairs) {
    size = std::max(size, j + 1);
  }
  std::vector<int> partner(static_cast<std::size_t>(size), -1);  // Python's `dict(pairs)`
  for (const auto& [i, j] : pairs) {
    partner[i] = j;
  }
  std::vector<bool> used(static_cast<std::size_t>(size), false);
  std::vector<Stem> stems;
  for (const auto& [start_i, start_j] : pairs) {
    if (used[start_i]) {
      continue;
    }
    Stem stem{start_i, start_j, 0};
    for (int i = start_i, j = start_j; i < size && partner[i] == j; ++i, --j) {
      used[i] = true;
      ++stem.length;
    }
    stems.push_back(stem);
  }
  return stems;
}

std::vector<Pair> stem_pairs(const std::vector<Stem>& stems) {
  std::vector<Pair> out;
  for (const Stem& stem : stems) {
    const std::vector<Pair> rungs = stem.pairs();
    out.insert(out.end(), rungs.begin(), rungs.end());
  }
  return out;
}

std::string nested_secstruct(int n, const std::vector<Pair>& retained_pairs) {
  std::string out(static_cast<std::size_t>(n), '.');
  for (const auto& [i, j] : retained_pairs) {
    out[i] = '(';
    out[j] = ')';
  }
  return out;
}

}  // namespace rna_layout::pseudoknot
