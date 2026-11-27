/**
 * @file pair_table.cpp
 * @brief Implements `make_pair_table`, `make_pair_map` and `bracket_pair_map`
 *        (`pair_table.hpp`).
 */

#include "rna_layout/pair_table.hpp"

#include <stdexcept>

namespace rna_layout {

std::vector<int> make_pair_table(const std::string& dot_bracket) {
  std::vector<int> pair_table(dot_bracket.size() + 1, 0);
  pair_table[0] = static_cast<int>(dot_bracket.size());

  std::vector<int> open_stack;
  open_stack.reserve(dot_bracket.size());

  for (std::size_t index = 0; index < dot_bracket.size(); ++index) {
    const char base = dot_bracket[index];
    const int position = static_cast<int>(index) + 1;  // 1-indexed, matching vrna_ptable

    if (base == '(') {
      open_stack.push_back(position);
    } else if (base == ')') {
      if (open_stack.empty()) {
        throw std::invalid_argument("unbalanced structure: an unmatched ')' at position " +
                                    std::to_string(position));
      }
      const int partner = open_stack.back();
      open_stack.pop_back();
      pair_table[position] = partner;
      pair_table[partner] = position;
    } else if (base != '.') {
      throw std::invalid_argument(
          "structure contains a character outside \"().\": not well-nested dot-bracket input");
    }
  }

  if (!open_stack.empty()) {
    throw std::invalid_argument("unbalanced structure: an unmatched '(' would never close");
  }
  return pair_table;
}

std::vector<int> make_pair_map(const std::string& dot_bracket) {
  const std::vector<int> pair_table = make_pair_table(dot_bracket);
  std::vector<int> pair_map(dot_bracket.size(), -1);
  for (std::size_t index = 0; index < pair_map.size(); ++index) {
    const int partner = pair_table[index + 1];  // 1-indexed, 0 = unpaired
    if (partner != 0) {
      pair_map[index] = partner - 1;
    }
  }
  return pair_map;
}

std::vector<int> bracket_pair_map(const std::string& structure, const std::string& families) {
  std::vector<int> pair_map(structure.size(), -1);
  for (std::size_t family = 0; family + 1 < families.size(); family += 2) {
    const char opener = families[family];
    const char closer = families[family + 1];
    std::vector<int> open;
    for (int index = 0; index < static_cast<int>(structure.size()); ++index) {
      if (structure[index] == opener) {
        open.push_back(index);
      } else if (structure[index] == closer && !open.empty()) {
        pair_map[index] = open.back();
        pair_map[open.back()] = index;
        open.pop_back();
      }
    }
  }
  return pair_map;
}

}  // namespace rna_layout
