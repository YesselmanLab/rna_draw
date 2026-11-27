#pragma once

// Shared ctest helpers for the five `constructive_*_test.cpp` files: the
// failure counter, the synthetic structure builders of
// `tests/test_constructive_{geometry,engine}.py`, a random well-nested
// structure generator (`tests/conftest.py::random_structure`'s rule, on a
// C++ RNG -- the structures differ from Python's, the properties do not)
// and the checker gate. Golden parity lives in
// `tests/test_constructive_parity.py`.

#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/pair_table.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::test {

inline int g_failures = 0;

inline void expect_true(bool condition, const std::string& what) {
  if (!condition) {
    std::cerr << "FAIL " << what << "\n";
    ++g_failures;
  }
}

/// Print the summary and return the process exit code.
inline int report(const char* test_name) {
  if (g_failures > 0) {
    std::cerr << g_failures << " failure(s)\n";
    return 1;
  }
  std::cout << test_name << ": all checks passed\n";
  return 0;
}

inline std::string repeat(const std::string& unit, int count) {
  std::string out;
  for (int k = 0; k < count; ++k) {
    out += unit;
  }
  return out;
}

/// `make_multiloop`: @p degree hairpins of @p hairpin_depth pairs in one closing pair.
inline std::string make_multiloop(int degree, int hairpin_depth, int loop_size = 3) {
  const std::string hairpin = std::string(hairpin_depth, '(') + std::string(loop_size, '.') +
                              std::string(hairpin_depth, ')');
  return "(" + repeat(hairpin, degree) + ")";
}

/// `make_bulge_chain`.
inline std::string make_bulge_chain(int levels, int n_before = 1, int n_after = 0,
                                    int loop_size = 3) {
  return "(" + repeat(std::string(n_before, '.') + "(", levels) + std::string(loop_size, '.') +
         repeat(")" + std::string(n_after, '.'), levels) + ")";
}

/// `make_degree2_chain`.
inline std::string make_degree2_chain(int levels, int side_loop = 3, int main_loop = 3) {
  std::string inner = "(" + std::string(main_loop, '.') + ")";
  for (int k = 0; k < levels; ++k) {
    inner = "((" + std::string(side_loop, '.') + ")" + inner + ")";
  }
  return inner;
}

/// A random well-nested `().` structure of length @p n (`random_structure`'s rule).
inline std::string random_structure(unsigned seed, int n) {
  std::mt19937 rng(seed);
  std::string out;
  int open_count = 0;
  for (int i = 0; i < n; ++i) {
    const int remaining_after = n - i - 1;
    char choice = ')';
    if (open_count <= remaining_after) {
      std::vector<char> options{'.'};
      if (open_count > 0) {
        options.push_back(')');
      }
      if (open_count + 1 <= remaining_after) {
        options.push_back('(');
      }
      choice = options[std::uniform_int_distribution<std::size_t>(0, options.size() - 1)(rng)];
    }
    open_count += choice == '(' ? 1 : choice == ')' ? -1 : 0;
    out += choice;
  }
  return out;
}

/// Checker-clean at the default `OverlapParams` against @p structure's pairs.
inline bool is_clean(const Coords& coords, const std::string& structure) {
  return overlap::check_overlaps(coords.x, coords.y, make_pair_map(structure),
                                 overlap::OverlapParams{})
      .passed();
}

}  // namespace rna_layout::test
