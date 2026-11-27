/**
 * @file structure_tree.cpp
 * @brief Implements `structure_tree.hpp`, a line-by-line port of
 *        `rna_draw/layout/structure_tree.py` with `_descend`'s recursion
 *        replaced by an explicit frame stack.
 */

#include "rna_layout/structure_tree.hpp"

#include <stdexcept>
#include <string>

namespace rna_layout::structure_tree {

namespace {

/// One suspended `_descend` call: the loop being built and its scan cursor.
struct Frame {
  Loop loop;
  int cursor = 0;
  int hi = 0;
};

/// Python's `_descend` epilogue: close the loop and record it.
void close_frame(Frame& frame, StructureTree& tree) {
  if (frame.loop.closing_pair) {
    frame.loop.members.push_back(frame.loop.closing_pair->second);
    tree.loop_by_opener[frame.loop.closing_pair->first] = static_cast<int>(tree.loops.size());
  }
  tree.loops.push_back(std::move(frame.loop));
}

/// `_child_branch`: the child of @p loop whose closing pair is `stack[depth]`.
std::optional<Branch> child_branch(const Loop& loop, const std::vector<Pair>& stack,
                                   std::size_t depth) {
  if (depth >= stack.size()) {
    return std::nullopt;
  }
  const Pair& next_pair = stack[depth];
  for (const Branch& branch : loop.children) {
    if (branch.closing_pair == next_pair) {
      return branch;
    }
  }
  return std::nullopt;
}

/// `tree.enclosing_pairs.get(k, [])`.
const std::vector<Pair>& stack_of(const StructureTree& tree, int k) {
  static const std::vector<Pair> empty_stack;
  if (k < 0 || k >= static_cast<int>(tree.enclosing_pairs.size())) {
    return empty_stack;
  }
  return tree.enclosing_pairs[k];
}

}  // namespace

bool operator==(const Branch& lhs, const Branch& rhs) {
  return lhs.closing_pair == rhs.closing_pair && lhs.start == rhs.start && lhs.end == rhs.end;
}

const Loop& StructureTree::exterior() const { return loops.back(); }

const Loop& StructureTree::loop_for(const std::optional<Pair>& closing) const {
  if (!closing) {
    return exterior();
  }
  const int opener = closing->first;
  const bool has_loop = opener >= 0 && opener < static_cast<int>(loop_by_opener.size()) &&
                        loop_by_opener[opener] >= 0;
  if (!has_loop || loops[loop_by_opener[opener]].closing_pair != closing) {
    throw std::out_of_range("no loop is closed by pair (" + std::to_string(closing->first) +
                            ", " + std::to_string(closing->second) + ")");
  }
  return loops[loop_by_opener[opener]];
}

StructureTree build_structure_tree(const std::vector<int>& pair_map) {
  const int n = static_cast<int>(pair_map.size());
  StructureTree tree;
  tree.enclosing_pairs.resize(n);
  tree.loop_by_opener.assign(n, -1);

  // `path` is the enclosing-pair stack of the innermost open frame: Python's
  // per-call `stack` argument, shared and pushed/popped instead of copied.
  std::vector<Pair> path;
  std::vector<Frame> frames;
  frames.push_back(Frame{Loop{}, 0, n - 1});
  while (!frames.empty()) {
    Frame& frame = frames.back();
    if (frame.cursor > frame.hi) {
      const bool is_branch = frame.loop.closing_pair.has_value();
      close_frame(frame, tree);
      frames.pop_back();
      if (is_branch) {
        path.pop_back();
      }
      continue;
    }

    const int i = frame.cursor;
    const int j = pair_map[i];
    if (j == -1) {
      tree.enclosing_pairs[i] = path;
      frame.loop.members.push_back(i);
      ++frame.cursor;
      continue;
    }
    if (j <= i || j > frame.hi) {
      throw std::invalid_argument("pair_map is not well-nested at index " + std::to_string(i));
    }
    frame.loop.members.push_back(i);
    frame.loop.children.push_back(Branch{Pair{i, j}, i, j});
    path.emplace_back(i, j);
    tree.enclosing_pairs[i] = path;
    tree.enclosing_pairs[j] = path;
    frame.cursor = j + 1;  // set before push_back invalidates `frame`

    Loop child{Pair{i, j}, {i}, {}};
    frames.push_back(Frame{std::move(child), i + 1, j - 1});
  }
  return tree;
}

std::pair<int, const Loop*> collapse_stem(const StructureTree& tree, Pair start_pair) {
  int depth = 0;
  Pair pair = start_pair;
  while (true) {
    ++depth;
    const Loop& loop = tree.loop_for(pair);
    const bool is_stack_continuation = loop.children.size() == 1 && loop.members.size() == 3;
    if (!is_stack_continuation) {
      return {depth, &loop};
    }
    pair = loop.children[0].closing_pair;
  }
}

std::pair<double, double> loop_center(const std::vector<int>& members,
                                      const std::vector<double>& x,
                                      const std::vector<double>& y) {
  if (members.empty()) {
    throw std::invalid_argument("cannot compute a center of zero members");
  }
  double sum_x = 0.0;
  double sum_y = 0.0;
  for (const int m : members) {
    sum_x += x[m];
  }
  for (const int m : members) {
    sum_y += y[m];
  }
  const auto count = static_cast<double>(members.size());
  return {sum_x / count, sum_y / count};
}

LcaResult lca_loop_and_branches(const StructureTree& tree, int ka, int kb) {
  const std::vector<Pair>& stack_a = stack_of(tree, ka);
  const std::vector<Pair>& stack_b = stack_of(tree, kb);
  std::size_t depth = 0;
  while (depth < stack_a.size() && depth < stack_b.size() && stack_a[depth] == stack_b[depth]) {
    ++depth;
  }
  std::optional<Pair> lca_pair;
  if (depth > 0) {
    lca_pair = stack_a[depth - 1];
  }
  const Loop& loop = tree.loop_for(lca_pair);
  return {&loop, child_branch(loop, stack_a, depth), child_branch(loop, stack_b, depth)};
}

}  // namespace rna_layout::structure_tree
