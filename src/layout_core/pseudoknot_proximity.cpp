/**
 * @file pseudoknot_proximity.cpp
 * @brief Implements `pseudoknot_proximity.hpp`, following
 *        `rna_draw/layout/pseudoknot/proximity.py` operation for operation.
 */

#include "rna_layout/pseudoknot_proximity.hpp"

#include <algorithm>

#include "rna_layout/geometry.hpp"

namespace rna_layout::pseudoknot {

namespace st = structure_tree;

namespace {

/// `_candidate_branches`: the distinct LCA-level branches separating each
/// crossing pair, in first-seen order (a later duplicate replaces the value
/// in place, as a Python dict assignment does).
std::vector<st::Branch> candidate_branches(const st::StructureTree& tree,
                                           const std::vector<Stem>& crossing_stems) {
  std::vector<st::Branch> seen;
  const auto remember = [&seen](const st::Branch& branch) {
    const auto same_key = [&branch](const st::Branch& other) {
      return other.closing_pair == branch.closing_pair;
    };
    const auto found = std::find_if(seen.begin(), seen.end(), same_key);
    if (found == seen.end()) {
      seen.push_back(branch);
    } else {
      *found = branch;
    }
  };
  for (const Stem& stem : crossing_stems) {
    for (const auto& [a, b] : stem.pairs()) {
      const st::LcaResult lca = st::lca_loop_and_branches(tree, a, b);
      for (const auto& branch : {lca.branch_a, lca.branch_b}) {
        if (branch) {
          remember(*branch);
        }
      }
    }
  }
  return seen;
}

/// `_flip_candidate`: @p branch's slice reflected on a fresh copy.
std::optional<Coords> flip_candidate(const Coords& coords, const st::Branch& branch) {
  const std::optional<ReflectionFrame> frame = branch_frame(coords, branch);
  if (!frame) {
    return std::nullopt;
  }
  Coords trial = coords;
  reflect_range(trial, {branch.start, branch.end}, *frame);
  return trial;
}

}  // namespace

double crossing_endpoint_distance(const Coords& coords, const std::vector<Stem>& crossing_stems) {
  double total = 0.0;
  for (const Stem& stem : crossing_stems) {
    for (const auto& [a, b] : stem.pairs()) {
      total += geom::python_hypot(coords.x[a] - coords.x[b], coords.y[a] - coords.y[b]);
    }
  }
  return total;
}

std::optional<ReflectionFrame> branch_frame(const Coords& coords, const st::Branch& branch) {
  const int start = branch.start;
  const int end = branch.end;
  const double dx = coords.x[end] - coords.x[start];
  const double dy = coords.y[end] - coords.y[start];
  const double length = geom::python_hypot(dx, dy);
  if (length == 0.0) {
    return std::nullopt;
  }
  const Vec2 perp_unit{dx / length, dy / length};
  return ReflectionFrame{{coords.x[start], coords.y[start]}, {perp_unit.y, -perp_unit.x}};
}

void reflect_range(Coords& coords, std::pair<int, int> range, const ReflectionFrame& frame) {
  const auto [px, py] = frame.pivot;
  const auto [ax, ay] = frame.axis_dir;
  for (int k = range.first; k <= range.second; ++k) {
    const double relx = coords.x[k] - px;
    const double rely = coords.y[k] - py;
    const double along = relx * ax + rely * ay;
    const double perp = relx * (-ay) + rely * ax;
    coords.x[k] = px + along * ax - perp * (-ay);
    coords.y[k] = py + along * ay - perp * ax;
  }
}

std::optional<ImprovingFlip> best_improving_flip(const Coords& coords,
                                                 const std::vector<st::Branch>& candidates,
                                                 const FlipProblem& problem,
                                                 double base_objective) {
  std::optional<ImprovingFlip> best;
  for (const st::Branch& branch : candidates) {
    std::optional<Coords> trial = flip_candidate(coords, branch);
    if (!trial) {
      continue;
    }
    const double trial_objective = crossing_endpoint_distance(*trial, *problem.crossing_stems);
    if (trial_objective >= base_objective || (best && trial_objective >= best->objective)) {
      continue;
    }
    if (!overlap::check_overlaps(trial->x, trial->y, *problem.base_pair_map, problem.params)
             .passed()) {
      continue;
    }
    best = ImprovingFlip{*std::move(trial), trial_objective};
  }
  return best;
}

Coords bias_crossing_proximity(const Coords& coords, const std::vector<int>& base_pair_map,
                               const std::vector<Stem>& crossing_stems,
                               const overlap::OverlapParams& params) {
  if (!overlap::check_overlaps(coords.x, coords.y, base_pair_map, params).passed()) {
    return coords;
  }
  const st::StructureTree tree = st::build_structure_tree(base_pair_map);
  const std::vector<st::Branch> candidates = candidate_branches(tree, crossing_stems);
  if (candidates.empty()) {
    return coords;
  }
  const FlipProblem problem{&base_pair_map, &crossing_stems, params};
  Coords current = coords;
  double objective = crossing_endpoint_distance(current, crossing_stems);
  for (std::size_t round = 0; round < 2 * candidates.size(); ++round) {
    std::optional<ImprovingFlip> best =
        best_improving_flip(current, candidates, problem, objective);
    if (!best) {
      break;
    }
    current = std::move(best->coords);
    objective = best->objective;
  }
  return current;
}

}  // namespace rna_layout::pseudoknot
