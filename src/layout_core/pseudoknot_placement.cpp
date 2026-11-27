/**
 * @file pseudoknot_placement.cpp
 * @brief Implements `pseudoknot_placement.hpp`, following
 *        `rna_draw/layout/pseudoknot/placement.py`.
 */

#include "rna_layout/pseudoknot_placement.hpp"

#include <algorithm>
#include <cmath>

#include "rna_layout/pseudoknot_validate.hpp"

namespace rna_layout::pseudoknot {

using overlap::Capsule;
using overlap::Primitive;

namespace {

/// `_extent`: the bounding-box diagonal, `(w**2 + h**2) ** 0.5` as Python evaluates it.
double bbox_diagonal(const Coords& coords) {
  const auto [min_x, max_x] = std::minmax_element(coords.x.begin(), coords.x.end());
  const auto [min_y, max_y] = std::minmax_element(coords.y.begin(), coords.y.end());
  const double width = *max_x - *min_x;
  const double height = *max_y - *min_y;
  return std::pow(std::pow(width, 2.0) + std::pow(height, 2.0), 0.5);
}

/// `_augment`: @p pair_map with @p pairs added both ways.
std::vector<int> augment(std::vector<int> pair_map, const std::vector<Pair>& pairs) {
  for (const auto& [i, j] : pairs) {
    pair_map[i] = j;
    pair_map[j] = i;
  }
  return pair_map;
}

/// `_rungs_clear_committed_lines`.
bool rungs_clear_committed_lines(const PlacementState& state, const Stem& stem) {
  const Coords& coords = *state.coords;
  for (const auto& [i, j] : stem.pairs()) {
    const Capsule rung{
        {overlap::PrimKind::pkbrung, i}, coords.x[i], coords.y[i], coords.x[j], coords.y[j],
        state.params.pair_half_width,    {i, j}};
    if (!capsule_is_clean(rung, state.committed_lines, state.pair_map, state.params.tol)) {
      return false;
    }
  }
  return true;
}

/// `_route_stem`: each pair, innermost first, as its own routed line.
void route_stem(PlacementState& state, const Stem& stem, const constructive::Deadline* deadline) {
  const std::vector<Primitive> base_primitives =
      overlap::build_primitives(state.coords->x, state.coords->y, state.pair_map, state.params);
  std::vector<Pair> rungs = stem.pairs();
  std::reverse(rungs.begin(), rungs.end());
  bool any_unplaced = false;
  for (const Pair& pair : rungs) {
    std::optional<RoutedLine> line = route_pair(state, pair, base_primitives, deadline);
    if (!line) {
      any_unplaced = true;
      continue;
    }
    state.result.pk_a_lines.push_back(*line);
    const int line_uid = static_cast<int>(state.result.pk_a_lines.size());
    for (const Capsule& segment :
         polyline_capsules(*line, state.params.pair_half_width, line_uid)) {
      state.committed_lines.emplace_back(segment);
    }
  }
  if (any_unplaced) {
    state.result.unplaced.push_back(stem);
  }
}

/// `_place_one_stem`: PK-B first, else route every pair.
void place_one_stem(PlacementState& state, const Stem& stem,
                    const constructive::Deadline* deadline) {
  check_deadline(deadline);
  if (try_in_plane(state, stem)) {
    const std::vector<Pair> rungs = stem.pairs();
    state.pair_map = augment(std::move(state.pair_map), rungs);
    state.result.pk_b_pairs.insert(state.result.pk_b_pairs.end(), rungs.begin(), rungs.end());
    return;
  }
  route_stem(state, stem, deadline);
}

}  // namespace

PlacementResult place_crossings(const PlacementInput& input,
                                const std::vector<Stem>& crossing_stems) {
  PlacementState state{input.coords, input.params, *input.base_pair_map};
  state.center = enclosing_circle(*input.coords, input.params).center;
  state.extent = std::max(bbox_diagonal(*input.coords), input.params.node_r);
  // Narrowest stem first: a wide stem placed first can wall off a narrow
  // stem's much smaller route.
  std::vector<Stem> stems = crossing_stems;
  std::stable_sort(stems.begin(), stems.end(),
                   [](const Stem& a, const Stem& b) { return a.j - a.i < b.j - b.i; });
  for (std::size_t idx = 0; idx < stems.size(); ++idx) {
    try {
      place_one_stem(state, stems[idx], input.deadline);
    } catch (const EngineError&) {
      // Budget spent: keep the nested layout and what is placed so far.
      state.result.unplaced.insert(state.result.unplaced.end(),
                                   stems.begin() + static_cast<std::ptrdiff_t>(idx), stems.end());
      break;
    }
  }
  return std::move(state.result);
}

bool try_in_plane(const PlacementState& state, const Stem& stem) {
  if (stem.length > max_pk_b_length) {
    return false;
  }
  const std::vector<int> candidate = augment(state.pair_map, stem.pairs());
  if (!overlap::check_overlaps(state.coords->x, state.coords->y, candidate, state.params)
           .passed()) {
    return false;
  }
  return rungs_clear_committed_lines(state, stem);
}

std::optional<RoutedLine> route_pair(const PlacementState& state, Pair pair,
                                     const std::vector<Primitive>& base_primitives,
                                     const constructive::Deadline* deadline) {
  check_deadline(deadline);
  const auto [i, j] = pair;
  const Coords& coords = *state.coords;
  const RouteRequest request{i, j, {coords.x[i], coords.y[i]}, {coords.x[j], coords.y[j]}};
  const RouteContext context{state.params,    &base_primitives, &state.committed_lines,
                             &state.pair_map, state.center,     state.extent,
                             deadline};
  if (std::optional<RoutedLine> line = find_direct_route(request, context)) {
    return line;
  }
  if (static_cast<int>(coords.x.size()) > cheap_routing_above_nt) {
    return std::nullopt;  // large structure: skip the expensive search, leave it flagged
  }
  if (std::optional<RoutedLine> line = find_staple_route(request, context)) {
    return line;
  }
  return find_offset_staple_route(request, context);
}

}  // namespace rna_layout::pseudoknot
