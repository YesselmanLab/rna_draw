#pragma once

/**
 * @file pseudoknot_validate.hpp
 * @brief Capsules for a candidate routed line and the test that they clear
 *        a layout. Port of `rna_draw/layout/pseudoknot/validate.py`.
 *
 * Reuses the frozen checker unchanged: `overlap::is_excluded` for the
 * shared-endpoint rule and `overlap::disk_capsule_overlap` /
 * `capsule_capsule_overlap` for the geometry.
 */

#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/types.hpp"

namespace rna_layout::pseudoknot {

/// `_SYNTHETIC_ID_BASE`: interior polyline vertices get ids
/// `-(base + line_uid * 1000 + k)`, clear of every nucleotide index, so two
/// consecutive segments of one line share an endpoint like two backbone bonds.
inline constexpr int synthetic_id_base = 1'000'000;

/// What a candidate segment must clear.
struct Obstacles {
  const std::vector<overlap::Primitive>* base = nullptr;  ///< `build_primitives` of the layout.
  const std::vector<overlap::Primitive>* committed =
      nullptr;                                 ///< Segments of accepted routed lines.
  const std::vector<int>* pair_map = nullptr;  ///< Current augmented pair map.
  double tol = 1e-6;
};

/**
 * One capsule per consecutive vertex pair of @p line. Mirrors
 * `polyline_capsules`: the first segment ends on `line.i`, the last on
 * `line.j`, interior joints carry synthetic ids namespaced by @p line_uid.
 * Capsules are labelled `PrimKind::pkline`, index `line_uid * 1000 + k`.
 */
[[nodiscard]] std::vector<overlap::Capsule> polyline_capsules(const RoutedLine& line,
                                                              double half_width, int line_uid);

/**
 * Whether @p segment overlaps none of @p candidates beyond @p tol, skipping
 * pairs `is_excluded` says should touch. Mirrors `capsule_is_clean`.
 */
[[nodiscard]] bool capsule_is_clean(const overlap::Capsule& segment,
                                    const std::vector<overlap::Primitive>& candidates,
                                    const std::vector<int>& pair_map, double tol);

/**
 * Whether every segment clears the layout, every committed line and its own
 * non-adjacent sibling segments. Mirrors `polyline_is_clean`.
 */
[[nodiscard]] bool polyline_is_clean(const std::vector<overlap::Capsule>& segments,
                                     const Obstacles& obstacles);

/// @p capsules as checker primitives (committed-line lists are kept this way).
[[nodiscard]] std::vector<overlap::Primitive> as_primitives(
    const std::vector<overlap::Capsule>& capsules);

}  // namespace rna_layout::pseudoknot
