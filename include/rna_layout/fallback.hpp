#pragma once

/**
 * @file fallback.hpp
 * @brief The circle `SafeFallbackEngine`, the pipeline's last-resort tier.
 *        Port of `rna_draw/layout/fallback.py`.
 *
 * Nucleotides sit at equal angles on a circle whose radius is solved
 * analytically from the checker's witnesses: every separation scales with
 * the radius while the required clearances are fixed, so multiplying the
 * radius by `max(1 + overlap_depth / separation)` clears every witness in
 * one step. The radius is capped where pair chords would tile into more
 * than `max_segment_pieces` spatial-hash pieces, so a giant structure
 * returns the largest affordable circle (possibly still dirty) instead of
 * freezing the checker; the pipeline reports it `flagged` either way.
 */

#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::fallback {

/**
 * The one-step radius factor that clears every witness. Mirrors
 * `_analytic_scale`.
 *
 * @param witnesses One checker pass's witnesses.
 * @return `max((separation + overlap_depth) / separation)` over witnesses
 *     with a positive separation, times `1 + 1e-6`; `2.0` if none has one.
 */
[[nodiscard]] double analytic_scale(const std::vector<overlap::Witness>& witnesses);

/**
 * Lay out `pair_map.size()` nucleotides on a circle scaled toward clean.
 * Mirrors `SafeFallbackEngine(params, max_passes=3).layout`.
 *
 * @param pair_map Pair map the scaling is checked against (`-1` =
 *     unpaired); the caller passes all `-1` for a pseudoknot, as Python does.
 * @param params   Geometry the circle is scaled to satisfy.
 * @return Coordinates at the first clean radius, or at the capped radius.
 */
[[nodiscard]] Coords safe_fallback_layout(const std::vector<int>& pair_map,
                                          const overlap::OverlapParams& params);

}  // namespace rna_layout::fallback
