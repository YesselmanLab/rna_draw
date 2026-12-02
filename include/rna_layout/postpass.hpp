#pragma once

/**
 * @file postpass.hpp
 * @brief Rigid local post-pass for residual overlap removal. Port of
 *        `rna_draw/layout/postpass.py`.
 *
 * Clears a handful of residual overlaps by rigid moves -- rotating or
 * translating a whole branch about its parent loop, translating a top-level
 * branch away from what it hits, or inflating a crowded loop -- and keeps a
 * candidate only if it STRICTLY lowers the checker's overlap count, so the
 * result is never worse than the input. Candidate order, witness order and
 * the acceptance rule are Python's exactly; `tests/test_postpass_parity.py`
 * compares coordinates (1e-9), move counts and the accepted-move trace
 * against the golden fixture `tests/resources/golden_port/postpass.json`.
 *
 * Witness order: the C++ checker sorts witnesses by `OverlapKind`'s integer
 * value, Python by its STRING value (`"capsule_capsule" < "disk_capsule" <
 * "disk_disk"`). The post-pass walks witnesses in order, so it re-sorts the
 * checker's report the Python way (`sorted_like_python`) rather than
 * touching the checker.
 */

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <variant>
#include <vector>

#include "rna_layout/overlap_check.hpp"
#include "rna_layout/structure_tree.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::postpass {

/// Knobs for `remove_overlaps`. Mirrors `PostPassConfig`, same defaults.
struct PostPassConfig {
  /// Acceptance-check geometry: `POSTPASS_PARAMS`, the gate's floor radius.
  overlap::OverlapParams params{8.0, 6.0, 6.0, 1e-6};
  int max_moves = 40;
  std::vector<double> angle_steps_deg{10, -10, 20, -20, 5, -5, 30, -30};
  /// Fractions of the parent loop's mean radius (interior translations).
  std::vector<double> translate_fractions{0.5, 1.0};
  /// Fractions of the median backbone step (exterior translations).
  std::vector<double> exterior_translate_steps{0.5, 1.0};
  std::vector<double> inflate_factors{1.1, 1.2, 1.35, 1.5, 1.75, 2.0};
  /// Wall-clock budget for the move loop (steady clock), checked before
  /// every candidate evaluation; `nullopt` = unbounded.
  std::optional<double> time_budget_s;
  /// Not in Python: when no rigid move improves, move one unpaired
  /// nucleotide of a witness away from what it hits, by these multiples of
  /// the overlap depth (helices never bend). Empty = Python's moves only.
  std::vector<double> nudge_depth_multiples;
};

/// Outcome of `remove_overlaps`. `overlaps_after <= overlaps_before` always.
struct PostPassResult {
  Coords coords;
  int overlaps_before = 0;
  int overlaps_after = 0;
  int moves_applied = 0;
  /// One label per accepted move, identical to Python's `PostPassResult.trace`.
  std::vector<std::string> trace;
};

/**
 * Median consecutive-nucleotide distance, `statistics.median` semantics
 * (mean of the two middle steps for an even count). Shared with the
 * pipeline's `rescale_coords`.
 *
 * @param coords Layout to measure.
 * @return The median step, or `0.0` below 2 nucleotides.
 */
[[nodiscard]] double median_backbone_step(const Coords& coords);

/*===========================================================================
 *  Rigid moves (in place; Python returns copies)
 *==========================================================================*/

/// An inclusive nucleotide index range `[start, end]` (a branch's slice).
struct IndexRange {
  int start = 0;
  int end = 0;
};

/// Rotate `coords[range]` about @p pivot by @p angle_rad (counter-clockwise).
void rotate_range(Coords& coords, IndexRange range, std::pair<double, double> pivot,
                  double angle_rad);

/// Translate `coords[range]` by @p offset.
void translate_range(Coords& coords, IndexRange range, std::pair<double, double> offset);

/**
 * Radially inflate @p loop about its centroid by @p factor: unpaired members
 * scale, each child branch translates rigidly by its attachment midpoint's
 * displacement (stems never bend). Mirrors `inflate_loop`.
 */
void inflate_loop(Coords& coords, const structure_tree::Loop& loop,
                  const std::vector<int>& pair_map, double factor);

/*===========================================================================
 *  Witness resolution
 *==========================================================================*/

/// Lower-index nucleotide of each witness side. Mirrors `witness_nucleotides`.
[[nodiscard]] std::pair<int, int> witness_nucleotides(const overlap::Witness& witness,
                                                      const std::vector<int>& pair_map);

/// A witness resolved to its LCA loop and each side's branch. Mirrors the
/// `_resolve_witness` tuple.
struct ResolvedWitness {
  const structure_tree::Loop* loop = nullptr;
  std::optional<structure_tree::Branch> branch_a;
  int ka = 0;
  std::optional<structure_tree::Branch> branch_b;
  int kb = 0;
};

/// Resolve @p witness, retrying with each side's other capsule endpoint when
/// neither lower endpoint lands in a branch. Mirrors `_resolve_witness`.
[[nodiscard]] ResolvedWitness resolve_witness(const structure_tree::StructureTree& tree,
                                              const overlap::Witness& witness,
                                              const std::vector<int>& pair_map);

/// @p witnesses re-sorted in Python's report order (kind STRING, id_a, id_b).
[[nodiscard]] std::vector<overlap::Witness> sorted_like_python(
    std::vector<overlap::Witness> witnesses);

/*===========================================================================
 *  Candidate moves
 *==========================================================================*/

/// Rotate a branch about its parent loop's centroid (`_rotate_candidates`).
struct RotateMove {
  IndexRange range;
  std::pair<double, double> pivot;
  double degrees = 0.0;
};

/// Which Python generator produced a translation (only the label differs).
enum class TranslateSource : std::uint8_t { loop_radius, exterior_step, nudge };

/// Translate a branch (`_translate_candidates` / `_exterior_translate_candidates`).
struct TranslateMove {
  IndexRange range;
  std::pair<double, double> offset;
  double fraction = 0.0;
  TranslateSource source = TranslateSource::loop_radius;
};

/// Inflate a loop (`_inflate_candidates`).
struct InflateMove {
  const structure_tree::Loop* loop = nullptr;
  double factor = 1.0;
};

/// One candidate rigid move, evaluated lazily against a scratch copy.
using Move = std::variant<RotateMove, TranslateMove, InflateMove>;

/// Inputs the candidate search shares (grouped to keep signatures short).
struct SearchContext {
  const structure_tree::StructureTree& tree;
  const std::vector<int>& pair_map;
  const PostPassConfig& config;
};

/**
 * Every candidate move for @p witness at @p coords, in Python's order: side
 * A's branch moves, side B's, then inflations of every loop either
 * representative nucleotide sits on. Mirrors `_candidate_moves`.
 *
 * @param out Cleared and refilled (reused across witnesses: no reallocation).
 */
void candidate_moves(const SearchContext& context, const overlap::Witness& witness,
                     const Coords& coords, std::vector<Move>& out);

/// The last-resort moves for @p witness (`PostPassConfig::nudge_depth_multiples`):
/// each unpaired nucleotide of either side, pushed away from the other side.
void nudge_moves(const SearchContext& context, const overlap::Witness& witness,
                 const Coords& coords, std::vector<Move>& out);

/// Apply @p move to @p coords in place.
void apply_move(const Move& move, Coords& coords, const std::vector<int>& pair_map);

/// Python's trace label for @p move (`Candidate` labels in `postpass.py`).
[[nodiscard]] std::string move_label(const Move& move);

/*===========================================================================
 *  Entry point
 *==========================================================================*/

/**
 * Remove residual overlaps by rigid local moves. Mirrors `remove_overlaps`.
 *
 * Stops at zero overlaps, at `config.max_moves` accepted moves, when no
 * witness's candidates strictly improve the count, or when the time budget
 * elapses, polled per candidate (returning the best-so-far layout, which is
 * never worse).
 *
 * @param coords   Input layout.
 * @param pair_map Well-nested pair map (`-1` = unpaired), same length.
 * @param config   Move sweep and checker parameters.
 * @return The result; fewer than 2 nucleotides or a clean input come back
 *     unchanged with no moves.
 * @throws std::invalid_argument If lengths mismatch or @p pair_map is not
 *     well-nested (from the checker / `build_structure_tree`).
 */
[[nodiscard]] PostPassResult remove_overlaps(const Coords& coords, const std::vector<int>& pair_map,
                                             const PostPassConfig& config = {});

/**
 * Pull loops the first layout stretched back toward even spacing.
 *
 * Each loop with backbone steps longer than the layout's median step is
 * re-drawn on a circle with those steps shortened (its closing pair stays
 * put, child branches move rigidly), most stretched loop first, as far as
 * the layout stays clean at @p params. See `tighten_loops.cpp` for why the
 * first layout leaves this slack.
 *
 * @param coords        Input layout; returned unchanged if not clean at
 *     @p params or below 2 nucleotides.
 * @param pair_map      Well-nested pair map (`-1` = unpaired), same length.
 * @param params        Checker geometry every accepted change passes.
 * @param time_budget_s Wall-clock budget, polled per loop; `nullopt` = unbounded.
 * @return A clean layout whose loops are no more stretched than the input's.
 */
[[nodiscard]] Coords tighten_loops(Coords coords, const std::vector<int>& pair_map,
                                   const overlap::OverlapParams& params,
                                   std::optional<double> time_budget_s = std::nullopt);

}  // namespace rna_layout::postpass
