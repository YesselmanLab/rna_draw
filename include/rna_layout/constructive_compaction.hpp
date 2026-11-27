#pragma once

/**
 * @file constructive_compaction.hpp
 * @brief Post-placement compaction of a clean constructive layout. Port of
 *        `rna_draw/layout/constructive/compaction.py`.
 *
 * The envelope bounds each subtree by an isotropic disk, so a sound layout
 * is mostly empty space. Bottom-up, each repackable multiloop (3+ children,
 * or an unpinned degree-2 loop) is re-fitted with every child's measured
 * tangential half width in place of its disk; finally the exterior line is
 * re-spaced the same way. Every move is checked on its own subtree
 * (`check_overlaps` of the slice) and kept only if clean: the pass never
 * makes a clean layout dirty, and the engine re-checks the whole result.
 *
 * Recursion: Python's `_compact_branch` recurses one frame per branch
 * nesting level; this port walks the same post-order with an explicit stack
 * and checks the deadline at the same points.
 */

#include <chrono>
#include <optional>
#include <utility>
#include <vector>

#include "rna_layout/constructive_envelope.hpp"
#include "rna_layout/turtle.hpp"

namespace rna_layout::constructive {

/// `COMPACTION_TIME_BUDGET_S`: wall-clock cap on one compaction pass.
inline constexpr double compaction_time_budget_s = 8.0;

/**
 * A pass's wall-clock deadline: `time.monotonic() + budget_s`, disabled
 * when `budget_s <= 0` (Python's convention). Hit once the clock passes it.
 */
class Deadline {
 public:
  explicit Deadline(double budget_s);
  /// Python's `_deadline_hit`.
  [[nodiscard]] bool hit() const;

 private:
  std::optional<std::chrono::steady_clock::time_point> deadline_;
};

/**
 * One repack or rotation a pass tried (a parity trace, not used by the
 * engine). Compaction: the loop's opener (`-1` = the exterior line) and the
 * new radius (exterior: the new span). Area-min: the branch's opener and
 * the candidate's bounding-box area.
 */
struct PassStep {
  int opener = 0;
  double value = 0.0;
  bool accepted = false;
};

/// Knobs of one compaction or area-min pass.
struct PassOptions {
  double time_budget_s = 0.0;              ///< `<= 0` = unbounded (deterministic).
  std::vector<PassStep>* trace = nullptr;  ///< Optional sink for every attempted move.
};

/// `_axis_dir_from_rung`: a stem's axis from its outermost rung `(tip_a, tip_b)`.
[[nodiscard]] Vec2 axis_dir_from_rung(Vec2 tip_a, Vec2 tip_b, double pair_space);

/// A rigid move taking the frame `(old_anchor, old_dir)` onto
/// `(new_anchor, new_dir)`; both directions unit length.
struct RigidMove {
  Vec2 old_anchor;
  Vec2 old_dir;
  Vec2 new_anchor;
  Vec2 new_dir;
};

/// `_rigid_transform_range`: apply @p move to `coords[lo..hi]` (@p range
/// is `(lo, hi)`, inclusive) in place.
void rigid_transform_range(Coords& coords, std::pair<int, int> range, const RigidMove& move);

/**
 * Shrink the multiloops and the exterior spacing of a clean constructive
 * layout. Mirrors `compact_layout` with the default `OverlapParams`.
 *
 * @param coords   A clean layout from the envelope's placement.
 * @param pair_map Partner per nucleotide, `-1` unpaired.
 * @param envelope The envelope the layout was placed with (old packings,
 *                 pinned degree-2 loops, margin scale).
 * @param options  Budget and optional trace.
 * @return The compacted copy; clean wherever each local check was.
 * @throws PackerNoFit If a repack finds no radius (Python lets this escape too).
 */
[[nodiscard]] Coords compact_layout(const Coords& coords, const std::vector<int>& pair_map,
                                    const Envelope& envelope, const PassOptions& options);

}  // namespace rna_layout::constructive
