"""The layered "never draw a silent overlap" gate for loaded/persisted layouts.

Two checks, both reusing the FROZEN checker's own building blocks
unchanged (`overlap.py`/`geometry.py` are never edited):

1. `overlap.check_overlaps` -- disks, backbone capsules, pair capsules.
2. `check_routed_lines` -- every stored PK-A `RoutedLine`, tested with
   `polyline_is_clean` (RC2, below; the frozen checker's exclusion rule
   and geometry predicates applied to polyline capsules): each segment
   against every base primitive, every other stored line, and its own
   non-adjacent siblings. A hand-rolled line-vs-disk-only check would miss
   line-vs-pair-capsule, line-vs-backbone, line-vs-line, and self-crossing
   overlaps -- exactly the blind spot a tampered/edited-coords document
   must not have.

`never_silent_gate` (RC1) re-validates at the pipeline's own SCALED
half-widths, `params_at_node_r(OverlapParams(node_r=target_node_r),
node_r)` -- NOT a fresh default `OverlapParams(node_r=node_r)`. The
layout's adaptive radius search (C++ `largest_clean_node_r`) can shrink
its disk radius below the target (e.g. target 10.0 -> stored 8.0,
half-widths scaling from 7.5 to 6.0); a
gate re-checking at the default `OverlapParams(node_r=8.0)` (half-widths
still 7.5) would see LESS clearance than the pipeline actually validated
and drew, and would falsely raise on a perfectly clean, shrunk layout.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence

from rna_draw.geometry import (
    Capsule,
    Disk,
    PrimitiveId,
    capsule_capsule_overlap,
    disk_capsule_overlap,
)
from rna_draw.layout.base import RoutedLine, params_at_node_r
from rna_draw.overlap import (
    OverlapParams,
    OverlapReport,
    Primitive,
    build_primitives,
    check_overlaps,
    is_excluded,
)

Point = tuple[float, float]

# Synthetic capsule "ends" ids for a polyline's interior vertices, offset
# well clear of any real nucleotide index (the constructive tier tops out
# at 4000 nucleotides) and namespaced per line
# via `line_uid`, so `is_excluded`'s shared-endpoint rule (reused
# UNCHANGED) correctly treats two consecutive segments of the SAME
# polyline as "supposed to touch" at their shared joint -- exactly like two
# backbone capsules sharing a nucleotide.
_SYNTHETIC_ID_BASE = 1_000_000


def polyline_capsules(
    points: Sequence[Point], i: int, j: int, half_width: float, line_uid: int
) -> list[Capsule]:
    """Build one `Capsule` per consecutive pair of a candidate PK-A polyline.

    Args:
        points: Sampled polyline points; `points[0]` sits at nucleotide
            `i`'s position and `points[-1]` at nucleotide `j`'s.
        i: 5' nucleotide index this line connects.
        j: 3' nucleotide index this line connects.
        half_width: Capsule half-width (matches the render stroke).
        line_uid: A value unique across every polyline validated together
            -- only used to keep synthetic interior-vertex ids from
            colliding across different lines.

    Returns:
        `len(points) - 1` capsules; the first carries `i` as one of its
        `ends`, the last carries `j`, and every interior joint carries a
        synthetic id shared by its two adjacent segments.
    """
    ids = [_vertex_id(k, len(points), i, j, line_uid) for k in range(len(points))]
    return [
        Capsule(
            pid=PrimitiveId("pkline", line_uid * 1000 + k),
            x0=points[k][0],
            y0=points[k][1],
            x1=points[k + 1][0],
            y1=points[k + 1][1],
            half_width=half_width,
            ends=frozenset({ids[k], ids[k + 1]}),
        )
        for k in range(len(points) - 1)
    ]


def _vertex_id(k: int, n_points: int, i: int, j: int, line_uid: int) -> int:
    """The real nucleotide id at a polyline's two endpoints, else synthetic."""
    if k == 0:
        return i
    if k == n_points - 1:
        return j
    return -(_SYNTHETIC_ID_BASE + line_uid * 1000 + k)


def polyline_is_clean(
    segments: Sequence[Capsule],
    base_primitives: Sequence[Primitive],
    committed_lines: Sequence[Capsule],
    pair_map: Sequence[int],
    tol: float,
) -> bool:
    """Whether every segment of a candidate polyline clears the layout.

    Tests each segment against every base primitive (disks, backbone and
    pair capsules of the nested+PK-B layout), every already
    committed PK-A line's segments, and its own non-adjacent sibling
    segments (a self-crossing guard) -- via `is_excluded` +
    `disk_capsule_overlap`/`capsule_capsule_overlap`, unchanged.

    Args:
        segments: The candidate polyline's own capsules (from
            `polyline_capsules`).
        base_primitives: Every disk/backbone-capsule/pair-capsule the
            layout draws (`overlap.build_primitives`'s output).
        committed_lines: Segments of every PK-A line already accepted.
        pair_map: The drawn pair map; only reachable by
            `is_excluded`'s disk-disk branch, which never fires here since
            one side of every tested pair is always a `Capsule`, but
            required by its signature.
        tol: Tolerance passed to the geometry predicates.

    Returns:
        True iff no segment overlaps anything beyond `tol`.
    """
    others: list[Primitive] = [*base_primitives, *committed_lines]
    for index, segment in enumerate(segments):
        siblings = [s for pos, s in enumerate(segments) if pos != index]
        if not _capsule_is_clean(segment, others, pair_map, tol):
            return False
        if not _capsule_is_clean(segment, siblings, pair_map, tol):
            return False
    return True


def _capsule_is_clean(
    segment: Capsule, candidates: Iterable[Primitive], pair_map: Sequence[int], tol: float
) -> bool:
    """Whether `segment` overlaps none of `candidates` (excluded pairs skipped).

    Args:
        segment: The capsule to test.
        candidates: Primitives to test `segment` against.
        pair_map: Passed through to `is_excluded`; see `polyline_is_clean`.
        tol: Tolerance passed to the geometry predicates.

    Returns:
        True iff `segment` overlaps none of `candidates` beyond `tol`.
    """
    for other in candidates:
        if is_excluded(segment, other, pair_map):
            continue
        if _overlap_depth(segment, other, tol) is not None:
            return False
    return True


def _overlap_depth(segment: Capsule, other: Primitive, tol: float) -> float | None:
    """Dispatch to the right frozen geometry predicate for `other`'s type."""
    if isinstance(other, Disk):
        return disk_capsule_overlap(other, segment, tol)
    return capsule_capsule_overlap(segment, other, tol)


class LayoutOverlapError(Exception):
    """Raised when a loaded document's stored coordinates overlap.

    Distinct from the batch pipeline's `LayoutResult.flagged` contract: a
    loaded document asserts its coordinates are drawable as-is, so an
    overlap here is an error, never a silent draw.
    """


def check_routed_lines(
    x: list[float],
    y: list[float],
    pair_map: list[int],
    crossing_lines: list[RoutedLine],
    params: OverlapParams,
) -> list[RoutedLine]:
    """Which stored PK-A routed lines fail the full layered validator (RC2).

    Uses `polyline_is_clean` -- the same test the C++ pseudoknot tier's
    routed-line backstop applies -- so a stored line is tested against
    every disk/backbone/pair capsule the layout draws, every other stored
    line, and its own non-adjacent segments (self-crossing), not merely
    line-vs-disk.

    Args:
        x: Nucleotide x-coordinates (UNSHIFTED; translation-invariant).
        y: Nucleotide y-coordinates (UNSHIFTED).
        pair_map: The FULL drawn pair map (nested + PK-B), or an all-`-1`
            map if this layout has none.
        crossing_lines: Every stored PK-A `RoutedLine`.
        params: Geometry to validate at -- callers MUST already have
            scaled this to the layout's own `node_r` via `params_at_node_r`
            (see `never_silent_gate`'s docstring, RC1); this function does
            not rescale anything itself.

    Returns:
        The subset of `crossing_lines` that overlap something (empty if
        every line is clean).
    """
    if not crossing_lines:
        return []
    base_primitives = build_primitives(x, y, pair_map, params)
    committed: list = []
    dirty: list[RoutedLine] = []
    for uid, line in enumerate(crossing_lines, start=1):
        segments = polyline_capsules(line.points, line.i, line.j, params.pair_half_width, uid)
        if polyline_is_clean(segments, base_primitives, committed, pair_map, params.tol):
            committed.extend(segments)
        else:
            dirty.append(line)
    return dirty


def never_silent_gate(
    x: list[float],
    y: list[float],
    pair_map: list[int],
    crossing_lines: list[RoutedLine],
    node_r: float,
    target_node_r: float,
) -> tuple[bool, OverlapReport, list[RoutedLine]]:
    """The load/draw arbiter: frozen `check_overlaps` AND the RC2 routed-line test.

    RC1: gates at `params_at_node_r(OverlapParams(node_r=target_node_r),
    node_r)` -- the pipeline's own scaled half-widths for THIS layout's
    stored `node_r` -- reproducing exactly what `layout_guaranteed`'s
    adaptive search validated the layout against (and what the renderer
    draws at), never the library's unscaled default.

    Args:
        x: Nucleotide x-coordinates (UNSHIFTED). `check_overlaps` is
            translation-invariant (every `geometry.py` predicate uses only
            coordinate differences), so this yields the same verdict the
            pipeline got on shifted, rendered coordinates.
        y: Nucleotide y-coordinates (UNSHIFTED).
        pair_map: The FULL drawn pair map.
        crossing_lines: Every stored PK-A `RoutedLine`.
        node_r: This layout's OWN stored disk radius (`LayoutResult.node_r`
            / `LayoutBand.node_r`) -- may be smaller than `target_node_r`
            if the pipeline's adaptive search shrank it.
        target_node_r: The search ceiling this layout was originally
            produced against (the `DrawParameters.NODE_R` / preset
            `layout_defaults.node_r` in effect at layout time) -- the
            reference `OverlapParams(node_r=target_node_r)`'s default
            half-width-to-radius ratio is what `params_at_node_r` scales
            from.

    Returns:
        `(clean, report, dirty_lines)`: `clean` is True iff `report.passed`
        and `dirty_lines` is empty.
    """
    params = params_at_node_r(OverlapParams(node_r=target_node_r), node_r)
    report = check_overlaps(x, y, pair_map, params)
    dirty = check_routed_lines(x, y, pair_map, crossing_lines, params)
    return report.passed and not dirty, report, dirty


__all__ = [
    "LayoutOverlapError",
    "check_routed_lines",
    "never_silent_gate",
    "polyline_capsules",
    "polyline_is_clean",
]
