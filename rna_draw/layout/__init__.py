"""The guaranteed-clean-or-flagged layout entry, backed by the C++ core.

`layout_guaranteed` lays out a dot-bracket structure through
`rna_draw._layout_core.layout_guaranteed_native` (`src/layout_core/
pipeline.cpp`: production, constructive, pseudoknot and circle-fallback
tiers, plus the exterior / diagram / orientation options) and converts its
dict to a `LayoutResult`, rebuilding the overlap report from the C++
witnesses with the frozen `rna_draw.overlap` types.
"""

from __future__ import annotations

from rna_draw import _layout_core
from rna_draw.geometry import PrimitiveId
from rna_draw.overlap import OverlapKind, OverlapReport, Witness, _build_report

from .base import LayoutResult, RoutedLine

# Every wall-clock budget `layout_guaranteed` accepts, disabled: the layout
# is then a deterministic function of the structure and options (parity
# tests, the pseudoknot gate's unbounded re-run, `layout_defaults.py`).
UNBOUNDED = {
    "postpass_budget_s": None,
    "total_budget_s": None,
    "compaction_budget_s": None,
    "area_min_budget_s": None,
    "pseudoknot_budget_s": None,
}


def layout_guaranteed(
    structure: str,
    *,
    exterior: str = "auto",
    diagram: str = "standard",
    orientation: str = "auto",
    node_r: float = 10.0,
    **budgets: float | None,
) -> LayoutResult:
    """Lay out `structure`, checker-clean at `result.node_r` or `flagged`.

    Never silent: either `result.report.passed` at `result.node_r`, or
    `result.flagged` (a fallback tier, a pseudoknot with unplaced crossings,
    or an invalid structure drawn as a circle).

    Args:
        structure: Dot-bracket structure; `[]{}<>` brackets are pseudoknots.
            A `+` or `&` separates strands and is not a nucleotide.
        exterior: `"auto"`, `"line"`, `"arc"` or `"circle"` -- how the
            exterior loop is drawn on the Standard diagram.
        diagram: `"standard"`, `"circle_plot"` or `"arc_plot"`.
        orientation: `"auto"`, `"wide"` or `"tall"`.
        node_r: Target disk radius; half widths scale at `0.75 * node_r`.
        **budgets: Optional wall-clock budgets in seconds, forwarded to the
            C++ entry (`postpass_budget_s`, `total_budget_s`,
            `compaction_budget_s`, `area_min_budget_s`,
            `pseudoknot_budget_s`); `None` is unbounded. Omitted ones keep
            the C++ defaults; `UNBOUNDED` disables them all. Also
            `postpass_max_witnesses`: skip the overlap repair on layouts
            with more witnesses (default: always repair).

    Returns:
        The `LayoutResult`; `pair_map` is always the map the drawing uses.

    Raises:
        ValueError: If an option name is not one listed above.
    """
    raw = _layout_core.layout_guaranteed_native(
        structure,
        node_r=node_r,
        exterior=exterior,
        diagram=diagram,
        orientation=orientation,
        **budgets,
    )
    return LayoutResult(
        x=raw["x"],
        y=raw["y"],
        engine_name=raw["engine_name"],
        report=_report_from_witnesses(raw["witnesses"]),
        flagged=raw["flagged"],
        node_r=raw["node_r"],
        pair_map=raw["pair_map"],
        crossing_pairs=[tuple(pair) for pair in raw["crossing_pairs"]],
        crossing_lines=[RoutedLine(i, j, list(points)) for i, j, points in raw["crossing_lines"]],
    )


def _report_from_witnesses(witnesses: list[tuple]) -> OverlapReport:
    """Rebuild an `OverlapReport` from the C++ witness tuples.

    Args:
        witnesses: `(kind, kind_a, idx_a, kind_b, idx_b, separation,
            overlap_depth)` per witness, string fields equal to the frozen
            checker's `OverlapKind.value` / `PrimitiveId.kind`.

    Returns:
        The report `rna_draw.overlap.check_overlaps` builds from the same
        witnesses (sorted, with per-kind counts).
    """
    converted = [
        Witness(
            kind=OverlapKind(kind),
            id_a=PrimitiveId(kind_a, idx_a),
            id_b=PrimitiveId(kind_b, idx_b),
            separation=separation,
            overlap_depth=depth,
        )
        for kind, kind_a, idx_a, kind_b, idx_b, separation, depth in witnesses
    ]
    return _build_report(converted)


__all__ = ["LayoutResult", "RoutedLine", "UNBOUNDED", "layout_guaranteed"]
