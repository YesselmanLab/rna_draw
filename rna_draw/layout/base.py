"""Layout result types and the structure / geometry helpers callers share.

`LayoutResult` and `RoutedLine` are what `rna_draw.layout.layout_guaranteed`
returns; the helpers screen structures (`is_pseudoknot_free`,
`has_empty_loop`) and rescale checker geometry (`params_at_node_r`).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from rna_draw.overlap import OverlapKind, OverlapParams, OverlapReport

PSEUDOKNOT_BRACKETS = "()."


@dataclass(frozen=True)
class RoutedLine:
    """A non-overlapping routed connector between two crossing-paired nts (PK-A).

    Produced only by the pseudoknot layout path (`rna_draw.layout.
    pseudoknot`) when a crossing pair cannot be drawn as a clean, straight
    in-plane connector (PK-B); the renderer strokes `points` as a polyline
    instead of a single straight pair capsule.

    Args:
        i: 5' nucleotide index this line connects.
        j: 3' nucleotide index this line connects.
        points: Sampled polyline vertices in layout units, in order;
            `points[0]` sits at nucleotide `i`'s position and `points[-1]`
            at nucleotide `j`'s.
    """

    i: int
    j: int
    points: list[tuple[float, float]]


@dataclass
class LayoutResult:
    """The outcome of `rna_draw.layout.layout_guaranteed`.

    Honest contract: either `report.passed and not flagged` (a primary tier
    produced a checker-clean layout), or `flagged is True` (a fallback tier,
    a pseudoknot with unplaced crossings, or an invalid structure) -- never
    a silent overlap.

    Args:
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.
        engine_name: The tier that produced `x`/`y`: `"production"`,
            `"constructive"`, `"pseudoknot"`, `"fallback"`, `"circle_plot"`,
            `"arc_plot"`, or `"empty"` for a zero-length structure.
        report: The overlap report computed at `node_r` against `pair_map`
            (the circle and arc plots exclude pair capsules).
        flagged: True if the result is not a checker-clean primary layout.
            On the pseudoknot path, `False` only if every crossing stem
            became a clean in-plane connector.
        node_r: The disk radius the report was computed at -- the renderer
            MUST draw disks at this same radius (gate radius == render
            radius), so a clean report can never describe a differently
            rendered layout.
        pair_map: The drawn base-pair map. `layout_guaranteed` always sets
            it; on the pseudoknot path it can keep `[]{}<>` pairs and drop
            `()` ones, so a renderer MUST prefer it whenever it is not
            `None`. `None` (results rebuilt from a saved document or a GUI
            edit) means the `()`-only `get_pairmap_from_secstruct` view.
        crossing_pairs: The subset of `pair_map` that are PK-B in-plane
            crossing connectors (drawn in a distinct color); empty off the
            pseudoknot tier.
        crossing_lines: PK-A routed polylines the renderer must additionally
            stroke; empty off the pseudoknot tier.
    """

    x: list[float]
    y: list[float]
    engine_name: str
    report: OverlapReport
    flagged: bool
    node_r: float
    pair_map: list[int] | None = None
    crossing_pairs: list[tuple[int, int]] = field(default_factory=list)
    crossing_lines: list[RoutedLine] = field(default_factory=list)


def is_pseudoknot_free(secstruct: str) -> bool:
    """Check that `secstruct` uses only `().` and is well-nested.

    Args:
        secstruct: Dot-bracket secondary structure.

    Returns:
        True iff every character is in `"()."` and parentheses balance
        (never go negative, end at zero). Pseudoknot bracket types
        (`[]{}<>`) or unbalanced `()` make this False.
    """
    depth = 0
    for char in secstruct:
        if char not in PSEUDOKNOT_BRACKETS:
            return False
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth < 0:
                return False
    return depth == 0


def has_empty_loop(secstruct: str) -> bool:
    """Check whether `secstruct` contains a pair with no loop nucleotides.

    A bare `"()"` substring crashes `RNARenderer.setup_tree` and hangs the
    puzzler, so callers that drive them directly screen it out.

    Args:
        secstruct: Dot-bracket secondary structure.

    Returns:
        True if `"()"` occurs anywhere in `secstruct`.
    """
    return "()" in secstruct


def params_at_node_r(params: OverlapParams, node_r: float) -> OverlapParams:
    """Rescale `OverlapParams` to a different `node_r`, preserving ratios.

    Lets callers gate at the EXACT radius a layout resolved (and the
    renderer draws at), not a fresh default `OverlapParams()`.

    Args:
        params: Reference geometry; its half-width-to-`node_r` ratios are
            preserved.
        node_r: The target disk radius.

    Returns:
        `OverlapParams` at `node_r`, with `backbone_half_width` and
        `pair_half_width` scaled to match `params`'s own ratios, and
        `params.tol` carried through unchanged.
    """
    target = params.node_r
    bb_ratio = params.backbone_half_width / target if target else 0.75
    pr_ratio = params.pair_half_width / target if target else 0.75
    return OverlapParams(
        node_r=node_r,
        backbone_half_width=bb_ratio * node_r,
        pair_half_width=pr_ratio * node_r,
        tol=params.tol,
    )


def empty_report() -> OverlapReport:
    """Build a zero-witness `OverlapReport` placeholder.

    For results rebuilt without a check (saved documents, empty drawings),
    since `check_overlaps` rejects empty coordinate input.

    Returns:
        An `OverlapReport` with no witnesses and every `OverlapKind` count
        at zero.
    """
    return OverlapReport(witnesses=[], counts_by_kind={kind: 0 for kind in OverlapKind})


__all__ = [
    "LayoutResult",
    "RoutedLine",
    "is_pseudoknot_free",
    "has_empty_loop",
    "empty_report",
    "params_at_node_r",
]
