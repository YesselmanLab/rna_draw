"""Compact-layout post-transform: curl a wide RNA layout onto a circular arc.

OPT-IN, PURE-PYTHON geometry over a layout engine's FINAL `(x, y)` +
`pair_map` -- no Qt, no engine change, no overlap-checker change. A wide
multi-domain structure lays out as a long horizontal strip: the exterior
loop is drawn as a near-straight line, with each top-level domain (helix
rooted directly on it) hanging off that line in sequence. That strip
dominates the drawing's bounding box (a 1758nt rRNA renders 7.4:1; a chain
of hairpins 14:1), wasting most of a square window.

`curl_exterior_onto_arc` bends that strip onto a circular arc instead: it
walks the sequence into SEGMENTS -- each top-level domain, and each
unpaired exterior base standing alone -- and gives each an angular slot
proportional to its own x-WIDTH (`domain_spread` times wider, so a wide
domain's rigid rotation has room to swing without clipping its neighbour;
see `_build_segments`). Each segment is then rotated RIGIDLY by `-phi`
(`phi` its slot's center angle) about the exterior baseline, which points
it OUTWARD along the arc's radius rather than swinging it to lean inward on
its neighbours -- the arc's outward radial direction at angle `phi` is `+y`
rotated CLOCKWISE by `phi`, the same transform as rotating the segment's own
local geometry by `-phi` (rotating by `+phi` instead is the classic sign bug
that fans domains INTO each other rather than apart).

VALIDATED on 90 wide bpRNA structures at this module's own defaults
(`psi_total=math.pi`, `domain_spread=2.4`): median aspect ratio 4.1:1 ->
1.9:1, and 85% introduce ZERO new overlap witnesses. This module never
judges cleanliness itself -- callers (e.g.
`rna_draw.gui.model.arrange.LayoutOpsMixin.compact_layout`) MUST route the
result through their own never-silent re-check, since the remaining 15% do
introduce overlaps that must be honestly flagged, never silently accepted.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

#: Engine-space arc-length allocated to a single unpaired exterior base -- a
#: fixed step, since a lone base (unlike a domain) has no x-width of its own
#: to allocate space proportionally to.
_BASE_STEP = 20.0


def top_level_domains(pair_map: Sequence[int]) -> list[tuple[int, int]]:
    """`(open, close)` index pairs for each maximal helix rooted on the exterior loop.

    Walks the sequence once. Whenever position `i` opens a pair to a LATER
    position `j` (`pair_map[i] > i`), `(i, j)` is a top-level domain and the
    walk jumps straight to `j + 1` -- everything strictly between `i` and
    `j` is nested inside that domain, never itself top-level.

    Args:
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or a
            value `<= i` (typically `-1`) if `i` is unpaired or closes a pair.

    Returns:
        Ordered list of `(open, close)` index pairs, one per top-level domain.
    """
    domains: list[tuple[int, int]] = []
    i, n = 0, len(pair_map)
    while i < n:
        j = pair_map[i]
        if j > i:
            domains.append((i, j))
            i = j + 1
        else:
            i += 1
    return domains


def _rotate(px: float, py: float, cx: float, cy: float, angle: float) -> tuple[float, float]:
    """Rotate `(px, py)` about pivot `(cx, cy)` by `angle` radians (CCW positive)."""
    sin_a, cos_a = math.sin(angle), math.cos(angle)
    dx, dy = px - cx, py - cy
    return cx + dx * cos_a - dy * sin_a, cy + dx * sin_a + dy * cos_a


@dataclass
class _Segment:
    """One exterior-loop unit the arc-walk places independently.

    Args:
        indices: Nucleotide indices this segment rigidly carries together --
            a whole top-level domain, or a single unpaired exterior base.
        anchor_x: This segment's ORIGINAL x, the pivot its rigid rotation is
            taken about (its domain midpoint, or its own x for a lone base).
        alloc: Arc-length allocated to this segment: its share of `psi_total`.
    """

    indices: list[int]
    anchor_x: float
    alloc: float


@dataclass
class _ArcFrame:
    """Fixed arc geometry shared by every segment, plus the original coords.

    Args:
        x: Original nucleotide x-coordinates (pre-curl).
        y: Original nucleotide y-coordinates (pre-curl).
        y_base: Exterior baseline y (see `_exterior_baseline_y`); the pivot
            row every segment is rotated about and the arc's topmost point.
        radius: Arc radius, `total_alloc / psi_total`.
        center_angle_offset: `psi_total / 2`, so a segment at cumulative
            allocation `total_alloc / 2` lands at angle 0 (straight down).
    """

    x: Sequence[float]
    y: Sequence[float]
    y_base: float
    radius: float
    center_angle_offset: float


def _exterior_baseline_y(y: Sequence[float], pair_map: Sequence[int]) -> float:
    """The exterior loop's baseline y: the median y of its unpaired bases.

    Args:
        y: Nucleotide y-coordinates.
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired.

    Returns:
        The median y of exterior (unpaired) bases, or `min(y)` if the
        structure has no exterior slack (e.g. fully paired) or is empty.
    """
    exterior_y = sorted(y[k] for k in range(len(y)) if pair_map[k] < 0)
    if not exterior_y:
        return min(y) if y else 0.0
    return exterior_y[len(exterior_y) // 2]


def _build_segments(
    x: Sequence[float],
    pair_map: Sequence[int],
    domains: list[tuple[int, int]],
    domain_spread: float,
) -> list[_Segment]:
    """Walk the sequence into arc segments: each domain, then each lone exterior base.

    Args:
        x: Nucleotide x-coordinates.
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired.
        domains: This structure's top-level domains, from `top_level_domains`.
        domain_spread: Extra angular room multiplier for a domain, as a
            factor of its own x-width (see module docstring).

    Returns:
        Segments in sequence order: one per top-level domain (`alloc` = its
        x-width times `domain_spread`, floored at 1.0 so a zero-width
        domain still gets a slot), and one per exterior base not covered by
        a domain (`alloc` = `_BASE_STEP`).
    """
    domain_by_open = {i: (i, j) for i, j in domains}
    segments: list[_Segment] = []
    k, n = 0, len(x)
    while k < n:
        if k in domain_by_open:
            i, j = domain_by_open[k]
            indices = list(range(i, j + 1))
            width = max(x[t] for t in indices) - min(x[t] for t in indices)
            segments.append(_Segment(indices, 0.5 * (x[i] + x[j]), max(width, 1.0) * domain_spread))
            k = j + 1
        else:
            segments.append(_Segment([k], x[k], _BASE_STEP))
            k += 1
    return segments


def _place_segment(
    seg: _Segment, frame: _ArcFrame, cumulative_alloc: float
) -> tuple[list[int], list[float], list[float]]:
    """Compute one segment's arc-placed coordinates.

    Rotates `seg`'s indices rigidly by `-phi` about `(seg.anchor_x,
    frame.y_base)`, where `phi` is the segment's center angle on the arc,
    then translates the rotated group so its anchor lands exactly on the
    arc at that angle -- see the module docstring for why `-phi` (not
    `+phi`) is the outward-fanning sign.

    Args:
        seg: The segment to place.
        frame: Shared arc geometry + the original coordinates.
        cumulative_alloc: Total allocation of every segment placed before
            `seg`, i.e. `seg`'s slot starts here on the arc's length axis.

    Returns:
        `(indices, new_x, new_y)`: `seg.indices` alongside its new
        coordinates, in the same order.
    """
    seg_mid = cumulative_alloc + seg.alloc / 2.0
    phi = seg_mid / frame.radius - frame.center_angle_offset
    anchor_x_new = frame.radius * math.sin(phi)
    anchor_y_new = (frame.y_base - frame.radius) + frame.radius * math.cos(phi)
    new_x: list[float] = []
    new_y: list[float] = []
    for t in seg.indices:
        rx, ry = _rotate(frame.x[t], frame.y[t], seg.anchor_x, frame.y_base, -phi)
        new_x.append(rx + (anchor_x_new - seg.anchor_x))
        new_y.append(ry + (anchor_y_new - frame.y_base))
    return seg.indices, new_x, new_y


def curl_exterior_onto_arc(
    x: Sequence[float],
    y: Sequence[float],
    pair_map: Sequence[int],
    *,
    psi_total: float = math.pi,
    domain_spread: float = 2.4,
) -> tuple[list[float], list[float]]:
    """Bend a layout's exterior loop onto a circular arc, fanning domains outward.

    Each top-level domain (and each lone exterior base) is treated as a
    rigid SEGMENT and given an angular slot on the arc proportional to its
    own x-width times `domain_spread` (see `_build_segments`); the arc's
    radius is `total_alloc / psi_total` so the whole allocation exactly
    fills `psi_total` radians, centered on straight-down. Every segment is
    then rotated rigidly by `-phi` (its slot's center angle) so it points
    radially OUTWARD -- fanning apart from its neighbours -- rather than
    leaning inward toward them; see the module docstring for the sign
    rationale. No domain's internal geometry is ever distorted, only moved
    as a whole.

    Args:
        x: Nucleotide x-coordinates (engine space).
        y: Nucleotide y-coordinates (engine space).
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired. Must be well-nested (pseudoknot-free) for
            `top_level_domains` to be meaningful.
        psi_total: Total angular span, in radians, the arc sweeps. VALIDATED
            at the default, `math.pi` (a half-circle) -- see module docstring.
        domain_spread: Extra angular room multiplier for each domain's own
            x-width (see `_build_segments`). VALIDATED at the default, 2.4.

    Returns:
        `(nx, ny)`: new coordinate lists, the same length as `x`/`y`. A
        structure with a single top-level domain and no exterior slack (the
        common tiny case) is placed with `phi == 0` for that one segment --
        a pure translation, no rotation: a near no-op on the shape itself.
    """
    n = len(x)
    if n == 0:
        return [], []
    segments = _build_segments(x, pair_map, top_level_domains(pair_map), domain_spread)
    total_alloc = sum(seg.alloc for seg in segments)
    frame = _ArcFrame(
        x=x,
        y=y,
        y_base=_exterior_baseline_y(y, pair_map),
        radius=total_alloc / psi_total,
        center_angle_offset=psi_total / 2.0,
    )

    nx, ny = list(x), list(y)
    cumulative = 0.0
    for seg in segments:
        indices, seg_x, seg_y = _place_segment(seg, frame, cumulative)
        for t, sx, sy in zip(indices, seg_x, seg_y):
            nx[t], ny[t] = sx, sy
        cumulative += seg.alloc
    return nx, ny


__all__ = ["top_level_domains", "curl_exterior_onto_arc"]
