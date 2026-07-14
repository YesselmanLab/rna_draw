"""Selection ring + overlap halo: the Stage-1 display marks.

Selection used to FILL the nucleotide disk teal (hiding the fill color and
the letter -- the exact thing the user is editing), and overlap used to fill
it red, so the two fought over one pixel. Both marks are now stroked,
UNFILLED ellipses drawn just outside the disk/glyph instead: a teal RING for
selection, a translucent red HALO (further out) for overlap. Neither carries
nucleotide-index data, so neither ever enters the nt hit-test in
``scene_view.py``, and because they sit at different radii the two COMPOSE --
a residue that is both selected and overlapping shows both marks at once.

``SELECT_TEAL`` / ``OVERLAP_RED`` are the single source of truth for these
two colors (``theme.SELECT_TEAL`` is the one hex literal); ``scene_view``
re-exports both for backward compatibility.
"""

from __future__ import annotations

import math

from PySide6 import QtCore, QtGui, QtWidgets

from .theme import SELECT_TEAL as _SELECT_TEAL_HEX

SELECT_TEAL = QtGui.QColor(_SELECT_TEAL_HEX)
OVERLAP_RED = QtGui.QColor("#e5484d")

# Ring (selection) geometry: stroked just outside the disk/glyph radius.
RING_GAP_FRAC = 0.19
RING_WIDTH_FRAC = 0.26
_RING_MIN_GAP = 1.5
_RING_MIN_WIDTH = 1.6
_RING_Z = 3.0

# Halo (overlap) geometry: strictly further out than the ring at every
# radius (see `test_ring_and_halo_radii_never_coincide`) so the two marks
# never collide when a residue is both selected and overlapping.
HALO_GAP_FRAC = 0.45
HALO_WIDTH_FRAC = 0.24
HALO_ALPHA = 140
_HALO_MIN_GAP = 3.0
_HALO_MIN_WIDTH = 1.6
_HALO_Z = -1.0


def _stroked_ellipse(
    scene: QtWidgets.QGraphicsScene,
    center: QtCore.QPointF,
    radius: float,
    pen: QtGui.QPen,
    z: float,
) -> QtWidgets.QGraphicsEllipseItem:
    """Add an unfilled, stroked ellipse of ``radius`` centered at ``center``.

    Carries no nucleotide-index data, so it never enters the nt hit-test.
    """
    item = QtWidgets.QGraphicsEllipseItem(
        center.x() - radius, center.y() - radius, 2 * radius, 2 * radius
    )
    item.setPen(pen)
    item.setBrush(QtGui.QBrush(QtCore.Qt.BrushStyle.NoBrush))
    item.setZValue(z)
    scene.addItem(item)
    return item


def add_selection_ring(
    scene: QtWidgets.QGraphicsScene, center: QtCore.QPointF, radius: float
) -> QtWidgets.QGraphicsEllipseItem:
    """Draw a teal ring just outside ``radius`` -- the sole selection mark.

    The fill/glyph it rings is left completely untouched; the ring is the
    ONLY visual difference between a selected and unselected nucleotide.
    """
    gap = max(_RING_MIN_GAP, radius * RING_GAP_FRAC)
    width = max(_RING_MIN_WIDTH, radius * RING_WIDTH_FRAC)
    pen = QtGui.QPen(SELECT_TEAL, width)
    return _stroked_ellipse(scene, center, radius + gap, pen, _RING_Z)


def add_overlap_halo(
    scene: QtWidgets.QGraphicsScene, center: QtCore.QPointF, radius: float
) -> QtWidgets.QGraphicsEllipseItem:
    """Draw a translucent red halo outside ``radius`` -- the overlap mark.

    Sits further out than `add_selection_ring` so a residue that is both
    selected and overlapping shows both marks distinctly.
    """
    gap = max(_HALO_MIN_GAP, radius * HALO_GAP_FRAC)
    width = max(_HALO_MIN_WIDTH, radius * HALO_WIDTH_FRAC)
    color = QtGui.QColor(OVERLAP_RED)
    color.setAlpha(HALO_ALPHA)
    pen = QtGui.QPen(color, width)
    return _stroked_ellipse(scene, center, radius + gap, pen, _HALO_Z)


__all__ = [
    "HALO_ALPHA",
    "HALO_GAP_FRAC",
    "HALO_WIDTH_FRAC",
    "OVERLAP_RED",
    "RING_GAP_FRAC",
    "RING_WIDTH_FRAC",
    "SELECT_TEAL",
    "HIGHLIGHT_MARGIN_FRAC",
    "add_highlight_region",
    "add_overlap_halo",
    "add_selection_region",
    "add_selection_ring",
    "region_path",
    "selection_region_path",
]


# -- persistent highlight REGION ---------------------------------------------
#
# A highlight marks a REGION (a motif, a domain, a helix) -- not a bag of
# unrelated residues. Drawing one translucent disk per residue made a group read
# as a lumpy chain of overlapping blobs with no outline; the region has to read
# as ONE shape wrapping the whole group, with the letters sitting on top of it.
# So the per-residue circles are UNITED into a single path, which naturally
# follows the backbone and closes the gaps between consecutive residues.

#: The region hugs the DRAWN extent (a SPHERES disk's drawn radius --
#: `node_r * sphere_scale` -- or a LETTERS glyph's measured half-extent; see
#: `RnaScene.build`, which threads the right one through) plus a MARGIN, not
#: a fraction of the drawn extent itself. The old fraction-of-node_r formula
#: sized the ring off the LAYOUT radius while the sphere is drawn at
#: `node_r * sphere_scale` -- at the (then-)default 100% that left only a
#: ~1.2px sliver, invisible behind the sphere, and above 112% the sphere burst
#: out of its own highlight entirely. The margin itself is a fraction of the
#: layout `node_r` (a stable, sphere-scale-independent reference), so the band
#: stays a genuinely visible width at every sphere size instead of vanishing
#: or blowing out.
HIGHLIGHT_MARGIN_FRAC = 0.45
_HIGHLIGHT_MIN_MARGIN = 3.0
#: Cap on a Catmull-Rom control-point offset, as a fraction of the segment it
#: belongs to. Uniform Catmull-Rom OVERSHOOTS at a sharp turn (a hairpin), and
#: an overshooting spine loops back on itself -- which the sweep then renders as
#: a keyhole notch. Clamping the tangents keeps the curve inside its segments.
_TANGENT_CAP = 0.34
_HIGHLIGHT_FILL_ALPHA = 78
_HIGHLIGHT_EDGE_ALPHA = 210
_HIGHLIGHT_EDGE_WIDTH_FRAC = 0.16
_HIGHLIGHT_MIN_EDGE_WIDTH = 1.2
#: Below the nucleotide disks (which sit at z >= 0) so the residues, their
#: letters and their pair rungs all draw ON TOP of the region.
_HIGHLIGHT_Z = -2.0


def _consecutive_runs(indices: list[int]) -> list[list[int]]:
    """Split sorted `indices` into runs of consecutive integers.

    A highlight over a helix covers TWO strands, so its indices are not one
    contiguous run -- each strand must be smoothed along its own backbone, and
    the two must not be joined by a bar cutting across the drawing.
    """
    runs: list[list[int]] = []
    for i in sorted(indices):
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    return runs


def _margin(node_r: float) -> float:
    """A visible band width, a fraction of the layout `node_r` (never the
    drawn/scaled extent -- see `HIGHLIGHT_MARGIN_FRAC`)."""
    return max(node_r * HIGHLIGHT_MARGIN_FRAC, _HIGHLIGHT_MIN_MARGIN)


def region_path(
    centers: dict[int, QtCore.QPointF],
    indices: list[int],
    extent_radius: float,
    node_r: float | None = None,
) -> QtGui.QPainterPath:
    """The merged HIGHLIGHT region path for `indices`.

    ONE smooth band, swept along a curve that passes exactly THROUGH each
    residue center, per run of CONSECUTIVE indices -- see `_swept_region` for
    the actual sweep. `extent_radius` is the DRAWN extent driving the region's
    inner edge (a SPHERES disk's drawn radius `node_r * sphere_scale`, or the
    measured glyph extent in LETTERS mode -- `RnaScene.build` picks the right
    one); `node_r` is the layout radius the margin is sized off (defaults to
    `extent_radius` when the caller has no separate layout scale, e.g. a bare
    unit test).
    """
    radius = extent_radius + _margin(node_r if node_r is not None else extent_radius)
    return _swept_region(centers, indices, radius)


def selection_region_path(
    centers: dict[int, QtCore.QPointF],
    indices: list[int],
    extent_radius: float,
    node_r: float | None = None,
) -> QtGui.QPainterPath:
    """The merged SELECTION region path for `indices` in LETTERS mode.

    Reuses the same constant-width Catmull-Rom sweep as `region_path` (so
    adjacent selected glyphs MERGE smoothly instead of each growing its own
    colliding ring -- the tangle the per-glyph ring produced once letters
    became twice as big). The gap over `extent_radius` (the caller's measured
    glyph footprint) is sized off the layout `node_r` the same way the
    highlight's margin is (see `region_path`), so the ring reads as a
    consistent width regardless of letter size, rather than one that swells
    or shrinks with the glyph it rings.
    """
    base = node_r if node_r is not None else extent_radius
    gap = max(_RING_MIN_GAP, base * RING_GAP_FRAC)
    return _swept_region(centers, indices, extent_radius + gap)


def _swept_region(
    centers: dict[int, QtCore.QPointF], indices: list[int], radius: float
) -> QtGui.QPainterPath:
    """ONE constant-width sweep of `radius` through `indices`, run by run.

    No per-residue circles: a constant-width sweep already covers every
    residue, and pasting circles on top made each nucleotide BULGE out of the
    band (the "bump at each nucleotide"). Non-consecutive indices (a helix's
    two strands, a scattered set) each get their own run, so no bar is ever
    drawn straight across the middle of the drawing between them.
    """
    region = QtGui.QPainterPath()

    def _merge(other: QtGui.QPainterPath) -> None:
        nonlocal region
        region = other if region.isEmpty() else region.united(other)

    stroker = QtGui.QPainterPathStroker()
    stroker.setWidth(2 * radius)
    stroker.setCapStyle(QtCore.Qt.PenCapStyle.RoundCap)
    stroker.setJoinStyle(QtCore.Qt.PenJoinStyle.RoundJoin)

    for run in _consecutive_runs(indices):
        pts = [centers[i] for i in run if i in centers]
        if not pts:
            continue
        if len(pts) == 1:  # a lone residue has no spine to sweep -- just a disc
            blob = QtGui.QPainterPath()
            blob.addEllipse(pts[0], radius, radius)
            _merge(blob)
            continue
        _merge(stroker.createStroke(_smooth_spine(pts)))
    return _fill_holes(region.simplified())


def _fill_holes(path: QtGui.QPainterPath) -> QtGui.QPainterPath:
    """Return `path` with any enclosed holes filled in.

    Where the backbone makes a tight turn (a hairpin), the swept region curls
    around and encloses a gap, which `simplified()` faithfully renders as a
    HOLE -- a donut punched in the middle of the highlight, which is not what a
    motif highlight means. Re-uniting every subpath as a SOLID polygon fills
    those holes: the hole's own contour, treated as filled, merges back into the
    outer contour.
    """
    solid = QtGui.QPainterPath()
    for poly in path.toSubpathPolygons():
        sub = QtGui.QPainterPath()
        sub.addPolygon(poly)
        sub.closeSubpath()
        solid = sub if solid.isEmpty() else solid.united(sub)
    return solid if not solid.isEmpty() else path


def _smooth_spine(pts: list[QtCore.QPointF]) -> QtGui.QPainterPath:
    """A Catmull-Rom curve passing exactly THROUGH every point in `pts`.

    It must INTERPOLATE the residue centers, not merely be guided by them. The
    obvious construction -- a quadratic using each center as a CONTROL point --
    pulls the curve to the INSIDE of every residue, so a constant-width sweep no
    longer covers them; that is why circles then had to be pasted at each center,
    and those circles are exactly what made the contour bumpy.

    Catmull-Rom passes through each point, so ONE constant-width sweep covers
    every residue and the contour is smooth end to end. Converted to cubic
    Beziers with the standard tangent (p[i+1] - p[i-1]) / 6; the ends are clamped
    (duplicated) so the curve starts and finishes exactly on the run.
    """
    spine = QtGui.QPainterPath(pts[0])
    if len(pts) == 2:
        spine.lineTo(pts[1])
        return spine
    padded = [pts[0], *pts, pts[-1]]  # clamp the ends
    for i in range(1, len(padded) - 2):
        p0, p1, p2, p3 = padded[i - 1], padded[i], padded[i + 1], padded[i + 2]
        seg = math.hypot(p2.x() - p1.x(), p2.y() - p1.y())
        c1 = _offset(p1, p2.x() - p0.x(), p2.y() - p0.y(), seg)
        c2 = _offset(p2, p1.x() - p3.x(), p1.y() - p3.y(), seg)
        spine.cubicTo(c1, c2, p2)
    return spine


def _offset(anchor: QtCore.QPointF, dx: float, dy: float, seg: float) -> QtCore.QPointF:
    """`anchor` + the Catmull-Rom tangent (dx, dy)/6, CAPPED to `_TANGENT_CAP * seg`.

    Without the cap, a sharp turn produces a control point further away than the
    segment itself, the cubic loops back on itself, and the swept band shows a
    keyhole notch at every hairpin.
    """
    tx, ty = dx / 6.0, dy / 6.0
    length = math.hypot(tx, ty)
    limit = _TANGENT_CAP * seg
    if length > limit > 0.0:
        tx *= limit / length
        ty *= limit / length
    return QtCore.QPointF(anchor.x() + tx, anchor.y() + ty)


def add_highlight_region(
    scene: QtWidgets.QGraphicsScene,
    centers: dict[int, QtCore.QPointF],
    indices: list[int],
    extent_radius: float,
    node_r: float,
    color: QtGui.QColor,
) -> QtWidgets.QGraphicsPathItem | None:
    """Add ONE merged, outlined region enclosing `indices`; return the item.

    Filled translucently and stroked in the same hue at higher alpha, so the
    region has a definite edge (as in a published motif highlight). Sits BELOW
    the disks, so residues and letters read on top of it. `extent_radius` is
    the DRAWN extent (disk or glyph, see `region_path`); `node_r` is the
    layout radius the margin/edge-width are scaled off.

    Non-interactive: carries no nucleotide index, so it never enters the nt
    hit-test. Returns None when nothing resolvable is highlighted.
    """
    region = region_path(centers, indices, extent_radius, node_r)
    if region.isEmpty():
        return None

    fill = QtGui.QColor(color)
    fill.setAlpha(_HIGHLIGHT_FILL_ALPHA)
    edge = QtGui.QColor(color)
    edge.setAlpha(_HIGHLIGHT_EDGE_ALPHA)
    width = max(node_r * _HIGHLIGHT_EDGE_WIDTH_FRAC, _HIGHLIGHT_MIN_EDGE_WIDTH)

    item = QtWidgets.QGraphicsPathItem(region)
    item.setBrush(QtGui.QBrush(fill))
    item.setPen(QtGui.QPen(edge, width, QtCore.Qt.PenStyle.SolidLine))
    item.setZValue(_HIGHLIGHT_Z)
    scene.addItem(item)
    return item


# -- LETTERS-mode selection: ONE merged region, not N colliding rings --------
#
# There is no disk to ring in LETTERS mode, so a per-glyph `add_selection_ring`
# was used instead -- but adjacent glyphs sit only ~2*node_r apart, and once
# the letters doubled in size (the default-is-the-max change) any per-glyph
# ring collided into an unreadable tangle for a multi-residue selection. The
# fix reuses the SAME merged Catmull-Rom sweep the highlight regions use, so a
# selection reads as one smooth teal band instead of a pile of overlapping
# circles -- SPHERES mode keeps its per-disk rings (opaque disks read fine).

_SELECTION_REGION_FILL_ALPHA = 55
_SELECTION_REGION_EDGE_ALPHA = 225
#: Below the letters (z=1) but above the highlight region (z=-2) -- the same
#: layer as the overlap halo, so selection/highlight/overlap all stack in a
#: sensible, readable order under the glyph.
_SELECTION_REGION_Z = -1.0


def add_selection_region(
    scene: QtWidgets.QGraphicsScene,
    centers: dict[int, QtCore.QPointF],
    indices: list[int],
    extent_radius: float,
    node_r: float | None = None,
) -> QtWidgets.QGraphicsPathItem | None:
    """Add ONE merged, outlined teal region marking `indices` as selected.

    The LETTERS-mode analogue of `add_selection_ring`: fill/glyph color is
    untouched (the region is a separate, translucent shape drawn BELOW the
    glyphs), and it never carries a nucleotide index, so it never enters the
    nt hit-test. `node_r` sizes the ring's gap consistently across letter
    sizes (see `selection_region_path`); defaults to `extent_radius` when
    omitted. Returns None when nothing resolvable is selected.
    """
    region = selection_region_path(centers, indices, extent_radius, node_r)
    if region.isEmpty():
        return None

    fill = QtGui.QColor(SELECT_TEAL)
    fill.setAlpha(_SELECTION_REGION_FILL_ALPHA)
    edge = QtGui.QColor(SELECT_TEAL)
    edge.setAlpha(_SELECTION_REGION_EDGE_ALPHA)
    width = max(_RING_MIN_WIDTH, extent_radius * RING_WIDTH_FRAC)

    item = QtWidgets.QGraphicsPathItem(region)
    item.setBrush(QtGui.QBrush(fill))
    item.setPen(QtGui.QPen(edge, width, QtCore.Qt.PenStyle.SolidLine))
    item.setZValue(_SELECTION_REGION_Z)
    scene.addItem(item)
    return item
