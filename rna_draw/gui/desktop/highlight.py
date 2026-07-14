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
    "HIGHLIGHT_RADIUS_FRAC",
    "add_highlight_region",
    "add_overlap_halo",
    "add_selection_ring",
    "region_path",
]


# -- persistent highlight REGION ---------------------------------------------
#
# A highlight marks a REGION (a motif, a domain, a helix) -- not a bag of
# unrelated residues. Drawing one translucent disk per residue made a group read
# as a lumpy chain of overlapping blobs with no outline; the region has to read
# as ONE shape wrapping the whole group, with the letters sitting on top of it.
# So the per-residue circles are UNITED into a single path, which naturally
# follows the backbone and closes the gaps between consecutive residues.

#: Region-circle radius as a fraction of node_r. Big enough that consecutive
#: residues' circles overlap and fuse into one contour, rather than pinching
#: into a chain of beads.
HIGHLIGHT_RADIUS_FRAC = 1.75
_HIGHLIGHT_MIN_RADIUS = 9.0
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


def region_path(
    centers: dict[int, QtCore.QPointF], indices: list[int], node_r: float
) -> QtGui.QPainterPath:
    """The merged region path for `indices` -- circles UNION smoothed backbone runs.

    Circles alone pinch into a scalloped chain of beads (and can even leave
    holes) because consecutive residues sit ~2*node_r apart. Sweeping a
    round-capped stroke of the same width along each run of CONSECUTIVE indices
    fills those pinches, giving the smooth motif contour a hand-drawn highlight
    has. Non-consecutive indices (a helix's two strands, a scattered set) get
    their own runs, so no bar is ever drawn across the middle of the drawing.
    """
    radius = max(node_r * HIGHLIGHT_RADIUS_FRAC, _HIGHLIGHT_MIN_RADIUS)
    region = QtGui.QPainterPath()

    def _merge(other: QtGui.QPainterPath) -> None:
        nonlocal region
        region = other if region.isEmpty() else region.united(other)

    for run in _consecutive_runs(indices):
        pts = [centers[i] for i in run if i in centers]
        if not pts:
            continue
        for p in pts:
            blob = QtGui.QPainterPath()
            blob.addEllipse(p, radius, radius)
            _merge(blob)
        if len(pts) >= 2:  # sweep the backbone so the beads fuse smoothly
            spine = QtGui.QPainterPath(pts[0])
            for p in pts[1:]:
                spine.lineTo(p)
            stroker = QtGui.QPainterPathStroker()
            stroker.setWidth(2 * radius)
            stroker.setCapStyle(QtCore.Qt.PenCapStyle.RoundCap)
            stroker.setJoinStyle(QtCore.Qt.PenJoinStyle.RoundJoin)
            _merge(stroker.createStroke(spine))
    return region.simplified()


def add_highlight_region(
    scene: QtWidgets.QGraphicsScene,
    centers: dict[int, QtCore.QPointF],
    indices: list[int],
    node_r: float,
    color: QtGui.QColor,
) -> QtWidgets.QGraphicsPathItem | None:
    """Add ONE merged, outlined region enclosing `indices`; return the item.

    Filled translucently and stroked in the same hue at higher alpha, so the
    region has a definite edge (as in a published motif highlight). Sits BELOW
    the disks, so residues and letters read on top of it.

    Non-interactive: carries no nucleotide index, so it never enters the nt
    hit-test. Returns None when nothing resolvable is highlighted.
    """
    region = region_path(centers, indices, node_r)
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
