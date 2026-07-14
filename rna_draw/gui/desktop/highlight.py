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
    "add_overlap_halo",
    "add_selection_ring",
]
