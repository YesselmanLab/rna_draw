"""Table-driven base-pair rung rendering + rung hit-testing.

`draw_pair_symbol` is the ONE drawing entry point for every `PairSymbol`: it
reads `PAIR_SYMBOLS[symbol].draw` (a `basepair.DrawSpec`) and never branches
on the symbol's TYPE -- adding a new symbol to the taxonomy needs no change
here. `nearest_pair` is the rung hit-test `scene_view` uses to resolve a
click to a base pair (Stylize's pair-selection gesture).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from PySide6 import QtCore, QtGui, QtWidgets

from rna_draw.gui.model import PAIR_SYMBOLS, PairSymbol
from rna_draw.gui.model.basepair import Marker

#: A raw base-pair line, before any glyph-clearance shortening.
Point = QtCore.QPointF


@dataclass(frozen=True)
class Rung:
    """A base pair's raw endpoints + the clearance gap to leave at each end.

    Args:
        p_i: Center of nucleotide ``i`` in scene coordinates.
        p_j: Center of nucleotide ``j`` in scene coordinates.
        gap_i: Distance to shorten the drawn line by at the ``i`` end.
        gap_j: Distance to shorten the drawn line by at the ``j`` end.
    """

    p_i: Point
    p_j: Point
    gap_i: float
    gap_j: float


@dataclass(frozen=True)
class RungStyle:
    """Pen + sizing for one drawn rung.

    Args:
        color: Line/marker color.
        width: Line width.
        node_r: The layout's disk radius, used to scale marker size and the
            double-line offset (mirrors the pre-existing `gc`/wobble sizing).
        z: Z-value for the drawn items (markers sit half a step above).
        line_style: Solid/dash/dot (item 4's base-pair line-style control);
            defaults to solid so every pre-existing 4-arg call site is
            unaffected.
    """

    color: QtGui.QColor
    width: float
    node_r: float
    z: float
    line_style: QtCore.Qt.PenStyle = QtCore.Qt.PenStyle.SolidLine


def draw_pair_symbol(
    scene: QtWidgets.QGraphicsScene, rung: Rung, symbol: str, style: RungStyle
) -> None:
    """Draw one base-pair rung, entirely table-driven off `PAIR_SYMBOLS[symbol].draw`.

    Shortens the rung by `rung.gap_i`/`gap_j`, draws 1 or 2 parallel lines,
    then places 0/1/2 markers along the drawn segment (a single marker sits
    at the midpoint; two sit at 1/3 and 2/3, `markers[0]` on the ``i`` side).
    No per-symbol ``if``/``elif`` chain -- only `_marker_item` switches, and
    only on the marker SHAPE.

    Args:
        scene: The `QGraphicsScene` (or `RnaScene`) to add items to.
        rung: The rung's raw endpoints + end gaps (see `Rung`).
        symbol: A `PairSymbol` value; an unrecognized value falls back to
            ``unknown`` rather than drawing nothing.
        style: Pen color/width, node radius, and z (see `RungStyle`).
    """
    try:
        spec = PAIR_SYMBOLS[PairSymbol(symbol)].draw
    except ValueError:
        spec = PAIR_SYMBOLS[PairSymbol.UNKNOWN].draw
    segment = _shorten(rung.p_i, rung.p_j, rung.gap_i, rung.gap_j)
    if segment is None:
        return
    s, e = segment
    pen = QtGui.QPen(style.color, style.width, style.line_style)
    _draw_rung_lines(scene, s, e, spec.lines, style, pen)
    _place_markers(scene, s, e, spec.markers, spec.filled, style, pen)


def _shorten(p_i: Point, p_j: Point, gap_i: float, gap_j: float) -> tuple[Point, Point] | None:
    """The rung's drawn endpoints after shortening by the end gaps, or None."""
    dx, dy = p_j.x() - p_i.x(), p_j.y() - p_i.y()
    length = math.hypot(dx, dy)
    if length <= gap_i + gap_j:
        return None
    ux, uy = dx / length, dy / length
    s = QtCore.QPointF(p_i.x() + ux * gap_i, p_i.y() + uy * gap_i)
    e = QtCore.QPointF(p_j.x() - ux * gap_j, p_j.y() - uy * gap_j)
    return s, e


def _draw_rung_lines(
    scene: QtWidgets.QGraphicsScene,
    s: Point,
    e: Point,
    lines: int,
    style: RungStyle,
    pen: QtGui.QPen,
) -> None:
    """Draw 1 (single rung) or 2 (GC-style parallel double rung) lines."""
    if lines <= 1:
        item = scene.addLine(QtCore.QLineF(s, e), pen)
        item.setZValue(style.z)
        return
    _, _, px, py = _direction(s, e)
    off = max(1.2, style.node_r * 0.16)
    for sgn in (-1.0, 1.0):
        ox, oy = px * off * sgn, py * off * sgn
        item = scene.addLine(QtCore.QLineF(s.x() + ox, s.y() + oy, e.x() + ox, e.y() + oy), pen)
        item.setZValue(style.z)


def _place_markers(
    scene: QtWidgets.QGraphicsScene,
    s: Point,
    e: Point,
    markers: tuple[Marker, ...],
    filled: bool,
    style: RungStyle,
    pen: QtGui.QPen,
) -> None:
    """Place 0/1/2 markers along the drawn segment ``s -> e``."""
    if not markers:
        return
    fractions = (0.5,) if len(markers) == 1 else (1.0 / 3.0, 2.0 / 3.0)
    ux, uy, _, _ = _direction(s, e)
    r = max(1.6, style.node_r * 0.22)
    for marker, frac in zip(markers, fractions):
        cx, cy = s.x() + (e.x() - s.x()) * frac, s.y() + (e.y() - s.y()) * frac
        item = _marker_item(marker, cx, cy, r, pen, filled, (ux, uy))
        item.setZValue(style.z + 0.5)
        scene.addItem(item)


def _direction(s: Point, e: Point) -> tuple[float, float, float, float]:
    """``(ux, uy, perp_x, perp_y)`` unit vectors along and perpendicular to ``s -> e``."""
    dx, dy = e.x() - s.x(), e.y() - s.y()
    length = math.hypot(dx, dy) or 1.0
    ux, uy = dx / length, dy / length
    return ux, uy, -uy, ux


def _marker_item(
    kind: Marker,
    cx: float,
    cy: float,
    r: float,
    pen: QtGui.QPen,
    filled: bool,
    direction: tuple[float, float],
) -> QtWidgets.QAbstractGraphicsShapeItem:
    """One marker shape (circle / square / triangle), filled or open.

    A triangle points along ``direction`` (toward ``j``), per the LW glyph
    convention (``▶``/``▷``); circle and square are simple axis-aligned shapes.
    """
    brush = (
        QtGui.QBrush(QtGui.QColor(pen.color()))
        if filled
        else QtGui.QBrush(QtCore.Qt.BrushStyle.NoBrush)
    )
    item: QtWidgets.QAbstractGraphicsShapeItem
    if kind is Marker.SQUARE:
        item = QtWidgets.QGraphicsRectItem(cx - r, cy - r, 2 * r, 2 * r)
    elif kind is Marker.TRIANGLE:
        item = QtWidgets.QGraphicsPolygonItem(_triangle(cx, cy, r, direction))
    else:  # Marker.CIRCLE (and the unused Marker.NONE fallback)
        item = QtWidgets.QGraphicsEllipseItem(cx - r, cy - r, 2 * r, 2 * r)
    item.setPen(pen)
    item.setBrush(brush)
    return item


def _triangle(cx: float, cy: float, r: float, direction: tuple[float, float]) -> QtGui.QPolygonF:
    """An isoceles triangle centered at ``(cx, cy)``, apex along ``direction``."""
    ux, uy = direction
    px, py = -uy, ux
    apex = QtCore.QPointF(cx + ux * r, cy + uy * r)
    base_a = QtCore.QPointF(cx - ux * r * 0.6 + px * r * 0.65, cy - uy * r * 0.6 + py * r * 0.65)
    base_b = QtCore.QPointF(cx - ux * r * 0.6 - px * r * 0.65, cy - uy * r * 0.6 - py * r * 0.65)
    return QtGui.QPolygonF([apex, base_a, base_b])


def nearest_pair(
    segments: list[tuple[int, int, Point, Point]], point: Point, threshold: float
) -> tuple[int, int] | None:
    """The pair whose rung is closest to ``point``, within ``threshold``, or None.

    Args:
        segments: Every drawn pair's raw endpoints, as ``(i, j, p_i, p_j)``
            (see `RnaScene.pair_segments`).
        point: The click position, in the same (scene) coordinates.
        threshold: Maximum perpendicular distance to count as a hit.

    Returns:
        The ``(i, j)`` of the nearest rung within `threshold`, or None.
    """
    best: tuple[int, int] | None = None
    best_d = threshold
    for i, j, p_i, p_j in segments:
        d = _point_segment_distance(point, p_i, p_j)
        if d <= best_d:
            best_d, best = d, (i, j)
    return best


def _point_segment_distance(point: Point, a: Point, b: Point) -> float:
    """Shortest distance from `point` to the segment `a -> b`."""
    dx, dy = b.x() - a.x(), b.y() - a.y()
    length_sq = dx * dx + dy * dy
    if length_sq <= 1e-9:
        return math.hypot(point.x() - a.x(), point.y() - a.y())
    t = ((point.x() - a.x()) * dx + (point.y() - a.y()) * dy) / length_sq
    t = max(0.0, min(1.0, t))
    px, py = a.x() + t * dx, a.y() + t * dy
    return math.hypot(point.x() - px, point.y() - py)


__all__ = ["Rung", "RungStyle", "draw_pair_symbol", "nearest_pair"]
