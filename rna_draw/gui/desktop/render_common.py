"""Shared render primitives: palette, line-style, and pair-rung emphasis.

Small, mode-agnostic pieces used by BOTH the SPHERES and LETTERS render paths
in `scene_view.py` (and by `letters_render.py`) -- split out so `scene_view.py`
stops growing (it is already far over the project's line budget; see its
module docstring). No Qt scene/graphics-item construction here, just color
resolution and pen-style lookups.
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui

from .highlight import SELECT_TEAL

# Palette (works acceptably on light or dark canvas).
BACKBONE = QtGui.QColor("#8a8f98")
PAIR = QtGui.QColor("#5b6068")
CROSSING = QtGui.QColor("#c0673a")
ROUTED = QtGui.QColor("#3a7bd5")
NT_EDGE = QtGui.QColor("#2b2f36")
LABEL = QtGui.QColor("#101418")
NUMBER = QtGui.QColor("#6b7280")

_PEN_STYLES = {
    "solid": QtCore.Qt.PenStyle.SolidLine,
    "dash": QtCore.Qt.PenStyle.DashLine,
    "dot": QtCore.Qt.PenStyle.DotLine,
}


def _color(value: str, fallback: QtGui.QColor) -> QtGui.QColor:
    """Parse a ``#rrggbb`` string to a QColor, falling back on anything invalid."""
    c = QtGui.QColor(value)
    return c if c.isValid() else fallback


def _line_style(style: dict, key: str) -> QtCore.Qt.PenStyle:
    """`style[key]` (``"solid"|"dash"|"dot"``) mapped to a Qt pen style.

    Used for the item-4 backbone/base-pair line-STYLE controls, which default
    to solid (unlike PK routed style, whose own default is dash and is looked
    up against `_PEN_STYLES` directly at its one call site).
    """
    return _PEN_STYLES.get(style.get(key, "solid"), QtCore.Qt.PenStyle.SolidLine)


def _apply_letter_font(font: QtGui.QFont, font_key: str, bold: bool) -> None:
    """Apply the `letter_font` (``"sans"|"mono"``) + `letter_bold` view keys to `font`.

    Shared by the two letter-drawing paths -- the spheres-overlay label
    (`scene_view._add_label`) and the letters-mode glyph
    (`letters_render._draw_glyph_letter`) -- so they never diverge in how
    they resolve these two display-only keys (Stylize four-styles redesign,
    pass 1). Mono requests both a concrete family AND the style hint, so the
    fallback font Qt substitutes when "Monospace" is unavailable is still a
    monospace face.
    """
    font.setBold(bold)
    if font_key == "mono":
        font.setFamily("Monospace")
        font.setStyleHint(QtGui.QFont.StyleHint.Monospace)
    else:
        font.setStyleHint(QtGui.QFont.StyleHint.SansSerif)


def _rung_color(
    i: int, j: int, selected_pair: list | tuple | None, base_col: QtGui.QColor, base_w: float
) -> tuple[QtGui.QColor, float]:
    """``(color, width)`` for pair ``(i, j)``'s rung -- teal + thicker when SELECTED.

    Shared by both render branches (spheres + letters) so the selected-pair
    emphasis is defined in exactly one place.
    """
    if selected_pair is not None and {i, j} == set(selected_pair):
        return SELECT_TEAL, base_w * 1.6
    return base_col, base_w


__all__ = [
    "BACKBONE",
    "CROSSING",
    "LABEL",
    "NT_EDGE",
    "NUMBER",
    "PAIR",
    "ROUTED",
    "_apply_letter_font",
    "_color",
    "_line_style",
    "_rung_color",
    "_PEN_STYLES",
]
