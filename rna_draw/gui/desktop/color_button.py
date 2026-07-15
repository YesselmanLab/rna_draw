"""`ColorButton`: a swatch button that opens `QColorDialog` on click.

Split out of `style_panel.py` (line budget -- see its module docstring) so
`style_widgets.py` can reuse it without importing `style_panel` back
(avoiding a circular import between the two mixins' host module and their
shared primitives). Re-exported from `style_panel` for existing importers
(`from .style_panel import ColorButton`, e.g. `selection_card.py`).
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets


class ColorButton(QtWidgets.QPushButton):
    """A swatch button that opens `QColorDialog` and reports the chosen hex.

    Signals:
        colorChanged: emits the new ``#rrggbb`` string when the user picks one.
    """

    colorChanged = QtCore.Signal(str)

    def __init__(self, color: str = "#ffffff", parent=None) -> None:
        super().__init__(parent)
        self._color = "#ffffff"
        self.setFixedSize(QtCore.QSize(46, 22))
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor)
        self.clicked.connect(self._pick)
        self.set_color(color)

    def color(self) -> str:
        """The current ``#rrggbb`` swatch color."""
        return self._color

    def set_color(self, color: str) -> None:
        """Set the swatch color WITHOUT emitting (for programmatic sync)."""
        c = QtGui.QColor(color)
        if not c.isValid():
            return
        self._color = c.name()
        self.setStyleSheet(
            f"background:{self._color}; border:1px solid #9098a3; border-radius:4px;"
        )

    def _pick(self) -> None:
        chosen = QtWidgets.QColorDialog.getColor(QtGui.QColor(self._color), self, "Pick a color")
        if chosen.isValid():
            self.set_color(chosen.name())
            self.colorChanged.emit(self._color)


__all__ = ["ColorButton"]
