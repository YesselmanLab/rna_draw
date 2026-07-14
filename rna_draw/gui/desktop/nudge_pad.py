"""`NudgePad`: a small inline 4-way arrow pad for mouse-only nudging.

Arrow KEYS are the primary nudge gesture (fast, precise -- wired by
`ArrangeActions`' shortcuts); this pad exists purely for discoverability and
mouse-only users, toggled open by `ArrangePanel`'s "Nudge" button. No
popup/floating widget -- just a `QGridLayout` of four buttons.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

#: (direction, glyph, row, col) for the four arrow buttons, laid out around
#: the grid's empty center cell.
_ARROWS = (("up", "▲", 0, 1), ("left", "◀", 1, 0), ("right", "▶", 1, 2), ("down", "▼", 2, 1))


class NudgePad(QtWidgets.QWidget):
    """Four arrow buttons that fine-move the current selection.

    Signals:
        nudged: emits ``"up"``/``"down"``/``"left"``/``"right"`` when an
            arrow is clicked.
    """

    nudged = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._buttons: dict[str, QtWidgets.QPushButton] = {}
        grid = QtWidgets.QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(2)
        for direction, glyph, row, col in _ARROWS:
            btn = QtWidgets.QPushButton(glyph)
            btn.setFixedSize(28, 24)
            btn.setToolTip(f"Nudge {direction}")
            btn.clicked.connect(lambda _checked, d=direction: self.nudged.emit(d))
            grid.addWidget(btn, row, col)
            self._buttons[direction] = btn

    def button(self, direction: str) -> QtWidgets.QPushButton:
        """The arrow button for `direction` (``"up"``/``"down"``/``"left"``/``"right"``)."""
        return self._buttons[direction]


__all__ = ["NudgePad"]
