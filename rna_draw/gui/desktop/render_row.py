"""`RenderRow`: the Stylize panel's prominent Render toggle-button row.

The mockup's `.renders`/`#renders` block (`.claude/mockups/stylize_styles.html`)
-- the four element show-toggles (Circles / Letters / Pairing / Backbone)
pulled OUT of their folds into one prominent 2x2 grid of checkable tiles,
placed directly under "Color by" (`style_panel.py._build_ui`). Each tile
only flips ONE already-existing view flag (or `render_in_letters`); display
only, same guarantee every other Stylize control has -- it never touches
geometry, layout, or the overlap checker.

Styled like the Style gallery tiles (`#styleTile`) via the `#renderTile` QSS
rule `theme.py` adds, so both read as the same "prominent tile" idiom.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

#: (key, icon glyph, label) in mockup order -- `key` is what `RenderRow.toggled`
#: emits; `StylePanel._on_render_toggled` maps it to the view key it drives.
_TILES: tuple[tuple[str, str, str], ...] = (
    ("circles", "◯", "Circles"),
    ("letters", "A", "Letters"),
    ("pairing", "=", "Pairing"),
    ("backbone", "╲", "Backbone"),
)


class RenderRow(QtWidgets.QWidget):
    """A 2x2 grid of checkable Render tiles (mockup's `#renders`).

    Signals:
        toggled: emits ``(key, on)`` for whichever tile changed state
            (``key`` in ``"circles"/"letters"/"pairing"/"backbone"``).
    """

    toggled = QtCore.Signal(str, bool)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._buttons: dict[str, QtWidgets.QToolButton] = {}
        self._build_ui()

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        grid = QtWidgets.QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(7)
        for i, (key, icon, label) in enumerate(_TILES):
            btn = self._tile(key, icon, label)
            grid.addWidget(btn, i // 2, i % 2)

    def _tile(self, key: str, icon: str, label: str) -> QtWidgets.QToolButton:
        """One checkable tile, checked by default (mockup: all four start "on")."""
        btn = QtWidgets.QToolButton()
        btn.setObjectName("renderTile")
        btn.setCheckable(True)
        btn.setChecked(True)
        btn.setText(f"{icon}  {label}")
        btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextOnly)
        btn.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )
        btn.toggled.connect(lambda on, k=key: self.toggled.emit(k, on))
        self._buttons[key] = btn
        return btn

    # -- public API -----------------------------------------------------

    def button(self, key: str) -> QtWidgets.QToolButton:
        """The tile button for `key` (`StylePanel` keeps the stable `_show_*_cb` names)."""
        return self._buttons[key]


__all__ = ["RenderRow"]
