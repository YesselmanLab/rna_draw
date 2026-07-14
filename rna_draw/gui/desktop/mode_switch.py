"""`ModeSwitch`: the top-toolbar 3-segment Stylize / Arrange / Build switch.

A pill-shaped row of exclusive, checkable `QToolButton`s -- one per
`EditorMode`, each with a small colored dot before its label -- whose ACTIVE
segment reads subtly accented in its mode color (NOT a full-chrome recolor).
`MainWindow` mounts one instance on the main toolbar and wires it to a
`ModeController`.
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from .modes import MODE_META, MODE_ORDER, EditorMode, ModeMeta, soft_rgba

_DOT_SIZE = 7


class ModeSwitch(QtWidgets.QWidget):
    """Three exclusive mode buttons with a theme-aware subtle active accent.

    Signals:
        modeSelected: emits the `EditorMode` the user just clicked.
    """

    modeSelected = QtCore.Signal(object)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("modeSwitch")
        self._buttons: dict[EditorMode, QtWidgets.QToolButton] = {}
        self._group = QtWidgets.QButtonGroup(self)
        self._group.setExclusive(True)
        self._current = EditorMode.ARRANGE
        self._theme = "dark"
        self._build_ui()
        self._restyle()

    def _build_ui(self) -> None:
        row = QtWidgets.QHBoxLayout(self)
        row.setContentsMargins(3, 3, 3, 3)
        row.setSpacing(2)
        for mode in MODE_ORDER:
            btn = self._make_button(mode)
            self._group.addButton(btn)
            self._buttons[mode] = btn
            row.addWidget(btn)

    def _make_button(self, mode: EditorMode) -> QtWidgets.QToolButton:
        meta = MODE_META[mode]
        btn = QtWidgets.QToolButton()
        btn.setCheckable(True)
        btn.setChecked(mode == self._current)
        btn.setToolTip(meta.role)
        btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        btn.setText(meta.title)
        btn.setIconSize(QtCore.QSize(_DOT_SIZE, _DOT_SIZE))
        btn.clicked.connect(lambda _checked, m=mode: self._on_clicked(m))
        return btn

    def _on_clicked(self, mode: EditorMode) -> None:
        self._current = mode
        self.modeSelected.emit(mode)
        self._restyle()

    def set_mode(self, mode: EditorMode) -> None:
        """Check `mode`'s button WITHOUT emitting (programmatic sync)."""
        self._current = mode
        btn = self._buttons[mode]
        btn.blockSignals(True)
        btn.setChecked(True)
        btn.blockSignals(False)
        self._restyle()

    def apply_theme(self, name: str) -> None:
        """Restyle every segment for the dark/light theme `name`."""
        self._theme = "light" if str(name).lower() == "light" else "dark"
        self._restyle()

    def _restyle(self) -> None:
        sunk = "#0f1312" if self._theme == "dark" else "#f4f6f5"
        line = "#232a27" if self._theme == "dark" else "#dfe4e2"
        self.setStyleSheet(
            f"QWidget#modeSwitch {{ background: {sunk}; "
            f"border: 1px solid {line}; border-radius: 9px; }}"
        )
        muted = "#9aa6a1" if self._theme == "dark" else "#5c6763"
        for mode, btn in self._buttons.items():
            active = mode == self._current
            btn.setIcon(_dot_icon(MODE_META[mode].accent, 1.0 if active else 0.55))
            btn.setStyleSheet(_button_qss(MODE_META[mode], active, muted))


def _dot_icon(hex_color: str, opacity: float) -> QtGui.QIcon:
    """A small filled-circle icon in `hex_color` at `opacity` (the segment dot)."""
    pix = QtGui.QPixmap(_DOT_SIZE, _DOT_SIZE)
    pix.fill(QtCore.Qt.GlobalColor.transparent)
    painter = QtGui.QPainter(pix)
    painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
    color = QtGui.QColor(hex_color)
    color.setAlphaF(opacity)
    painter.setPen(QtCore.Qt.PenStyle.NoPen)
    painter.setBrush(QtGui.QBrush(color))
    painter.drawEllipse(0, 0, _DOT_SIZE, _DOT_SIZE)
    painter.end()
    return QtGui.QIcon(pix)


def _button_qss(meta: ModeMeta, active: bool, muted: str) -> str:
    """Per-button stylesheet: subtle accent when active, muted otherwise."""
    base = (
        "QToolButton {{ font-size: 13px; font-weight: 600; border-radius: 7px; "
        "padding: 6px 14px; {extra} }}"
    )
    if not active:
        return base.format(extra=f"color: {muted}; border: 1.5px solid transparent;")
    border = soft_rgba(meta.accent, 0.55)
    fill = soft_rgba(meta.accent, 0.12)
    return base.format(
        extra=f"color: {meta.accent}; background: {fill}; border: 1.5px solid {border};"
    )


__all__ = ["ModeSwitch"]
