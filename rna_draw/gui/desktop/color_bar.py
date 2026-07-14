"""`ReactivityColorBar`: the canvas-side legend for the Data / SHAPE overlay.

A vertical colormap bar pinned to the RIGHT edge of the canvas, shown only while
a reactivity overlay is active. High reactivity sits at the top, low at the
bottom, and an explicit **NO DATA** gray swatch sits below the scale.

That gray swatch is the point of the widget, not decoration: without it an
unprobed residue (drawn gray) is indistinguishable from a *low-reactivity*
residue, and a reader would take "we never measured this" for "this is
unreactive" -- a scientific misreading of the figure.

Pure view: it reads the resolved palette/vmin/vmax and paints. It owns no data
and never touches the model.
"""

from __future__ import annotations

import matplotlib
from PySide6 import QtCore, QtGui, QtWidgets

#: Number of stops used to approximate the colormap as a QLinearGradient.
_GRADIENT_STOPS = 64

_WIDTH = 96  # wide enough for the uppercase title + the widest tick label
_HEIGHT = 210
_MARGIN = 14  # gap from the viewport's right/top edge
_PAD = 9
_BAR_W = 16
_SWATCH = 11

_THEMES = {
    # panel, border, ink, faint
    "dark": ("#151a18", "#232a27", "#e8ecea", "#8a938f"),
    "light": ("#ffffff", "#dfe4e2", "#1a1f1d", "#5c6763"),
}
#: Must match `colorer.NO_DATA_GRAY` (150,150,150) -- the fill an unprobed
#: residue actually gets on the canvas.
_NO_DATA = QtGui.QColor(150, 150, 150)


class ReactivityColorBar(QtWidgets.QWidget):
    """Vertical reactivity legend, pinned to the canvas's right edge."""

    def __init__(self, parent: QtWidgets.QWidget) -> None:
        super().__init__(parent)
        self._palette_name = "Reds"
        self._vmin = 0.0
        self._vmax = 1.0
        self._label = "reactivity"
        self._theme = "dark"
        self.setFixedSize(_WIDTH, _HEIGHT)
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_TransparentForMouseEvents, True)
        parent.installEventFilter(self)
        self.hide()

    # -- state --------------------------------------------------------------

    def set_scale(self, palette: str, vmin: float, vmax: float, label: str = "reactivity") -> None:
        """Adopt the resolved palette + clamp shown by the bar, and repaint."""
        try:
            matplotlib.colormaps[palette]
        except KeyError:
            palette = "Reds"
        self._palette_name = palette
        self._vmin, self._vmax = float(vmin), float(vmax)
        self._label = label
        self._reposition()
        self.update()

    def apply_theme(self, name: str) -> None:
        """Adopt the "dark"/"light" chrome theme."""
        self._theme = name if name in _THEMES else "dark"
        self.update()

    # -- placement ----------------------------------------------------------

    def eventFilter(self, obj: QtCore.QObject, event: QtCore.QEvent) -> bool:  # noqa: N802
        """Re-pin to the right edge whenever the canvas viewport resizes."""
        if event.type() == QtCore.QEvent.Type.Resize and obj is self.parent():
            self._reposition()
        return False

    def _reposition(self) -> None:
        parent = self.parentWidget()
        if parent is None:
            return
        self.move(max(0, parent.width() - _WIDTH - _MARGIN), _MARGIN)
        self.raise_()

    # -- paint --------------------------------------------------------------

    def paintEvent(self, event: QtGui.QPaintEvent) -> None:  # noqa: N802 (Qt override)
        """Panel + vertical gradient (vmax on top) + ticks + the NO DATA swatch."""
        panel, border, ink, faint = _THEMES[self._theme]
        painter = QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)

        painter.setPen(QtGui.QPen(QtGui.QColor(border), 1))
        painter.setBrush(QtGui.QColor(panel))
        painter.drawRoundedRect(QtCore.QRectF(0.5, 0.5, _WIDTH - 1, _HEIGHT - 1), 8, 8)

        title = QtGui.QFont()
        title.setPointSizeF(7.5)
        title.setCapitalization(QtGui.QFont.Capitalization.AllUppercase)
        painter.setFont(title)
        painter.setPen(QtGui.QColor(faint))
        painter.drawText(QtCore.QRectF(_PAD, 6, _WIDTH - 2 * _PAD, 14), 0, self._label)

        bar_top, bar_bot = 26.0, _HEIGHT - 46.0
        bar = QtCore.QRectF(_PAD, bar_top, _BAR_W, bar_bot - bar_top)
        gradient = QtGui.QLinearGradient(0, bar_top, 0, bar_bot)  # vmax -> vmin
        cmap = matplotlib.colormaps[self._palette_name]
        for stop in range(_GRADIENT_STOPS):
            frac = stop / (_GRADIENT_STOPS - 1)
            r, g, b, _ = cmap(1.0 - frac)  # top of the bar is the HIGH value
            gradient.setColorAt(frac, QtGui.QColor.fromRgbF(r, g, b))
        painter.setPen(QtGui.QPen(QtGui.QColor(border), 1))
        painter.setBrush(QtGui.QBrush(gradient))
        painter.drawRect(bar)

        num = QtGui.QFont()
        num.setPointSizeF(8.0)
        painter.setFont(num)
        painter.setPen(QtGui.QColor(ink))
        tx = _PAD + _BAR_W + 6
        tw = _WIDTH - tx - _PAD + 2
        painter.drawText(QtCore.QRectF(tx, bar_top - 4, tw, 12), 0, f"{self._vmax:g}")
        painter.drawText(QtCore.QRectF(tx, bar_bot - 8, tw, 12), 0, f"{self._vmin:g}")

        sy = bar_bot + 14
        painter.setPen(QtGui.QPen(QtGui.QColor(border), 1))
        painter.setBrush(_NO_DATA)
        painter.drawRect(QtCore.QRectF(_PAD, sy, _SWATCH, _SWATCH))
        small = QtGui.QFont()
        small.setPointSizeF(7.5)
        painter.setFont(small)
        painter.setPen(QtGui.QColor(faint))
        painter.drawText(
            QtCore.QRectF(_PAD + _SWATCH + 5, sy - 2, _WIDTH - _PAD - _SWATCH - 8, 14),
            0,
            "no data",
        )
        painter.end()


__all__ = ["ReactivityColorBar"]
