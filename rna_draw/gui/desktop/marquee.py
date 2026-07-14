"""`Marquee`: the live box-select rectangle item, extracted out of `scene_view.py`.

Owns only the `QGraphicsRectItem`'s lifecycle (begin/update/finish, in SCENE
coordinates) so `RnaGraphicsView` doesn't keep growing. `RnaGraphicsView`
keeps `_finish_box` itself -- resolving which nucleotides fall inside the
rect needs the model, which this class deliberately knows nothing about.
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from .theme import SELECT_TEAL as _SELECT_TEAL_HEX


class Marquee:
    """A teal-tinted, teal-bordered rubber-band rect drawn into a scene.

    Drawn as a real `QGraphicsRectItem` (rather than a `QRubberBand`) so it
    styles reliably across platforms and stays clearly visible mid-drag.
    """

    def __init__(self, scene: QtWidgets.QGraphicsScene) -> None:
        self._scene = scene
        self._origin_scene = QtCore.QPointF()
        #: The live rect item, or ``None`` when no drag is in progress.
        self.item: QtWidgets.QGraphicsRectItem | None = None
        #: Whether the in-progress drag ADDS to (Shift) rather than replaces
        #: the current selection once it commits.
        self.additive = False

    def begin(self, origin_scene: QtCore.QPointF, additive: bool = False) -> None:
        """Start a visible marquee at `origin_scene` (scene coordinates)."""
        self._origin_scene = origin_scene
        self.additive = bool(additive)
        teal = QtGui.QColor(_SELECT_TEAL_HEX)
        pen = QtGui.QPen(teal, 1.5, QtCore.Qt.PenStyle.DashLine)
        pen.setCosmetic(True)  # constant 1.5px border at any zoom
        fill = QtGui.QColor(teal)
        fill.setAlpha(48)  # translucent teal wash
        item = QtWidgets.QGraphicsRectItem(QtCore.QRectF(origin_scene, origin_scene))
        item.setPen(pen)
        item.setBrush(QtGui.QBrush(fill))
        item.setZValue(900)  # above the nts / letters
        self._scene.addItem(item)
        self.item = item

    def update(self, current_scene: QtCore.QPointF) -> None:
        """Grow the marquee to `current_scene` (scene coordinates)."""
        if self.item is None:
            return
        self.item.setRect(QtCore.QRectF(self._origin_scene, current_scene).normalized())

    def finish(self) -> QtCore.QRectF | None:
        """Remove the marquee item, returning its final scene-space rect.

        Returns ``None`` when no drag was in progress (nothing to finish).
        """
        if self.item is None:
            return None
        rect = self.item.rect().normalized()
        self._scene.removeItem(self.item)
        self.item = None
        return rect


__all__ = ["Marquee"]
