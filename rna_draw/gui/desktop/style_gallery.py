"""`StyleGallery`: the Stylize panel's 2x2 grid of one-click Style tiles.

The mockup's four style boxes (`.claude/mockups/stylize_styles.html`'s
`.styles` grid) -- each a checkable, mutually-exclusive `QToolButton` whose
icon is a CROPPED live thumbnail of that preset rendered on the CURRENT
structure (`style_presets.preset_scenes` supplies the scenes) and whose text
is the preset label ("Style 1".."Style 4"). Clicking a tile is a full
WYSIWYG reset -- `StylePanel._apply_named_preset` -- decided in the Stylize
redesign plan, not re-litigated here.

Display-only: `_thumbnail` builds a `QPixmap` from an already-serialized
scene dict via `svg_export.build_export_scene`; it never touches the model,
the layout, or the overlap checker. Thumbnails preview the STYLE, not live
edits -- callers refresh them only on a structure change (see
`MainWindow._refresh_style_thumbnails`), never on a fine-tune tweak.
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from .svg_export import build_export_scene

#: Icon pixel size for each gallery tile (mockup: 4 boxes at ~132x62).
_THUMB_SIZE = QtCore.QSize(126, 62)
#: How far to zoom PAST a plain "fit the whole scene" crop, so the tile shows
#: a representative BAND of residues (a few nt + a pair) rather than the
#: whole structure shrunk illegibly small (mirrors the mockup's oversized,
#: cropped `.thumb svg`).
_CROP_ZOOM = 1.6

#: The four built-in preset labels, in gallery (2x2, reading) order.
STYLE_LABELS: tuple[str, ...] = ("Style 1", "Style 2", "Style 3", "Style 4")


def _thumbnail(scene: dict, size: QtCore.QSize = _THUMB_SIZE) -> QtGui.QPixmap:
    """A `size`-pixel, cropped-and-zoomed preview of `scene`'s current style.

    A blank (but correctly-sized) tile when `scene` has no drawable geometry
    -- `build_export_scene` raises `ValueError` on an empty bounding rect,
    which a structureless model can otherwise hit (see the plan's
    empty-geometry guard); this never propagates that into the gallery.
    """
    pixmap = QtGui.QPixmap(size)
    pixmap.fill(QtCore.Qt.GlobalColor.transparent)
    try:
        scene_obj, rect = build_export_scene(scene)
    except ValueError:
        return pixmap
    scale = max(size.width() / rect.width(), size.height() / rect.height()) * _CROP_ZOOM
    src_w, src_h = size.width() / scale, size.height() / scale
    center = rect.center()
    source = QtCore.QRectF(center.x() - src_w / 2, center.y() - src_h / 2, src_w, src_h)
    painter = QtGui.QPainter(pixmap)
    try:
        # Match the app canvas: the style's OWN background if it sets one, else
        # the dark canvas default -- NOT resolve_background_color("canvas"),
        # which falls back to WHITE when the style leaves background unset (the
        # four presets do), making the tiles clash with the dark panel.
        raw = str((scene.get("style") or {}).get("background") or "")
        bg = QtGui.QColor(raw) if raw else QtGui.QColor("#0a0d0c")
        painter.fillRect(pixmap.rect(), bg)
        scene_obj.render(painter, QtCore.QRectF(pixmap.rect()), source)
    finally:
        painter.end()
    return pixmap


class StyleGallery(QtWidgets.QWidget):
    """A 2x2 grid of the four built-in Style tiles.

    Signals:
        styleChosen: emits the clicked tile's label (``"Style 1".."Style 4"``).
    """

    styleChosen = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._buttons: dict[str, QtWidgets.QToolButton] = {}
        self._build_ui()

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        grid = QtWidgets.QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setSpacing(8)
        self._group = QtWidgets.QButtonGroup(self)
        self._group.setExclusive(True)
        for i, label in enumerate(STYLE_LABELS):
            btn = self._tile(label)
            self._group.addButton(btn)
            self._buttons[label] = btn
            grid.addWidget(btn, i // 2, i % 2)

    def _tile(self, label: str) -> QtWidgets.QToolButton:
        btn = QtWidgets.QToolButton()
        btn.setObjectName("styleTile")
        btn.setCheckable(True)
        btn.setText(label)
        btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextUnderIcon)
        btn.setIconSize(_THUMB_SIZE)
        btn.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )
        btn.clicked.connect(lambda _checked, name=label: self.styleChosen.emit(name))
        return btn

    # -- public API -----------------------------------------------------

    def set_scenes(self, scenes: dict[str, dict]) -> None:
        """Refresh each tile's icon from `scenes` (label -> scene dict)."""
        for label, btn in self._buttons.items():
            scene = scenes.get(label)
            if scene is not None:
                btn.setIcon(QtGui.QIcon(_thumbnail(scene)))

    def set_active(self, label: str | None) -> None:
        """Check the tile for `label` (or uncheck all when None), no emit.

        An exclusive `QButtonGroup` refuses to let its last-checked button
        become unchecked via a plain `setChecked(False)` -- toggling
        `setExclusive` off/on around the `None` case is Qt's documented way
        around that, so "no active style" (a file load or Reset) is a real,
        representable gallery state.
        """
        if label is None:
            self._group.setExclusive(False)
            for btn in self._buttons.values():
                btn.setChecked(False)
            self._group.setExclusive(True)
            return
        for name, btn in self._buttons.items():
            btn.setChecked(name == label)


__all__ = ["StyleGallery"]
