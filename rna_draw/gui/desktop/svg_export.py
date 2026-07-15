"""Vector (SVG) export of the editor drawing.

Renders a FRESH, view-free ``RnaScene`` to a ``QSvgGenerator`` rather than
grabbing the live view. This is deliberate:

- **Zero drift:** it reuses ``RnaScene.build`` verbatim, so the SVG is exactly
  what the editor draws (spheres/letters render style, colors, backbone, pair
  symbols, numbers) -- no re-implementation of the drawing logic.
- **Clean figure for free:** the themed dot-grid background lives on the VIEW
  (``RnaGraphicsView.drawBackground``), not the scene; ``build(...,
  show_overlaps=False)`` with no selection suppresses the teal/red editor
  tints. The FILL behind the drawing is a separate, explicit choice (see
  ``background`` below, Stylize redesign item 5) -- transparent by default,
  matching every export before this feature existed.
- **Deterministic & headless:** a view-free scene needs no window and is
  independent of the current zoom/pan, so it renders fully under
  ``QT_QPA_PLATFORM=offscreen`` and is unit-testable.

``build_export_scene`` (the fresh-scene-at-bounds builder) and
``resolve_background_color`` (the transparent/white/canvas background choice)
are shared with ``raster_export.export_scene_png`` so the two formats never
duplicate the render logic.

Display-only: this is a pure read of ``EditorModel.scene()``. It never mutates
the model, never imports or re-runs the overlap checker (the scene dict already
carries the overlap set; we simply do not tint it).
"""

from __future__ import annotations

import math

from PySide6 import QtCore, QtGui
from PySide6.QtSvg import QSvgGenerator

from .scene_view import RnaScene

#: Scene-unit margin left around the drawing, matching ``RnaGraphicsView.fit``.
SVG_PADDING = 20.0

#: Background choices `resolve_background_color` understands, plus any
#: literal ``#rrggbb`` string (see its docstring).
BACKGROUND_TRANSPARENT = "transparent"
BACKGROUND_WHITE = "white"
BACKGROUND_CANVAS = "canvas"


def build_export_scene(scene: dict, padding: float = SVG_PADDING) -> tuple[RnaScene, QtCore.QRectF]:
    """A fresh, tint-free ``RnaScene`` built from ``scene`` + its padded bounds.

    The one "build a scene at export bounds" step shared by every export
    format (SVG, PNG, ...): never call `RnaScene.build` a second way.

    Raises:
        ValueError: If the scene has no drawable geometry (empty bounding rect).
    """
    scene_obj = RnaScene()
    # `RnaScene.build` reads the highlighted set from the dict's "selected" key
    # (the `selection` arg is only a fallback), so clearing it -- not passing
    # selection=None -- is what actually suppresses the teal selection tint.
    # `selected_pair` is blanked the same way so an exported figure never
    # carries the teal selected-pair RUNG either.
    scene_obj.build({**scene, "selected": [], "selected_pair": None}, None, False)
    bounds = scene_obj.itemsBoundingRect()
    if bounds.isNull():  # check the RAW rect: padding would un-null an empty scene
        raise ValueError("cannot export an empty scene")
    rect = bounds.adjusted(-padding, -padding, padding, padding)
    return scene_obj, rect


def resolve_background_color(background: str, scene: dict) -> QtGui.QColor | None:
    """The export fill for ``background``, or ``None`` (transparent).

    Args:
        background: ``"transparent"`` | ``"white"`` | ``"canvas"`` (the
            scene's own `style.background`, falling back to white when unset)
            or a literal ``#rrggbb`` string.
        scene: The scene dict, consulted only for the ``"canvas"`` choice.
    """
    if background == BACKGROUND_TRANSPARENT:
        return None
    if background == BACKGROUND_WHITE:
        return QtGui.QColor("#ffffff")
    if background == BACKGROUND_CANVAS:
        hexed = str((scene.get("style") or {}).get("background") or "") or "#ffffff"
        color = QtGui.QColor(hexed)
        return color if color.isValid() else QtGui.QColor("#ffffff")
    color = QtGui.QColor(background)
    return color if color.isValid() else None


def export_scene_svg(
    scene: dict, path: str, padding: float = SVG_PADDING, background: str = BACKGROUND_TRANSPARENT
) -> None:
    """Write ``scene`` (an ``EditorModel.scene()`` dict) to an SVG file at ``path``.

    Builds a fresh, tint-free ``RnaScene`` (`build_export_scene`) and renders
    its full bounding rect (plus ``padding``) to a ``QSvgGenerator``, filled
    first with ``background`` (see `resolve_background_color`; defaults to
    transparent, matching every SVG export before item 5/6).

    Raises:
        ValueError: If the scene has no drawable geometry (empty bounding rect).
    """
    scene_obj, rect = build_export_scene(scene, padding)
    generator = _make_generator(path, rect)
    painter = QtGui.QPainter(generator)
    try:
        # QPainter/QSvgGenerator don't raise when the device can't be opened;
        # the painter just stays inactive and render() silently no-ops. Detect
        # that so an unwritable path surfaces as an error instead of a
        # false-success empty export.
        if not painter.isActive():
            raise OSError(f"cannot write SVG to {path!r}")
        color = resolve_background_color(background, scene)
        if color is not None:
            painter.fillRect(rect, color)
        scene_obj.render(painter, QtCore.QRectF(rect), QtCore.QRectF(rect))
    finally:
        painter.end()


def _make_generator(path: str, rect: QtCore.QRectF) -> QSvgGenerator:
    """A ``QSvgGenerator`` sized to ``rect`` writing to ``path``."""
    generator = QSvgGenerator()
    generator.setFileName(path)
    generator.setSize(QtCore.QSize(math.ceil(rect.width()), math.ceil(rect.height())))
    generator.setViewBox(rect)
    generator.setTitle("rna_draw export")
    generator.setDescription("RNA secondary structure exported by rna_draw")
    return generator


__all__ = [
    "BACKGROUND_CANVAS",
    "BACKGROUND_TRANSPARENT",
    "BACKGROUND_WHITE",
    "SVG_PADDING",
    "build_export_scene",
    "export_scene_svg",
    "resolve_background_color",
]
