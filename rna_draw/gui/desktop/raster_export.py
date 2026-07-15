"""Raster (PNG) export of the editor drawing (Stylize redesign item 6).

Renders the SAME fresh, view-free ``RnaScene`` `svg_export.build_export_scene`
builds for SVG onto a ``QImage`` instead of a ``QSvgGenerator`` -- the render
logic is never duplicated, only the output device differs. ``scale`` is a
DPI-style upscale on the rendered pixels (1x/2x/4x; 2x is the app default),
and ``background`` picks transparent / white / the canvas color exactly like
`svg_export.export_scene_svg` (see `svg_export.resolve_background_color`).
"""

from __future__ import annotations

import math

from PySide6 import QtCore, QtGui

from .svg_export import (
    BACKGROUND_CANVAS,
    SVG_PADDING,
    build_export_scene,
    resolve_background_color,
)

#: Default upscale for a crisp raster figure (2x, per the Stylize redesign).
DEFAULT_PNG_SCALE = 2.0


def export_scene_png(
    scene: dict,
    path: str,
    padding: float = SVG_PADDING,
    background: str = BACKGROUND_CANVAS,
    scale: float = DEFAULT_PNG_SCALE,
) -> None:
    """Write ``scene`` (an ``EditorModel.scene()`` dict) to a PNG at ``path``.

    Builds a fresh, tint-free ``RnaScene`` (`build_export_scene`, shared with
    SVG export) and renders it onto a ``QImage`` sized ``scale``x the bounding
    rect (plus ``padding``), filled per ``background`` (transparent by
    default only when explicitly asked -- the app default is the canvas
    color, matching the live view).

    Args:
        scene: `EditorModel.scene()` output (engine space).
        path: Output file path (any extension `QImage.save` accepts as PNG).
        padding: Scene-unit margin around the drawing (matches SVG export).
        background: ``"transparent"`` | ``"white"`` | ``"canvas"`` (default)
            or a literal ``#rrggbb`` -- see `svg_export.resolve_background_color`.
        scale: Upscale factor on the rendered pixels (2x default).

    Raises:
        ValueError: If the scene has no drawable geometry, or the image
            fails to save (e.g. an unwritable path/unsupported extension).
    """
    scene_obj, rect = build_export_scene(scene, padding)
    width = max(1, math.ceil(rect.width() * scale))
    height = max(1, math.ceil(rect.height() * scale))
    image = QtGui.QImage(width, height, QtGui.QImage.Format.Format_ARGB32)
    color = resolve_background_color(background, scene)
    image.fill(color if color is not None else QtGui.QColor(0, 0, 0, 0))
    painter = QtGui.QPainter(image)
    try:
        scene_obj.render(painter, QtCore.QRectF(image.rect()), QtCore.QRectF(rect))
    finally:
        painter.end()
    # The PySide6 stub types `format` as `bytes`, but the binding only
    # accepts a plain `str` at runtime (verified) -- a stub/binding
    # mismatch, not a real type error.
    if not image.save(path, format="PNG"):  # type: ignore[call-overload]
        raise ValueError(f"cannot write PNG to {path!r}")


__all__ = ["DEFAULT_PNG_SCALE", "export_scene_png"]
