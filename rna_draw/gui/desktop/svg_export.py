"""Vector (SVG) export of the editor drawing.

Renders a FRESH, view-free ``RnaScene`` to a ``QSvgGenerator`` rather than
grabbing the live view. This is deliberate:

- **Zero drift:** it reuses ``RnaScene.build`` verbatim, so the SVG is exactly
  what the editor draws (spheres/letters render style, colors, backbone, pair
  symbols, numbers) -- no re-implementation of the drawing logic.
- **Clean figure for free:** the themed dot-grid background lives on the VIEW
  (``RnaGraphicsView.drawBackground``), not the scene, so a bare scene exports
  with a transparent background; and ``build(..., show_overlaps=False)`` with no
  selection suppresses the teal/red editor tints.
- **Deterministic & headless:** a view-free scene needs no window and is
  independent of the current zoom/pan, so it renders fully under
  ``QT_QPA_PLATFORM=offscreen`` and is unit-testable.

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


def export_scene_svg(scene: dict, path: str, padding: float = SVG_PADDING) -> None:
    """Write ``scene`` (an ``EditorModel.scene()`` dict) to an SVG file at ``path``.

    Builds a fresh, tint-free, background-free ``RnaScene`` and renders its full
    bounding rect (plus ``padding``) to a ``QSvgGenerator``.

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
        raise ValueError("cannot export an empty scene to SVG")
    rect = bounds.adjusted(-padding, -padding, padding, padding)
    generator = _make_generator(path, rect)
    painter = QtGui.QPainter(generator)
    try:
        # QPainter/QSvgGenerator don't raise when the device can't be opened;
        # the painter just stays inactive and render() silently no-ops. Detect
        # that so an unwritable path surfaces as an error instead of a
        # false-success empty export.
        if not painter.isActive():
            raise OSError(f"cannot write SVG to {path!r}")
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
