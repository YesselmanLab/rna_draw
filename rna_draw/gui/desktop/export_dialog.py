"""`prompt_and_export`: the unified Save-Image flow (Stylize redesign item 6).

PNG is the default format (per the spec); SVG stays selectable via the file
dialog's own format filter/extension -- no re-implementation of either
format's render logic, both `export_scene_png`/`export_scene_svg` build the
same fresh, view-free scene (`svg_export.build_export_scene`). Kept out of
`main_window.py` (already far over budget): `MainWindow` only wires the
toolbar button / File-menu action to `prompt_and_export` and shows the
returned ``(path, error)`` in the status bar.
"""

from __future__ import annotations

from PySide6 import QtWidgets

from .raster_export import DEFAULT_PNG_SCALE, export_scene_png
from .svg_export import BACKGROUND_CANVAS, export_scene_svg

_FILE_FILTER = "PNG image (*.png);;SVG image (*.svg)"

#: Display label -> `resolve_background_color` key, in prompt order (the
#: canvas color is the app default for both formats -- item 6).
_BACKGROUND_CHOICES: dict[str, str] = {
    "Canvas color": BACKGROUND_CANVAS,
    "White": "white",
    "Transparent": "transparent",
}

#: Display label -> scale factor, in prompt order (2x is the app default).
_SCALE_CHOICES: dict[str, float] = {"1x": 1.0, "2x": DEFAULT_PNG_SCALE, "4x": 4.0}


def prompt_and_export(parent: QtWidgets.QWidget, scene: dict) -> tuple[str | None, str | None]:
    """Prompt for a path/format, then background (+scale for PNG), and export.

    Returns:
        ``(path, error)``: `path` is the file actually written, or ``None``
        if the user cancelled any step (never both `path` and `error` set).
        `error` is a message string on export failure.
    """
    path, selected_filter = QtWidgets.QFileDialog.getSaveFileName(
        parent, "Save Image", "drawing.png", _FILE_FILTER
    )
    if not path:
        return None, None
    fmt = "svg" if _is_svg(path, selected_filter) else "png"
    path = _with_extension(path, fmt)
    background = _prompt_background(parent)
    if background is None:
        return None, None
    return _export(scene, path, fmt, background, parent)


def _export(
    scene: dict, path: str, fmt: str, background: str, parent: QtWidgets.QWidget
) -> tuple[str | None, str | None]:
    """Run the format-specific export (prompting for scale first, if PNG)."""
    try:
        if fmt == "svg":
            export_scene_svg(scene, path, background=background)
        else:
            scale = _prompt_scale(parent)
            if scale is None:
                return None, None
            export_scene_png(scene, path, background=background, scale=scale)
    except (OSError, ValueError) as exc:
        return None, str(exc)
    return path, None


def _is_svg(path: str, selected_filter: str) -> bool:
    """Whether `path`/`selected_filter` resolves to SVG (the extension wins)."""
    lower = path.lower()
    if lower.endswith(".svg"):
        return True
    if lower.endswith(".png"):
        return False
    return "svg" in selected_filter.lower()


def _with_extension(path: str, fmt: str) -> str:
    """`path` with the correct extension for `fmt` appended if missing."""
    ext = f".{fmt}"
    return path if path.lower().endswith(ext) else path + ext


def _prompt_background(parent: QtWidgets.QWidget) -> str | None:
    """The chosen background key, or ``None`` if the user cancelled."""
    labels = list(_BACKGROUND_CHOICES)
    choice, ok = QtWidgets.QInputDialog.getItem(
        parent, "Export background", "Background:", labels, 0, False
    )
    return _BACKGROUND_CHOICES[choice] if ok else None


def _prompt_scale(parent: QtWidgets.QWidget) -> float | None:
    """The chosen PNG scale factor, or ``None`` if the user cancelled."""
    labels = list(_SCALE_CHOICES)
    choice, ok = QtWidgets.QInputDialog.getItem(
        parent, "Export scale", "Scale (DPI):", labels, 1, False
    )
    return _SCALE_CHOICES[choice] if ok else None


__all__ = ["prompt_and_export"]
