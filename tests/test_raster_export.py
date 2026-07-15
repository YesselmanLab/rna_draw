"""Headless tests for PNG export + the unified Save-Image dialog.

Covers `rna_draw.gui.desktop.raster_export.export_scene_png` (a view-free
render of the same fresh `RnaScene` SVG export uses, onto a `QImage`) and
`rna_draw.gui.desktop.export_dialog.prompt_and_export` (the PNG-default
path/format/background/scale prompt flow, Stylize redesign item 6). All run
under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop import export_dialog  # noqa: E402
from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.raster_export import export_scene_png  # noqa: E402
from rna_draw.gui.model import DEMO_SS  # noqa: E402

#: The PNG magic bytes (file signature) every valid PNG starts with.
_PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


# -- export_scene_png: a valid, non-empty PNG at 1x/2x -----------------------


@pytest.mark.parametrize("scale", [1.0, 2.0])
def test_export_scene_png_writes_a_valid_png(win, tmp_path, scale):
    out = tmp_path / f"fig_{scale}x.png"
    export_scene_png(win._model.scene(), str(out), scale=scale)
    assert out.exists() and out.stat().st_size > 0
    assert out.read_bytes()[:8] == _PNG_MAGIC
    img = QtGui.QImage(str(out))
    assert not img.isNull()


def test_export_scene_png_2x_is_bigger_than_1x(win, tmp_path):
    small = tmp_path / "small.png"
    big = tmp_path / "big.png"
    export_scene_png(win._model.scene(), str(small), scale=1.0)
    export_scene_png(win._model.scene(), str(big), scale=2.0)
    small_img, big_img = QtGui.QImage(str(small)), QtGui.QImage(str(big))
    assert big_img.width() > small_img.width()
    assert big_img.height() > small_img.height()


def test_export_scene_png_unwritable_path_raises(win, tmp_path):
    bad = tmp_path / "does_not_exist_dir" / "fig.png"
    with pytest.raises(ValueError):
        export_scene_png(win._model.scene(), str(bad))
    assert not bad.exists()


def test_export_scene_png_empty_scene_raises(win, tmp_path, monkeypatch):
    from rna_draw.gui.desktop.scene_view import RnaScene

    monkeypatch.setattr(RnaScene, "itemsBoundingRect", lambda self: QtCore.QRectF())
    with pytest.raises(ValueError):
        export_scene_png(win._model.scene(), str(tmp_path / "empty.png"))


# -- background: transparent / white / canvas --------------------------------


def test_export_scene_png_background_transparent(win, tmp_path):
    out = tmp_path / "transparent.png"
    export_scene_png(win._model.scene(), str(out), background="transparent")
    img = QtGui.QImage(str(out))
    assert img.pixelColor(0, 0).alpha() == 0


def test_export_scene_png_background_white(win, tmp_path):
    out = tmp_path / "white.png"
    export_scene_png(win._model.scene(), str(out), background="white")
    img = QtGui.QImage(str(out))
    corner = img.pixelColor(0, 0)
    assert corner.alpha() == 255
    assert corner.red() > 250 and corner.green() > 250 and corner.blue() > 250


def test_export_scene_png_background_canvas_uses_the_scenes_own_color(win, tmp_path):
    win._model.preset.extra.setdefault("view", {})
    win._model.preset.extra["view"]["background"] = "#123456"
    win._model.restyle()
    out = tmp_path / "canvas.png"
    export_scene_png(win._model.scene(), str(out), background="canvas")
    img = QtGui.QImage(str(out))
    corner = img.pixelColor(0, 0)
    assert corner.alpha() == 255
    assert corner.name() == "#123456"


def test_export_scene_png_background_canvas_falls_back_to_white_when_unset(win, tmp_path):
    """A blank ("") scene background (item 5's "follow the theme" sentinel)
    has no live-theme meaning for a standalone export -- "canvas" falls back
    to a plain white fill rather than an undefined color."""
    out = tmp_path / "canvas_default.png"
    export_scene_png(win._model.scene(), str(out), background="canvas")
    img = QtGui.QImage(str(out))
    corner = img.pixelColor(0, 0)
    assert corner.alpha() == 255
    assert corner.red() > 250 and corner.green() > 250 and corner.blue() > 250


# -- prompt_and_export: format inference + background/scale prompts ---------


def test_prompt_and_export_defaults_to_png(win, tmp_path, monkeypatch):
    target = tmp_path / "drawing"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "PNG image (*.png)")
    )
    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", lambda *a, **k: (a[3][a[4]], True))
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert error is None
    assert path == str(target) + ".png"
    assert (tmp_path / "drawing.png").read_bytes()[:8] == _PNG_MAGIC


def test_prompt_and_export_svg_selectable_via_extension(win, tmp_path, monkeypatch):
    target = tmp_path / "drawing.svg"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "SVG image (*.svg)")
    )
    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", lambda *a, **k: (a[3][a[4]], True))
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert error is None
    assert path == str(target)
    assert target.exists()


def test_prompt_and_export_format_falls_back_to_the_chosen_filter(win, tmp_path, monkeypatch):
    """No extension typed -> the SELECTED filter (not just the extension)
    decides the format."""
    target = tmp_path / "drawing"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "SVG image (*.svg)")
    )
    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", lambda *a, **k: (a[3][a[4]], True))
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert error is None
    assert path == str(target) + ".svg"


def test_prompt_and_export_cancel_at_file_dialog_writes_nothing(win, tmp_path, monkeypatch):
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert path is None and error is None
    assert not list(tmp_path.iterdir())


def test_prompt_and_export_cancel_at_background_prompt_writes_nothing(win, tmp_path, monkeypatch):
    target = tmp_path / "drawing.png"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "PNG image (*.png)")
    )
    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", lambda *a, **k: ("Canvas color", False))
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert path is None and error is None
    assert not target.exists()


def test_prompt_and_export_cancel_at_scale_prompt_writes_nothing(win, tmp_path, monkeypatch):
    """The scale prompt (PNG only) can also be cancelled -- no partial write."""
    target = tmp_path / "drawing.png"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "PNG image (*.png)")
    )
    calls = {"n": 0}

    def _fake_get_item(*_a, **_k):
        calls["n"] += 1
        if calls["n"] == 1:  # background prompt: accept the default
            return "Canvas color", True
        return "2x", False  # scale prompt: cancel

    monkeypatch.setattr(QtWidgets.QInputDialog, "getItem", _fake_get_item)
    path, error = export_dialog.prompt_and_export(win, win._model.scene())
    assert path is None and error is None
    assert not target.exists()
