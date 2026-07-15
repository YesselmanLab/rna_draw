"""Headless Qt tests for `StyleGallery` (the Stylize Pass 2 redesign).

The 2x2 grid of one-click Style tiles: 4 checkable, mutually-exclusive
buttons labelled "Style 1".."Style 4"; `styleChosen` fires the clicked
tile's label; `set_active` checks exactly one tile (or none); `set_scenes`
(fed by `style_presets.preset_scenes` on a real structure) gives every tile
a non-null icon. All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtWidgets  # noqa: E402

from rna_draw.gui.desktop.style_gallery import (  # noqa: E402
    STYLE_LABELS,
    StyleGallery,
    _thumbnail,
)
from rna_draw.gui.desktop.style_presets import preset_scenes  # noqa: E402
from rna_draw.gui.model import DEMO_SS, EditorModel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


def test_gallery_has_four_checkable_style_buttons():
    gallery = StyleGallery()
    assert set(gallery._buttons) == {"Style 1", "Style 2", "Style 3", "Style 4"}
    for btn in gallery._buttons.values():
        assert btn.isCheckable() is True


def test_set_active_checks_exactly_one_tile():
    gallery = StyleGallery()
    gallery.set_active("Style 3")
    for label, btn in gallery._buttons.items():
        assert btn.isChecked() == (label == "Style 3")

    gallery.set_active(None)
    assert all(not btn.isChecked() for btn in gallery._buttons.values())


def test_clicking_a_tile_emits_style_chosen():
    gallery = StyleGallery()
    chosen: list[str] = []
    gallery.styleChosen.connect(chosen.append)
    gallery._buttons["Style 2"].click()
    assert chosen == ["Style 2"]


def test_set_scenes_gives_every_tile_a_non_null_icon():
    model = EditorModel.from_ss(DEMO_SS)
    gallery = StyleGallery()
    gallery.set_scenes(preset_scenes(model))
    for label in STYLE_LABELS:
        assert gallery._buttons[label].icon().isNull() is False


def test_thumbnail_returns_a_blank_tile_on_empty_geometry():
    # A structureless scene makes build_export_scene raise ValueError; the guard
    # must swallow it and return a correctly-sized (blank) pixmap, never raise.
    pixmap = _thumbnail({"nucleotides": [], "connectors": [], "pairs": []})
    assert pixmap.isNull() is False
    assert pixmap.size().width() > 0 and pixmap.size().height() > 0
