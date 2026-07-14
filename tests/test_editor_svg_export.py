"""Headless tests for the editor's SVG export.

Covers `rna_draw.gui.desktop.svg_export.export_scene_svg` (a view-free render of
a fresh RnaScene to QSvgGenerator) and the File-menu "Export as SVG…" wiring.
All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import xml.etree.ElementTree as ET
from collections import Counter

import pytest

PySide6 = pytest.importorskip("PySide6")

from rna_draw.gui.desktop import svg_export  # noqa: E402
from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.svg_export import export_scene_svg  # noqa: E402
from rna_draw.gui.model import DEMO_SS  # noqa: E402


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


def _tags(path) -> Counter:
    """Count local element tag names (namespace-stripped) in an SVG file."""
    root = ET.parse(path).getroot()
    return Counter(el.tag.split("}")[-1] for el in root.iter())


# -- pure render ------------------------------------------------------------


def test_export_writes_wellformed_svg(win, tmp_path):
    out = tmp_path / "fig.svg"
    export_scene_svg(win._model.scene(), str(out))
    assert out.exists() and out.stat().st_size > 0
    root = ET.parse(out).getroot()  # also proves well-formed XML
    assert root.tag.endswith("svg")
    assert "viewBox" in root.attrib
    assert root.attrib.get("width")


def test_export_circle_count_matches_nucleotides(win, tmp_path):
    scene = win._model.scene()
    out = tmp_path / "fig.svg"
    export_scene_svg(scene, str(out))
    tags = _tags(out)
    # default spheres style draws one disk per nucleotide
    assert tags["circle"] == len(scene["nucleotides"])
    assert tags["text"] >= 1  # residue letters/numbers present


def test_export_ignores_model_selection(win, tmp_path):
    """Export builds its own tint-free scene, so a live selection can't leak in."""
    plain = tmp_path / "plain.svg"
    export_scene_svg(win._model.scene(), str(plain))
    win._model.select_indices([3, 4, 5, 6])
    selected = tmp_path / "selected.svg"
    export_scene_svg(win._model.scene(), str(selected))
    # same full circle count regardless of selection state
    n_nt = len(win._model.scene()["nucleotides"])
    assert _tags(plain)["circle"] == _tags(selected)["circle"] == n_nt


def test_export_does_not_mutate_model(win, tmp_path):
    before_sel = list(win._model.sel_indices)
    before_scene = win._model.scene()
    export_scene_svg(win._model.scene(), str(tmp_path / "fig.svg"))
    assert list(win._model.sel_indices) == before_sel
    assert win._model.scene() == before_scene


def test_export_empty_scene_raises(win, tmp_path, monkeypatch):
    """A drawing with no geometry (null bounds) raises rather than writing junk."""
    from PySide6 import QtCore

    monkeypatch.setattr(svg_export.RnaScene, "itemsBoundingRect", lambda self: QtCore.QRectF())
    with pytest.raises(ValueError):
        export_scene_svg(win._model.scene(), str(tmp_path / "empty.svg"))


def test_export_appends_svg_extension_via_helper(win, tmp_path):
    """The module writes exactly the path it is given (extension logic is the caller's)."""
    out = tmp_path / "no_ext_here"
    export_scene_svg(win._model.scene(), str(out))
    assert out.exists()


# -- menu wiring ------------------------------------------------------------


def _svg_action(win):
    from PySide6 import QtGui

    acts = [a for a in win.findChildren(QtGui.QAction) if "SVG" in a.text()]
    assert acts, "no 'Export as SVG' action found"
    return acts[0]


def test_menu_action_exports_via_dialog(win, tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    target = tmp_path / "menu.svg"
    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "")
    )
    _svg_action(win).trigger()
    assert target.exists() and target.stat().st_size > 0


def test_menu_action_appends_extension(win, tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    monkeypatch.setattr(
        QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "fig"), "")
    )
    _svg_action(win).trigger()
    assert (tmp_path / "fig.svg").exists()


def test_menu_action_cancel_writes_nothing(win, tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
    _svg_action(win).trigger()  # must not raise
    assert not list(tmp_path.iterdir())
