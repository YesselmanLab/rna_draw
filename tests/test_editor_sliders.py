"""Headless tests for the percentage size sliders + "Show spheres" toggle.

All run under ``QT_QPA_PLATFORM=offscreen``. The style panel now expresses the
nucleotide/connector sizes as PERCENTAGES of a base default (100% = the old
look) and carries a "Show spheres" switch; both are display-only, so they never
move a coordinate or the layout ``node_r`` the overlap checker gates on. We
assert the percentages map through ``view_style`` into the scene style block,
that the drawn disk radius scales (and disappears) accordingly, and that
everything round-trips through ``to_document`` / ``from_document``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.scene_view import _NT_INDEX_KEY, RnaScene  # noqa: E402
from rna_draw.gui.model import (  # noqa: E402
    DEMO_SS,
    EditorModel,
    view_style,
)
from rna_draw.style import default_preset  # noqa: E402

_SEQ = "GGGGAAACCCCAAAGGGGAAACCCCAAAAGGGGAAACCCCA"[: len(DEMO_SS)]


@pytest.fixture
def app_window():
    app, win = build_app(ss=DEMO_SS, seq=_SEQ)
    yield app, win
    win.close()


def _disk_items(scene: RnaScene) -> list[QtWidgets.QGraphicsEllipseItem]:
    """Every nucleotide-disk ellipse item (they carry the nt index as data)."""
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsEllipseItem) and it.data(_NT_INDEX_KEY) is not None
    ]


# -- (a) sphere % is a display scale: changes drawn radius, not geometry -------


def _view_pct(win, key):
    """Read a view-band percent FRESH off the model (set_style deep-copies the
    preset, so the model's preset object changes identity every edit)."""
    return int(win._model.preset.extra["view"].get(key, 100))


def test_undo_reverts_a_live_style_edit(app_window):
    # Regression: panel and model must not alias one preset object, or the
    # panel's in-place edit would mutate the model before push_undo snapshots
    # it and undo would be a no-op. See EditorModel.set_style / load_preset.
    _, win = app_window
    panel = win._panel
    before = _view_pct(win, "sphere_pct")
    after = 50 if before != 50 else 60

    panel._set_view("sphere_pct", after)  # one gesture -> one undo entry
    assert _view_pct(win, "sphere_pct") == after
    assert win._model.can_undo()

    win._on_undo()
    assert _view_pct(win, "sphere_pct") == before  # model reverted
    assert panel._pct_sliders["sphere_pct"].value() == before  # panel re-synced


def test_sphere_pct_scales_drawn_radius_without_moving_geometry(app_window):
    _, win = app_window
    panel, model, view = win._panel, win._model, win._view
    before_xy = list(zip(model._x, model._y))
    before_node_r = model._node_r

    panel._pct_sliders["sphere_pct"].setValue(60)
    win._on_style_visual()

    style = model.scene()["style"]
    assert style["sphere_scale"] == pytest.approx(0.60)
    # geometry + gate radius untouched (display-only, never a relayout)
    assert list(zip(model._x, model._y)) == before_xy
    assert model._node_r == before_node_r

    # the drawn disks are actually smaller than the layout radius
    disks = _disk_items(view._scene)
    assert disks
    drawn_r = disks[0].rect().width() / 2.0
    assert drawn_r == pytest.approx(model._node_r * 0.60)


def test_sphere_pct_slider_is_capped_at_100(app_window):
    """100% is both the default AND the maximum -- spheres exactly TOUCH
    their neighbours at 100% (item 1 of the Stylize followups); the slider
    must not be able to push them into gross overlap above that."""
    _, win = app_window
    panel, model, view = win._panel, win._model, win._view
    slider = panel._pct_sliders["sphere_pct"]
    assert slider.maximum() == 100
    slider.setValue(220)  # Qt clamps an out-of-range setValue to the max
    win._on_style_visual()
    disks = _disk_items(view._scene)
    drawn_r = disks[0].rect().width() / 2.0
    assert drawn_r == pytest.approx(model._node_r * 1.0)


# -- (b) letter % and width % map through to the style block -------------------


def test_letter_and_width_pcts_map_to_style(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    # "Letter size" now ranges 40..100 (100% -- what used to be 200% -- is
    # both the default AND the max; see item 1 of the Stylize followups).
    panel._pct_sliders["letter_pct"].setValue(70)
    panel._pct_sliders["edge_pct"].setValue(200)
    panel._pct_sliders["pair_pct"].setValue(50)
    panel._pct_sliders["backbone_pct"].setValue(0)
    panel._pct_sliders["routed_pct"].setValue(300)
    win._on_style_visual()
    style = model.scene()["style"]
    assert style["letter_scale"] == pytest.approx(0.70)
    assert style["nt_edge_width"] == pytest.approx(1.0 * 2.0)
    assert style["pair_width"] == pytest.approx(1.6 * 0.5)
    assert style["backbone_width"] == pytest.approx(0.0)
    assert style["routed_width"] == pytest.approx(1.6 * 3.0)


def test_pair_gap_pct_maps_to_style_and_is_independent_of_bond_gap_pct(app_window):
    """Item 3: `pair_gap_pct` is a SEPARATE control from `bond_gap_pct` (the
    letters-mode backbone gap) -- moving one must not move the other."""
    _, win = app_window
    panel, model = win._panel, win._model
    panel._pct_sliders["pair_gap_pct"].setValue(40)
    win._on_style_visual()
    style = model.scene()["style"]
    assert style["pair_gap_scale"] == pytest.approx(0.40)
    assert style["bond_gap_scale"] == pytest.approx(1.0)  # untouched


# -- (c) "Show spheres" off: no disk items, but backbone/pairs/letters remain --


def test_show_spheres_off_hides_disks_only(app_window):
    _, win = app_window
    panel, model, view = win._panel, win._model, win._view
    assert model.scene()["style"]["show_spheres"] is True
    assert _disk_items(view._scene)  # on by default

    panel._show_spheres_cb.setChecked(False)
    win._on_style_visual()
    assert model.scene()["style"]["show_spheres"] is False

    scene = view._scene
    assert _disk_items(scene) == []  # no nucleotide disks
    # backbone (path) and pair lines still render
    paths = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]
    lines = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    texts = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert paths  # backbone
    assert lines  # base pairs
    assert texts  # letters still visible


# -- (c2) "Show backbone" off: no backbone item, pairs/letters remain ----------


def test_show_backbone_off_hides_backbone_only(app_window):
    """Item 4: `show_backbone=False` must drop the backbone path/lines but
    leave pairs, numbers, and letters/disks drawing exactly as before."""
    _, win = app_window
    panel, model, view = win._panel, win._model, win._view
    assert model.scene()["style"]["show_backbone"] is True
    scene = view._scene
    before_paths = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]
    assert any(it.zValue() == -10 for it in before_paths)  # the backbone path

    panel._show_backbone_cb.setChecked(False)
    win._on_style_visual()
    assert model.scene()["style"]["show_backbone"] is False

    scene = view._scene
    paths = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]
    assert not any(it.zValue() == -10 for it in paths)  # no backbone path
    lines = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    texts = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    disks = _disk_items(scene)
    assert lines  # base pairs still render
    assert texts  # numbers/letters still render
    assert disks  # disks still render

    panel._show_backbone_cb.setChecked(True)
    win._on_style_visual()
    assert model.scene()["style"]["show_backbone"] is True


def test_show_backbone_off_in_letters_mode_hides_backbone_only(app_window):
    """The same toggle also gates the LETTERS-mode gapped backbone."""
    _, win = app_window
    panel, view = win._panel, win._view
    panel.set_render_style("letters")
    win._on_style_visual()

    def _backbone_lines(scene) -> int:
        # In letters mode every drawn line is either the backbone or a pair
        # rung; with no pairs selected this hairpin's rungs are markers/lines
        # too, so count against the BEFORE/AFTER delta instead of an absolute.
        return len([it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)])

    before = _backbone_lines(view._scene)
    panel._show_backbone_cb.setChecked(False)
    win._on_style_visual()
    after = _backbone_lines(view._scene)
    assert after < before  # the backbone segments are gone
    texts = [it for it in view._scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert texts  # letters still render


# -- (c3) "Show pairing" off: no pair rungs, everything else remains -----------


def test_show_pairs_off_hides_pair_rungs_only(app_window):
    """`show_pairs=False` drops the base-pair rungs but leaves backbone,
    disks, and numbers/letters drawing (peer of show_spheres/backbone)."""
    _, win = app_window
    panel, model, view = win._panel, win._model, win._view
    assert model.scene()["style"]["show_pairs"] is True
    scene = view._scene
    assert [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]  # rungs on

    panel._show_pairs_cb.setChecked(False)
    win._on_style_visual()
    assert model.scene()["style"]["show_pairs"] is False

    scene = view._scene
    lines = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    paths = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]
    disks = _disk_items(scene)
    texts = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert lines == []  # no pair rungs
    assert any(it.zValue() == -10 for it in paths)  # backbone remains
    assert disks and texts  # disks + numbers/letters remain


def test_show_pairs_off_in_letters_mode_hides_rungs(app_window):
    """The same toggle gates the LETTERS-mode typed pair rungs too."""
    _, win = app_window
    panel, view = win._panel, win._view
    panel.set_render_style("letters")
    win._on_style_visual()

    def _lines(scene) -> int:
        return len([it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)])

    before = _lines(view._scene)
    panel._show_pairs_cb.setChecked(False)
    win._on_style_visual()
    assert _lines(view._scene) < before  # pair rungs gone
    texts = [it for it in view._scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert texts  # letters still render


def test_pair_gap_changes_the_default_rung_length(app_window):
    # Regression: the DEFAULT (auto -> line) rung must HONOR "Pair gap" -- a
    # larger gap draws a shorter rung. Pass-1's auto -> large ignored it, so
    # the slider looked dead on a fresh structure.
    _, win = app_window
    panel, view = win._panel, win._view

    def _mean_rung_len() -> float:
        lines = [
            it
            for it in view._scene.items()
            if isinstance(it, QtWidgets.QGraphicsLineItem) and it.zValue() == -5
        ]
        assert lines, "no default pair rungs drawn"
        return sum(it.line().length() for it in lines) / len(lines)

    panel._pct_sliders["pair_gap_pct"].setValue(40)
    win._on_style_visual()
    short_gap = _mean_rung_len()

    panel._pct_sliders["pair_gap_pct"].setValue(100)
    win._on_style_visual()
    long_gap = _mean_rung_len()

    assert long_gap < short_gap  # bigger gap -> shorter drawn rung


# -- (d) round-trip through to_document / from_document ------------------------


def test_slider_view_round_trips_through_document():
    model = EditorModel.from_ss(DEMO_SS, seq=_SEQ)
    preset = default_preset()
    preset.extra["view"] = {
        "sphere_pct": 75,
        "letter_pct": 130,
        "edge_pct": 250,
        "pair_pct": 40,
        "backbone_pct": 10,
        "routed_pct": 180,
        "show_spheres": False,
    }
    model.set_style(preset)

    doc = model.to_document()
    restored = EditorModel.from_document(doc)
    style = view_style(restored.preset)
    assert style["sphere_scale"] == pytest.approx(0.75)
    assert style["letter_scale"] == pytest.approx(1.30)
    assert style["nt_edge_width"] == pytest.approx(1.0 * 2.5)
    assert style["pair_width"] == pytest.approx(1.6 * 0.4)
    assert style["backbone_width"] == pytest.approx(2.0 * 0.1)
    assert style["routed_width"] == pytest.approx(1.6 * 1.8)
    assert style["show_spheres"] is False


# -- (e) MainWindow builds with sliders/toggle; a slider drag restyles ---------


def test_mainwindow_has_sliders_and_toggle_live(app_window):
    _, win = app_window
    panel = win._panel
    for key in ("sphere_pct", "letter_pct", "edge_pct", "pair_pct", "backbone_pct", "routed_pct"):
        assert key in panel._pct_sliders
    assert panel._show_spheres_cb is not None

    fired = []
    panel.visualChanged.connect(lambda: fired.append(True))
    # "sphere_pct" tops out at 100% (item 1); use a slider whose range still
    # allows a genuine move to prove the wiring, then check sphere_pct
    # separately at its own max.
    panel._pct_sliders["edge_pct"].setValue(180)
    assert fired  # moving a slider emits visualChanged
    # and the model restyles through the wired handler
    win._on_style_visual()
    assert win._model.scene()["style"]["nt_edge_width"] == pytest.approx(1.0 * 1.80)

    panel._pct_sliders["sphere_pct"].setValue(60)
    win._on_style_visual()
    assert win._model.scene()["style"]["sphere_scale"] == pytest.approx(0.60)


# -- PNGs: spheres OFF (letters + backbone) and 60% sphere size ----------------


def _render_png(view, out_path: str, bg: str = "#ffffff") -> None:
    scene = view._scene
    rect = scene.itemsBoundingRect().adjusted(-20, -20, 20, 20)
    img = QtGui.QImage(700, 560, QtGui.QImage.Format.Format_ARGB32)
    img.fill(QtGui.QColor(bg))
    painter = QtGui.QPainter(img)
    scene.render(painter, QtCore.QRectF(img.rect()), rect)
    painter.end()
    assert img.save(out_path)


def test_render_pngs(app_window):
    _, win = app_window
    panel, view = win._panel, win._view
    scratch = os.environ.get(
        "CLAUDE_SCRATCH",
        "/private/tmp/claude-503/-Users-jyesselman2-local-code-python-developing-rna-draw/"
        "641187e9-926c-4fa2-a1cd-2ce8215f508a/scratchpad",
    )
    os.makedirs(scratch, exist_ok=True)

    panel.set_show_letters(True)
    panel._show_spheres_cb.setChecked(False)
    win._on_style_visual()
    _render_png(view, os.path.join(scratch, "spheres_off.png"))

    panel._show_spheres_cb.setChecked(True)
    panel._pct_sliders["sphere_pct"].setValue(60)
    win._on_style_visual()
    _render_png(view, os.path.join(scratch, "sphere_60pct.png"))
