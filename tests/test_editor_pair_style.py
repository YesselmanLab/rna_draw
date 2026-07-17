"""Qt tests for base-pair symbol RENDERING, hit-testing, panel UI, and SVG export.

Covers `pair_symbols.draw_pair_symbol`/`nearest_pair`, `RnaScene._build_pair_rungs`
+ the SELECTED-pair teal emphasis, the `allow_pair_select` mode gate (a REAL
mouse-event test -- it fails if the gate is deleted, not just a flag-copy
check), the `PairStyleSection` quick picks + honest-limit hint, the
`LwPickerPopover` row list + `MainWindow` wiring (assign to a selected pair /
set the document default / hide outside Stylize), and the SVG export fix. All
run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.lw_picker import LwPickerPopover  # noqa: E402
from rna_draw.gui.desktop.modes import EditorMode  # noqa: E402
from rna_draw.gui.desktop.pair_style_section import PairStyleSection  # noqa: E402
from rna_draw.gui.desktop.pair_symbols import (  # noqa: E402
    Rung,
    RungStyle,
    draw_pair_symbol,
    nearest_pair,
)
from rna_draw.gui.desktop.scene_view import SELECT_TEAL, RnaScene  # noqa: E402
from rna_draw.gui.desktop.style_panel import StylePanel  # noqa: E402
from rna_draw.gui.desktop.svg_export import export_scene_svg  # noqa: E402
from rna_draw.gui.desktop.theme import SELECT_TEAL as SELECT_TEAL_HEX  # noqa: E402
from rna_draw.gui.model import LW_GROUPS, EditorModel  # noqa: E402
from rna_draw.style import default_preset  # noqa: E402

# Same fixture hairpin as `tests/test_render_style.py`'s `_BOND_SS`/`_BOND_SEQ`:
# from outside in, pairs are GC (0,11) / AU (1,10) / GU (2,9) / other (3,8).
_BOND_SS = "((((....))))"
_BOND_SEQ = "GAGGAAAAAUUC"


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


@pytest.fixture
def win():
    _, w = build_app(ss=_BOND_SS, seq=_BOND_SEQ)
    # `win` tests exercise Arrange behavior (rung-click never selects a pair);
    # the app now opens on Build, so set Arrange explicitly. `win_stylize`
    # overrides to Stylize on top of this.
    w._mode_controller.set_mode(EditorMode.ARRANGE)
    yield w
    w.close()


@pytest.fixture
def win_stylize(win):
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    return win


def _letters_scene(model: EditorModel) -> RnaScene:
    preset = default_preset()
    preset.extra["view"] = {"render_style": "letters"}
    model.set_style(preset)
    scene_obj = RnaScene()
    scene_obj.build(model.scene(), selection=None)
    return scene_obj


def _click(view, scene_pt: QtCore.QPointF) -> None:
    """A real press-then-release with no movement in between (a plain click)."""
    vpt = QtCore.QPointF(view.mapFromScene(scene_pt))
    press = QtGui.QMouseEvent(
        QtCore.QEvent.Type.MouseButtonPress,
        vpt,
        QtCore.Qt.MouseButton.LeftButton,
        QtCore.Qt.MouseButton.LeftButton,
        QtCore.Qt.KeyboardModifier.NoModifier,
    )
    view.mousePressEvent(press)
    release = QtGui.QMouseEvent(
        QtCore.QEvent.Type.MouseButtonRelease,
        vpt,
        QtCore.Qt.MouseButton.LeftButton,
        QtCore.Qt.MouseButton.LeftButton,
        QtCore.Qt.KeyboardModifier.NoModifier,
    )
    view.mouseReleaseEvent(release)


def _rung_click_point(view, i: int, j: int) -> QtCore.QPointF:
    """A point that hits pair (i, j)'s rung WITHOUT also hitting either nt disk.

    The demo hairpin's rung length (~28 units) is short enough that the two
    nt hit-test rings (radius ``node_r * 1.6``) overlap at the geometric
    midpoint, so a naive midpoint click always resolves to a NUCLEOTIDE, not
    the pair -- which would make the mode-gate test (T-17) pass for the wrong
    reason even with the gate deleted. This offsets perpendicular from the
    midpoint by ``node_r * 0.83`` (inside the pair-rung threshold of
    ``node_r * 0.9``, outside both nt rings for this geometry) so the click
    can ONLY resolve through the rung hit-test path.
    """
    seg = next(s for s in view._scene.pair_segments() if {s[0], s[1]} == {i, j})
    p_i, p_j = seg[2], seg[3]
    mx, my = (p_i.x() + p_j.x()) / 2.0, (p_i.y() + p_j.y()) / 2.0
    dx, dy = p_j.x() - p_i.x(), p_j.y() - p_i.y()
    length = math.hypot(dx, dy)
    perp_x, perp_y = -dy / length, dx / length
    offset = view._scene.node_r() * 0.83
    return QtCore.QPointF(mx + perp_x * offset, my + perp_y * offset)


# -- T-14/T-15: renderer -- table-driven markers, spheres honors an override --


def test_hh_cis_draws_a_square_marker():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "hh_cis")
    scene_obj = _letters_scene(model)
    squares = [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsRectItem)]
    assert squares


def test_ss_trans_draws_an_unfilled_triangle():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "ss_trans")
    scene_obj = _letters_scene(model)
    triangles = [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsPolygonItem)]
    assert triangles
    assert triangles[0].brush().style() == QtCore.Qt.BrushStyle.NoBrush


def test_gc_cis_wc_draws_a_second_parallel_line():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    baseline = len(
        [it for it in _letters_scene(model).items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    )
    model.set_pair_symbol(2, 9, "gc_cis_wc")  # override the GU pair to a double line
    after = len(
        [it for it in _letters_scene(model).items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    )
    assert after == baseline + 1


def test_spheres_unassigned_scene_draws_no_marker_items():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)  # default = spheres, all "line" (gapped)
    scene_obj = RnaScene()
    scene_obj.build(model.scene(), selection=None)
    assert [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsRectItem)] == []
    assert [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsPolygonItem)] == []


def test_spheres_assigned_symbol_draws_a_marker():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "wh_cis")
    scene_obj = RnaScene()
    scene_obj.build(model.scene(), selection=None)
    assert [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsRectItem)]


# -- T-16: nearest_pair hit-test ----------------------------------------------


def test_nearest_pair_hits_midpoint_and_misses_far_away():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    scene_obj = RnaScene()
    scene_obj.build(model.scene(), selection=None)
    segments = scene_obj.pair_segments()
    seg = next(s for s in segments if {s[0], s[1]} == {0, 11})
    mid = QtCore.QPointF((seg[2].x() + seg[3].x()) / 2.0, (seg[2].y() + seg[3].y()) / 2.0)
    threshold = scene_obj.node_r() * 0.9
    assert nearest_pair(segments, mid, threshold) == (0, 11)
    far = QtCore.QPointF(mid.x() + 1_000_000.0, mid.y() + 1_000_000.0)
    assert nearest_pair(segments, far, threshold) is None


def test_draw_pair_symbol_falls_back_to_unknown_on_a_bad_key():
    scene_obj = RnaScene()
    rung = Rung(QtCore.QPointF(0, 0), QtCore.QPointF(20, 0), 2.0, 2.0)
    style = RungStyle(SELECT_TEAL, 1.5, 10.0, -5.0)
    draw_pair_symbol(scene_obj, rung, "not-a-real-symbol", style)
    # `unknown`'s draw spec is 1 line + 1 filled circle marker.
    assert [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]
    assert [it for it in scene_obj.items() if isinstance(it, QtWidgets.QGraphicsEllipseItem)]


def test_draw_pair_symbol_is_a_no_op_when_the_gap_swallows_the_rung():
    scene_obj = RnaScene()
    rung = Rung(QtCore.QPointF(0, 0), QtCore.QPointF(10, 0), 100.0, 100.0)
    style = RungStyle(SELECT_TEAL, 1.5, 10.0, -5.0)
    draw_pair_symbol(scene_obj, rung, "large", style)
    assert scene_obj.items() == []


def test_nearest_pair_handles_a_degenerate_zero_length_segment():
    seg = (0, 1, QtCore.QPointF(5, 5), QtCore.QPointF(5, 5))
    assert nearest_pair([seg], QtCore.QPointF(5, 6), 2.0) == (0, 1)
    assert nearest_pair([seg], QtCore.QPointF(50, 50), 2.0) is None


def test_click_on_a_nucleotide_selects_the_nt_not_a_pair(win_stylize):
    view, model = win_stylize._view, win_stylize._model
    nt_pos = view._scene.nt_positions()[0]
    _click(view, nt_pos)
    assert model.sel_kind != "pair"


# -- T-17: THE MODE-GATE TEST (real mouse event; fails if the gate vanishes) --


def test_arrange_mode_rung_click_never_selects_a_pair(win):
    assert win._mode_controller.current is EditorMode.ARRANGE
    view, model = win._view, win._model
    assert win._view._options.allow_pair_select is False
    pt = _rung_click_point(view, 0, 11)
    _click(view, pt)
    # Without the `allow_pair_select` gate in `mousePressEvent`, this exact
    # click would resolve to `_select_pair_at(0, 11)` and `sel_kind` would be
    # "pair" -- Arrange's box-select/deselect path must run instead.
    assert model.sel_kind != "pair"


# -- T-18: Stylize pair click selects + teal-tints the rung -------------------


def test_stylize_pair_click_selects_pair_and_tints_teal(win_stylize):
    view, model = win_stylize._view, win_stylize._model
    assert win_stylize._view._options.allow_pair_select is True
    pt = _rung_click_point(view, 0, 11)
    _click(view, pt)
    assert model.sel_kind == "pair"
    assert set(model.sel_indices) == {0, 11}
    assert model.scene()["selected_pair"] == [0, 11]
    teal_lines = [
        it
        for it in view._scene.items()
        if isinstance(it, QtWidgets.QGraphicsLineItem) and it.pen().color() == SELECT_TEAL
    ]
    assert teal_lines


# -- T-19: quick-pick panel ----------------------------------------------------


def test_quick_pick_writes_pair_style_and_emits_visual_changed():
    panel = StylePanel()
    seen: list[str | None] = []
    panel.visualChanged.connect(lambda: seen.append(panel.preset().extra["view"].get("pair_style")))
    panel._pair_style_section.styleSelected.emit("large")
    panel._pair_style_section.styleSelected.emit("circle")
    panel._pair_style_section.styleSelected.emit("auto")
    assert seen == ["large", "circle", "auto"]


def test_pair_style_section_syncs_without_reemitting():
    panel = StylePanel()
    seen: list[str] = []
    panel._pair_style_section.styleSelected.connect(lambda k: seen.append(k))
    preset = default_preset()
    preset.extra["view"] = {"pair_style": "circle"}
    panel.load_preset(preset)
    assert panel._pair_style_section._buttons["circle"].isChecked() is True
    assert panel._pair_style_section._buttons["large"].isChecked() is False
    assert seen == []  # programmatic sync must never re-emit styleSelected


def test_honest_limit_hint_and_tooltip_present():
    section = PairStyleSection()
    labels = " ".join(lbl.text() for lbl in section.findChildren(QtWidgets.QLabel)).lower()
    assert "composition" in labels
    assert "not inferable" in labels
    assert "no edge or cis/trans is inferred" in section._buttons["auto"].toolTip().lower()


def test_pair_style_section_real_clicks_emit_styleselected_and_lwrequested():
    section = PairStyleSection()
    picks: list[str] = []
    section.styleSelected.connect(picks.append)
    section._buttons["large"].click()
    assert picks == ["large"]

    lw_clicks: list[bool] = []
    section.lwRequested.connect(lambda: lw_clicks.append(True))
    section._lw_btn.click()
    assert lw_clicks == [True]


def test_pair_style_section_loading_guard_suppresses_quick_click():
    section = PairStyleSection()
    section._loading = True
    picks: list[str] = []
    section.styleSelected.connect(picks.append)
    section._on_quick_clicked("large")
    assert picks == []


# -- T-21: the popover's row list ----------------------------------------------


def test_popover_lists_exactly_the_16_mockup_rows_in_order():
    popover = LwPickerPopover()
    expected = [s.value for _title, symbols in LW_GROUPS for s in symbols]
    assert list(popover._rows.keys()) == expected
    assert len(popover._rows) == 16
    all_text = " ".join(btn.text().lower() for btn in popover._rows.values())
    for forbidden in ("bifurcat", "water", "single h-bond", "single hydrogen"):
        assert forbidden not in all_text


def test_popover_has_the_honest_limit_notice():
    popover = LwPickerPopover()
    labels = " ".join(lbl.text() for lbl in popover.findChildren(QtWidgets.QLabel)).lower()
    assert "cannot infer" in labels
    assert "your annotation, not a prediction" in labels


def test_popover_target_default_sync_and_placement():
    popover = LwPickerPopover()
    popover.set_target("pair", "Pair 8·17")
    assert popover._target_lbl.text() == "Pair 8·17"
    popover.sync_default("ww_cis")
    assert popover._rows["ww_cis"].isChecked() is True
    assert popover._rows["ww_trans"].isChecked() is False
    popover.apply_theme("light")
    popover.apply_theme("dark")
    rect = QtCore.QRect(0, 0, 800, 600)
    popover.place_top_right(rect)
    assert popover.x() <= rect.right()
    assert popover.y() >= rect.top()


# -- T-22/T-23: MainWindow <-> popover wiring ---------------------------------


def test_lw_symbol_assigns_to_selected_pair_in_one_undo_step(win_stylize):
    model = win_stylize._model
    model.select_pair(0, 11)
    assert model.can_undo() is False
    win_stylize._stylize.on_lw_symbol("wh_cis")
    assert model.pair_symbols == {(0, 11): "wh_cis"}
    assert len(model._undo) == 1
    assert "manual annotation" in win_stylize.statusBar().currentMessage()
    assert model.undo() is True
    assert model.pair_symbols == {}


def test_lw_symbol_with_nothing_selected_sets_document_default_and_keeps_overrides(win_stylize):
    model = win_stylize._model
    model.set_pair_symbol(1, 10, "au_cis_wc")  # pre-existing manual pick
    model.deselect()
    win_stylize._stylize.on_lw_symbol("ww_trans")
    view = model.preset.extra["view"]
    assert view["pair_style"] == "lw"
    assert view["pair_lw_default"] == "ww_trans"
    pairs = {(p["i"], p["j"]): p for p in model.scene()["pairs"]}
    assert pairs[(1, 10)]["symbol"] == "au_cis_wc"  # kept its own override
    assert pairs[(0, 11)]["symbol"] == "ww_trans"  # adopts the new default


def test_lw_picker_hidden_outside_stylize(win_stylize):
    # `isVisible()` needs a shown ancestor (the window is never shown in
    # these headless tests), so assert the popover's own shown/hidden state

    win_stylize._lw_picker.show()
    assert not win_stylize._lw_picker.isHidden()
    win_stylize._mode_controller.set_mode(EditorMode.ARRANGE)
    assert win_stylize._lw_picker.isHidden()


# -- T-25: SVG export -----------------------------------------------------------


def test_svg_export_carries_marker_geometry_and_no_teal_selected_pair(tmp_path):
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "hh_cis")
    model.select_pair(0, 11)  # would carry a teal rung if not suppressed
    preset = default_preset()
    preset.extra["view"] = {"render_style": "letters"}
    model.set_style(preset)
    path = tmp_path / "pairs.svg"
    export_scene_svg(model.scene(), str(path))
    svg = path.read_text()
    assert SELECT_TEAL_HEX.lower() not in svg.lower()
    assert "<rect" in svg  # the hh_cis square marker
