"""Tests for `ArrangePanel` (widget structure + signals) and `ArrangeActions`
(wiring: undo pushes, view refresh, arrow-key shortcuts). All run under
``QT_QPA_PLATFORM=offscreen``, following `tests/test_mode_shell.py`'s fixtures.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.arrange_panel import ArrangePanel  # noqa: E402
from rna_draw.gui.desktop.modes import MODE_META, EditorMode  # noqa: E402
from rna_draw.gui.model import DEMO_SS  # noqa: E402


@pytest.fixture(autouse=True)
def _ensure_app():
    if QtWidgets.QApplication.instance() is None:
        QtWidgets.QApplication([])
    yield


@pytest.fixture
def panel():
    return ArrangePanel()


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


# -- ArrangePanel: structure --------------------------------------------------


def test_move_and_template_sections_exist_with_exact_titles(panel):
    assert panel.section("Move & rotate") is not None
    assert panel.section("Layout template") is not None
    assert panel.section("Move & rotate").is_expanded() is True
    assert panel.section("Layout template").is_expanded() is False


def test_flip_button_emits_flip_requested(panel):
    seen = []
    panel.flipRequested.connect(lambda: seen.append(True))
    panel.flip_btn.click()
    assert seen == [True]


def test_flip_drawing_button_emits_flip_drawing_requested(panel):
    seen = []
    panel.flipDrawingRequested.connect(lambda: seen.append(True))
    panel.flip_drawing_btn.click()
    assert seen == [True]


def test_reset_button_emits_reset_requested(panel):
    seen = []
    panel.resetRequested.connect(lambda: seen.append(True))
    panel.reset_btn.click()
    assert seen == [True]


def test_fit_and_relayout_buttons_emit_their_signals(panel):
    fit_seen, relayout_seen = [], []
    panel.fitRequested.connect(lambda: fit_seen.append(True))
    panel.relayoutRequested.connect(lambda: relayout_seen.append(True))
    panel.fit_btn.click()
    panel.relayout_btn.click()
    assert fit_seen == [True]
    assert relayout_seen == [True]


def test_nudge_button_toggles_the_pad_visibility(panel):
    # `isVisible()` needs a shown ancestor (the panel is never shown in these
    # headless tests); assert the pad's own shown/hidden request instead.
    assert panel.nudge_pad.isHidden() is True
    panel.nudge_btn.setChecked(True)
    assert panel.nudge_pad.isHidden() is False


def test_nudge_pad_emits_nudge_requested_up(panel):
    seen = []
    panel.nudgeRequested.connect(seen.append)
    panel.nudge_pad.button("up").click()
    assert seen == ["up"]


def test_template_default_is_radial_and_segment_click_changes_it(panel):
    assert panel.template() == "radial"
    seen = []
    panel.templateChanged.connect(seen.append)
    panel._template_buttons["horizontal"].click()
    assert panel.template() == "horizontal"
    assert seen == ["horizontal"]


def test_template_falls_back_to_radial_when_none_checked(panel):
    for btn in panel._template_buttons.values():
        btn.setChecked(False)
    assert panel.template() == "radial"


def test_set_capabilities_disables_flip_with_a_nonempty_tooltip(panel):
    panel.set_capabilities(False, True, True)
    assert panel.flip_btn.isEnabled() is False
    assert panel.flip_btn.toolTip() != ""
    panel.set_capabilities(True, True, True)
    assert panel.flip_btn.isEnabled() is True


def test_set_capabilities_gates_nudge_and_reset():
    panel = ArrangePanel()
    panel.set_capabilities(True, False, False)
    assert panel.nudge_btn.isEnabled() is False
    assert panel.reset_btn.isEnabled() is False


def test_hint_matches_the_corrected_no_overpromise_text():
    """Only residue granularity arms a free drag -- the hint must not claim
    "drag any element to move it freely" the way the mockup's copy does.
    """
    assert "move it freely" not in MODE_META[EditorMode.ARRANGE].hint.lower()


# -- theme: the checked segment carries the Arrange accent -------------------


def test_active_segment_qss_carries_the_arrange_accent(win):
    app = QtWidgets.QApplication.instance()
    style = app.styleSheet()
    assert "segButton:checked" in style
    assert MODE_META[EditorMode.ARRANGE].accent in style


# -- ArrangeActions: undo / view / status wiring ------------------------------


def _select_helix(win, index: int = 8):
    win._view._select_at(index)


def test_flip_pushes_one_undo_entry_and_is_reversible(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win, 0)  # a terminal helix: Flip is enabled
    depth = len(win._model._undo)
    before = list(win._model._x)
    win._arrange_panel.flipRequested.emit()
    assert len(win._model._undo) == depth + 1
    assert win._model._x != before
    assert win._model.undo() is True
    assert win._model._x == before


def test_flip_disabled_selection_is_a_true_noop(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win, 8)  # interior helix: can_flip() is False
    depth = len(win._model._undo)
    win._arrange_panel.flipRequested.emit()
    assert len(win._model._undo) == depth  # nothing pushed -- the op never ran


def test_flip_drawing_via_panel_pushes_undo_and_mirrors(win):
    depth = len(win._model._undo)
    before = list(win._model._x)
    win._arrange_panel.flipDrawingRequested.emit()
    assert len(win._model._undo) == depth + 1
    assert win._model._x != before


def test_actions_are_a_true_noop_with_no_model(win):
    """Every `ArrangeActions` handler must tolerate `window._model is None`
    (e.g. before the first `load_ss`) without raising.
    """
    win._model = None
    actions = win._arrange_actions
    actions.on_flip()
    actions.on_flip_drawing()
    actions.on_nudge("up")
    actions.on_reset()
    actions.on_template("horizontal")
    actions.on_relayout()
    actions.sync_capabilities()
    assert win._arrange_panel.flip_btn.isEnabled() is False


def test_on_nudge_ignores_an_unknown_direction(win):
    _select_helix(win)
    depth = len(win._model._undo)
    win._arrange_actions.on_nudge("sideways")
    assert len(win._model._undo) == depth


def test_nudge_pushes_one_undo_entry(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win)
    depth = len(win._model._undo)
    win._arrange_panel.nudgeRequested.emit("up")
    assert len(win._model._undo) == depth + 1


def test_nudge_into_a_neighbour_updates_the_overlap_status_label(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._view._select_at(0)
    win._model.select_at(0, "residue")
    dx = win._model._x[1] - win._model._x[0]
    dy = win._model._y[1] - win._model._y[0]
    win._model.push_undo()
    win._arrange_actions._apply(win._model.nudge_selection(dx, dy))
    assert "overlap" in win._overlap_label.text().lower()


def test_reset_pushes_one_undo_entry(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win)
    win._model.push_undo()
    win._model.rotate_selection(0.3)
    depth = len(win._model._undo)
    win._arrange_panel.resetRequested.emit()
    assert len(win._model._undo) == depth + 1


def test_template_change_pushes_one_undo_entry(win):
    depth = len(win._model._undo)
    win._arrange_panel.templateChanged.emit("horizontal")
    assert len(win._model._undo) == depth + 1


def test_fit_pushes_no_undo_entry(win):
    depth = len(win._model._undo)
    win._arrange_panel.fitRequested.emit()
    assert len(win._model._undo) == depth


def test_relayout_applies_the_staged_geometry_and_is_checked(win):
    """The node_r/spacing knobs (moved here from Stylize's old Canvas group,
    see item 6 of the Stylize followups) are staged on the panel and only
    take effect on "Relayout" -- never-silently-rescaling coordinates (B3).

    The rendered `node_r` may adaptively shrink BELOW the staged ceiling (the
    guaranteed-layout pipeline searches downward for the largest checker-clean
    radius -- see `iter_adaptive_params`), so this asserts the ceiling was
    actually applied, not that the render matches it exactly.
    """
    win._arrange_panel.node_r_sp.setValue(14.0)
    win._arrange_panel.relayoutRequested.emit()
    scene = win._model.scene()
    assert 0 < scene["node_r"] <= 14.0
    # never-silent: relayout adopts the checker's honest verdict
    assert isinstance(win._model.flagged, bool)
    assert len(scene["nucleotides"]) == len(DEMO_SS)
    # the live preset backing BOTH panels reflects the new staged ceiling too
    assert win._panel.preset().layout_defaults.node_r == pytest.approx(14.0)


def test_relayout_pushes_one_undo_entry_and_reapplies_the_template(win):
    from rna_draw.gui.model.geometry import principal_angle

    win._arrange_panel._template_buttons["horizontal"].click()
    depth = len(win._model._undo)
    win._arrange_panel.relayoutRequested.emit()
    assert len(win._model._undo) == depth + 1
    angle = principal_angle(win._model._x, win._model._y)
    assert angle is not None
    import math

    assert math.isclose(angle, 0.0, abs_tol=1e-5) or math.isclose(angle, math.pi, abs_tol=1e-5)


def test_selecting_updates_flip_capability_in_the_panel(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win, 8)  # interior: disabled
    assert win._arrange_panel.flip_btn.isEnabled() is False
    _select_helix(win, 0)  # terminal: enabled
    assert win._arrange_panel.flip_btn.isEnabled() is True


# -- arrow-key nudge shortcuts -------------------------------------------------


def test_arrow_key_nudges_only_in_arrange_mode_with_a_selection(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win)
    before_x, before_y = list(win._model._x), list(win._model._y)
    win._arrange_actions._on_shortcut_nudge("up")
    assert win._model._x != before_x or win._model._y != before_y


def test_arrow_key_nudge_is_a_noop_outside_arrange_mode(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    _select_helix(win)
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    depth = len(win._model._undo)
    win._arrange_actions._on_shortcut_nudge("up")
    assert len(win._model._undo) == depth


def test_arrow_key_nudge_is_a_noop_without_a_selection(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._model.deselect()
    depth = len(win._model._undo)
    win._arrange_actions._on_shortcut_nudge("up")
    assert len(win._model._undo) == depth


def test_arrow_shortcuts_do_not_auto_repeat():
    from PySide6 import QtGui

    _, win = build_app(ss=DEMO_SS)
    arrow_keys = {
        QtGui.QKeySequence(QtCore.Qt.Key.Key_Up),
        QtGui.QKeySequence(QtCore.Qt.Key.Key_Down),
        QtGui.QKeySequence(QtCore.Qt.Key.Key_Left),
        QtGui.QKeySequence(QtCore.Qt.Key.Key_Right),
    }
    found = [sc for sc in win.findChildren(QtGui.QShortcut) if sc.key() in arrow_keys]
    assert len(found) == 4, "expected the four arrow-key QShortcuts to be registered"
    assert all(sc.autoRepeat() is False for sc in found)
    win.close()
