"""Headless tests for the three-mode editor SHELL (Stylize / Arrange / Build).

Covers the mode-state model (`modes.py`), the `ModeSwitch` widget, the single
left dock's `QStackedWidget` page-swap + interaction-spec gating driven by
`MainWindow._apply_mode`, and the D3 flow: a selection made in Arrange
SURVIVES a switch to Stylize (no clearing on mode change), and Stylize allows
click-to-select for styling WITHOUT arming a geometry drag. All run under
``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.mode_switch import ModeSwitch  # noqa: E402
from rna_draw.gui.desktop.modes import (  # noqa: E402
    MODE_META,
    MODE_ORDER,
    EditorMode,
    ModeController,
    soft_rgba,
)
from rna_draw.gui.model import DEMO_SS  # noqa: E402


@pytest.fixture(autouse=True)
def _ensure_app():
    """A `QApplication` must exist before any bare `QWidget` (e.g. `ModeSwitch`)
    is constructed -- other tests in this file build one via `build_app`, but
    the ones below construct widgets directly.
    """
    if QtWidgets.QApplication.instance() is None:
        QtWidgets.QApplication([])
    yield


# -- (1) mode-state model ----------------------------------------------------


def test_mode_meta_has_all_three_with_accents_and_flags():
    assert set(MODE_META) == {EditorMode.STYLIZE, EditorMode.ARRANGE, EditorMode.BUILD}
    assert MODE_META[EditorMode.STYLIZE].accent == "#3aa0ff"
    assert MODE_META[EditorMode.ARRANGE].accent == "#2bd4c2"
    assert MODE_META[EditorMode.BUILD].accent == "#f0a94c"
    # Arrange is the only mode with every gesture live at once (D4).
    arrange = MODE_META[EditorMode.ARRANGE]
    assert (arrange.allow_rotate, arrange.allow_box_select, arrange.allow_residue_drag) == (
        True,
        True,
        True,
    )
    assert MODE_ORDER == (EditorMode.BUILD, EditorMode.ARRANGE, EditorMode.STYLIZE)


def test_controller_defaults_to_build_and_set_mode_emits_once():
    controller = ModeController()
    assert controller.current is EditorMode.BUILD  # opens on Build (build first)

    seen = []
    controller.modeChanged.connect(seen.append)
    controller.set_mode(EditorMode.BUILD)  # no-op: already current
    assert seen == []
    controller.set_mode(EditorMode.STYLIZE)
    assert seen == [EditorMode.STYLIZE]
    assert controller.current is EditorMode.STYLIZE


def test_soft_rgba_formats_translucent_color():
    assert soft_rgba("#2bd4c2", 0.5) == "rgba(43, 212, 194, 0.5)"


# -- (2) ModeSwitch widget ----------------------------------------------------


def test_mode_switch_three_exclusive_buttons():
    switch = ModeSwitch()
    assert set(switch._buttons) == {EditorMode.STYLIZE, EditorMode.ARRANGE, EditorMode.BUILD}
    assert switch._group.exclusive() is True
    assert switch._buttons[EditorMode.BUILD].isChecked() is True  # default


def test_mode_switch_click_emits_mode_selected():
    switch = ModeSwitch()
    seen = []
    switch.modeSelected.connect(seen.append)
    switch._buttons[EditorMode.BUILD].click()
    assert seen == [EditorMode.BUILD]


def test_mode_switch_set_mode_syncs_without_emitting():
    switch = ModeSwitch()
    seen = []
    switch.modeSelected.connect(seen.append)
    switch.set_mode(EditorMode.STYLIZE)
    assert seen == []  # programmatic sync never emits
    assert switch._buttons[EditorMode.STYLIZE].isChecked() is True


def test_mode_switch_apply_theme_dark_and_light_no_raise():
    switch = ModeSwitch()
    switch.apply_theme("dark")
    switch.apply_theme("light")
    switch.apply_theme("dark")


# -- (3) MainWindow: stack swap + interaction-spec gating --------------------


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


def test_switching_mode_swaps_stack_page(win):
    for mode in MODE_ORDER:
        win._mode_controller.set_mode(mode)
        assert win._stack.currentIndex() == MODE_ORDER.index(mode)
        assert win._stack.currentWidget() is win._stack.widget(MODE_ORDER.index(mode))


def test_switching_mode_pushes_interaction_flags_to_view(win):
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    opts = win._view._options
    # allow_box_select is True in Stylize now (unified selection's "drag on
    # empty space -> box select"; see test_stylize_select.py's Gate B).
    assert (opts.allow_rotate, opts.allow_box_select, opts.allow_residue_drag) == (
        False,
        True,
        False,
    )
    assert opts.select_for_style_only is True
    assert opts.unified_select is True

    win._mode_controller.set_mode(EditorMode.ARRANGE)
    opts = win._view._options
    assert (opts.allow_rotate, opts.allow_box_select, opts.allow_residue_drag) == (
        True,
        True,
        True,
    )
    assert opts.select_for_style_only is False


def test_switching_mode_syncs_switch_and_stays_single_dock(win):
    win._mode_controller.set_mode(EditorMode.BUILD)
    assert win._mode_switch._buttons[EditorMode.BUILD].isChecked() is True
    docks = win.findChildren(QtWidgets.QDockWidget)
    assert len(docks) == 1  # QStackedWidget lives INSIDE the one dock


def test_active_segment_carries_its_mode_accent(win):
    win._mode_controller.set_mode(EditorMode.BUILD)
    style = win._mode_switch._buttons[EditorMode.BUILD].styleSheet()
    assert MODE_META[EditorMode.BUILD].accent in style


# -- (4) D3: selection survives a mode switch; Stylize is select-for-style ---


def test_selection_survives_switch_from_arrange_to_stylize(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._view._select_at(8)
    assert win._model.sel_kind == "helix"

    win._mode_controller.set_mode(EditorMode.STYLIZE)
    assert win._model.sel_kind == "helix"  # NOT cleared by the mode switch
    assert win._model.sel_indices == list(range(8, 18))


def test_stylize_selection_styling_widgets_refresh_on_mode_show(win):
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._view._select_at(8)
    assert win._model.sel_kind == "helix"

    win._stylize.card._title.setText("stale")  # simulate a stale title from before
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    assert "helix" in win._stylize.card._title.text().lower()
    assert win._stylize.card._helix_widget.isHidden() is False


# -- the persistent hint must match what the mode actually allows -----------


def test_hint_follows_the_mode(win):
    """Each mode's status-bar hint + tint come from its own ModeMeta."""
    for mode in (EditorMode.STYLIZE, EditorMode.ARRANGE, EditorMode.BUILD):
        win._mode_controller.set_mode(mode)
        meta = MODE_META[mode]
        assert win._hint_label.text() == meta.hint
        assert meta.accent in win._hint_label.styleSheet()


def test_hint_never_advertises_a_gesture_the_mode_forbids(win):
    """A mode that can't rotate must not tell the user to 'drag ... to rotate'.

    This is the bug the mode shell shipped with: one hardcoded hint ("drag it to
    rotate about its junction") was shown in every mode, including Stylize, whose
    clicks are select-for-style only.
    """
    for mode in (EditorMode.STYLIZE, EditorMode.ARRANGE, EditorMode.BUILD):
        meta = MODE_META[mode]
        if not meta.allow_rotate:
            assert "rotate" not in meta.hint.lower(), f"{meta.key} forbids rotate"


# -- the gates must be HONORED, not merely plumbed ---------------------------
#
# A review mutation-proved the original suite hollow: deleting `allow_rotate`,
# `allow_box_select`, or `allow_residue_drag` from `scene_view` left every GUI
# test green, because the tests only asserted that `_apply_mode` COPIES the flags
# onto EditorOptions -- never that the canvas OBEYS them. (Those modules were at
# 100% line coverage the whole time: coverage sees lines executed, not assertions
# missing.) These tests drive REAL mouse events and assert on GEOMETRY, so each
# one fails if its gate is removed.


def _mouse(view, kind, scene_pt):
    """Dispatch a synthetic mouse event whose position maps to `scene_pt`."""
    from PySide6 import QtGui

    vpt = QtCore.QPointF(view.mapFromScene(scene_pt))
    type_ = {
        "press": QtCore.QEvent.Type.MouseButtonPress,
        "move": QtCore.QEvent.Type.MouseMove,
        "release": QtCore.QEvent.Type.MouseButtonRelease,
    }[kind]
    btn = QtCore.Qt.MouseButton.LeftButton if kind != "move" else QtCore.Qt.MouseButton.NoButton
    ev = QtGui.QMouseEvent(
        type_, vpt, btn, QtCore.Qt.MouseButton.LeftButton, QtCore.Qt.KeyboardModifier.NoModifier
    )
    getattr(view, f"mouse{kind.capitalize()}Event")(ev)


def _nt_pt(view, idx):
    return view._scene.nt_positions()[idx]


def _drag(view, from_idx, dx=60.0, dy=60.0):
    """Press on nucleotide `from_idx`, drag by (dx, dy), release."""
    start = _nt_pt(view, from_idx)
    _mouse(view, "press", start)
    _mouse(view, "move", QtCore.QPointF(start.x() + dx, start.y() + dy))
    _mouse(view, "release", QtCore.QPointF(start.x() + dx, start.y() + dy))


def test_stylize_drag_on_helix_cannot_rotate(win):
    """allow_rotate=False: a real press+drag in Stylize must not move geometry."""
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._view._select_at(8)  # a helix is selected (pivot armed)
    win._mode_controller.set_mode(EditorMode.STYLIZE)

    before_x = list(win._model._x)
    before_y = list(win._model._y)
    _drag(win._view, 8)
    assert win._view._rotating is False
    assert list(win._model._x) == before_x  # fails if allow_rotate gate is deleted
    assert list(win._model._y) == before_y


def test_build_drag_on_empty_space_cannot_marquee(win):
    """allow_box_select=False: an empty-space drag in Build starts no marquee.

    MOVED here from Stylize (Stage 2 of the redesign turns Stylize's
    `allow_box_select` True -- "drag on empty -> box select" is now part of
    its unified selection; see `test_stylize_select.py`'s Gate B for the
    Stylize-POSITIVE counterpart). Build is still gated False, so the
    mutation-proved gate stays honestly tested here instead of just vanishing.
    """
    win._mode_controller.set_mode(EditorMode.BUILD)
    view = win._view
    far = QtCore.QPointF(_nt_pt(view, 0).x() + 4000, _nt_pt(view, 0).y() + 4000)
    _mouse(view, "press", far)
    _mouse(view, "move", QtCore.QPointF(far.x() + 80, far.y() + 80))
    assert view._sel_rect is None  # fails if allow_box_select gate is deleted
    _mouse(view, "release", QtCore.QPointF(far.x() + 80, far.y() + 80))


def test_build_drag_on_residue_cannot_move_it(win):
    """allow_residue_drag=False: Build is the ONLY mode where that flag is the
    sole guard (select_for_style_only is False there), and it was untested."""
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._arrange_panel.gran_combo.setCurrentText("Residue")
    win._mode_controller.set_mode(EditorMode.BUILD)

    before_x = list(win._model._x)
    before_y = list(win._model._y)
    _drag(win._view, 8)
    assert win._view._drag_residue is None  # fails if the gate is deleted
    assert list(win._model._x) == before_x
    assert list(win._model._y) == before_y


def test_arrange_drag_on_helix_DOES_rotate(win):
    """Positive control: the same gesture in Arrange must actually move geometry.

    Without this, the three tests above would also pass on a canvas that simply
    never moves anything.
    """
    win._mode_controller.set_mode(EditorMode.ARRANGE)
    win._arrange_panel.gran_combo.setCurrentText("Helix")
    win._view._select_at(8)
    before_x = list(win._model._x)
    _drag(win._view, 8)
    assert list(win._model._x) != before_x
