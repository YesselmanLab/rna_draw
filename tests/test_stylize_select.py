"""Headless + Qt tests for Stylize's UNIFIED click-then-widen selection.

Stage 2 of the Stylize redesign (`.claude/plans/stylize-redesign-plan.md`):
Stylize deletes the "Click selects: Residue | Helix | Motif" combo. A plain
click now selects a RESIDUE (replacing the current selection); clicking the
SAME thing again WIDENS the scope (residue -> helix/loop -> all -> deselect);
a Shift-click ADDS to / REMOVES from a hand-picked set; a click on a pair
rung still selects that PAIR (unchanged); a drag on empty space now
box-selects. Arrange and Build are UNTOUCHED -- they keep `select_at` and the
`granularity` combo, gated OFF this whole path by `EditorOptions.unified_select`
(True for Stylize only; see `modes.MODE_META`).

Covers `gui.model.scope.ScopeMixin` (the scope/breadcrumb model, headless,
mirroring the mockup's `clickNt`/`addToSel`/`crumbs` JS exactly) plus the
REAL mouse-event gates that prove the view actually branches on
`unified_select` -- not just that the flag got copied onto `EditorOptions`
(a review mutation-proved that kind of test worthless, twice). All Qt runs
under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

from rna_draw.gui.model import DEMO_SS, EditorModel

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.modes import EditorMode  # noqa: E402

# Same fixture hairpin as `test_editor_pair_style.py`'s `win_stylize`: from
# outside in, pairs are (0,11)/(1,10)/(2,9)/(3,8); 4-7 is the hairpin loop.
_BOND_SS = "((((....))))"
_BOND_SEQ = "GAGGAAAAAUUC"

# A single interior loop (unpaired residues on BOTH sides of one child stem):
# outer pair (0,15), inner stem (4,11), loop closing=(1,14) has exactly one
# child and unpaired members 2/3/12/13 -- the "Interior loop" breadcrumb label.
_INTERIOR_SS = "((..((....))..))"

# nt 0 is unpaired in the EXTERIOR loop (closing_pair is None).
_EXTERIOR_SS = ".(...)."


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


@pytest.fixture
def win():
    _, w = build_app(ss=_BOND_SS, seq=_BOND_SEQ)
    # These tests contrast Arrange vs Stylize click behavior; the app now opens
    # on Build, so set Arrange explicitly. `win_stylize` overrides to Stylize.
    w._mode_controller.set_mode(EditorMode.ARRANGE)
    yield w
    w.close()


@pytest.fixture
def win_stylize(win):
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    return win


def _click(view, scene_pt: QtCore.QPointF, shift: bool = False) -> None:
    """A real press-then-release with no movement in between (a plain click)."""
    _mouse(view, "press", scene_pt, shift)
    _mouse(view, "release", scene_pt, shift)


def _mouse(view, kind: str, scene_pt: QtCore.QPointF, shift: bool = False) -> None:
    """Dispatch a synthetic mouse event whose position maps to `scene_pt`."""
    vpt = QtCore.QPointF(view.mapFromScene(scene_pt))
    type_ = {
        "press": QtCore.QEvent.Type.MouseButtonPress,
        "move": QtCore.QEvent.Type.MouseMove,
        "release": QtCore.QEvent.Type.MouseButtonRelease,
    }[kind]
    btn = QtCore.Qt.MouseButton.LeftButton if kind != "move" else QtCore.Qt.MouseButton.NoButton
    mods = (
        QtCore.Qt.KeyboardModifier.ShiftModifier if shift else QtCore.Qt.KeyboardModifier.NoModifier
    )
    ev = QtGui.QMouseEvent(type_, vpt, btn, QtCore.Qt.MouseButton.LeftButton, mods)
    getattr(view, f"mouse{kind.capitalize()}Event")(ev)


# -- (1) scope_path / breadcrumb (headless) ----------------------------------


def test_scope_path_for_paired_residue_offers_pair_and_helix_not_loop():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)  # a stem nt
    keys = [s.key for s in model.scope_path()]
    assert keys == ["residue", "pair", "helix", "all"]


def test_scope_path_for_unpaired_residue_offers_the_loop_not_a_pair():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(5)  # unpaired, in the 3-way junction
    keys = [s.key for s in model.scope_path()]
    assert keys == ["residue", "loop", "all"]
    loop_chip = next(s for s in model.scope_path() if s.key == "loop")
    assert loop_chip.label == "Junction"


def test_scope_path_labels_hairpin_vs_junction_vs_interior():
    demo = EditorModel.from_ss(DEMO_SS)
    demo.click_select(12)  # unpaired, inside a hairpin (0 child branches)
    assert next(s for s in demo.scope_path() if s.key == "loop").label == "Hairpin"

    demo2 = EditorModel.from_ss(DEMO_SS)
    demo2.click_select(5)  # unpaired, the 3-way junction (2 child branches)
    assert next(s for s in demo2.scope_path() if s.key == "loop").label == "Junction"

    interior = EditorModel.from_ss(_INTERIOR_SS)
    interior.click_select(2)  # unpaired, exactly one child branch
    assert next(s for s in interior.scope_path() if s.key == "loop").label == "Interior loop"

    exterior = EditorModel.from_ss(_EXTERIOR_SS)
    exterior.click_select(0)  # unpaired, no closing pair at all
    assert next(s for s in exterior.scope_path() if s.key == "loop").label == "Exterior"


def test_scope_path_is_empty_for_a_hand_picked_set():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(1, additive=True)
    model.click_select(3, additive=True)
    assert model.sel_kind == "range"
    assert model.scope_path() == []


# -- (2) the widen ladder + multi-select (headless) --------------------------


def test_second_click_on_a_paired_residue_widens_to_the_whole_helix():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)
    assert model.sel_kind == "residue"
    sel = model.click_select(8)
    assert sel.kind == "helix"
    assert set(sel.indices) == {7, 8, 9, 10, 15, 16, 17, 18}


def test_second_click_on_an_unpaired_residue_widens_to_its_loop():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(5)
    assert model.sel_kind == "residue"
    sel = model.click_select(5)
    assert sel.kind == "loop"
    assert 5 in sel.indices
    assert len(sel.indices) > 1


def test_third_click_widens_to_all_and_a_fourth_deselects():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(5)
    model.click_select(5)
    sel = model.click_select(5)
    assert sel.kind == "all"
    assert len(sel.indices) == len(model._pair_map)

    sel = model.click_select(5)
    assert sel is None
    assert model.sel_kind is None


def test_click_elsewhere_replaces_rather_than_widens():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)
    assert model.sel_indices == [8]
    sel = model.click_select(20)  # an unrelated nt, not part of {8}
    assert sel.kind == "residue"
    assert sel.indices == [20]


def test_shift_click_adds_then_removes_and_collapses_back_to_residue():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(1, additive=True)
    assert model.sel_kind == "residue" and model.sel_indices == [1]

    model.click_select(3, additive=True)
    assert model.sel_kind == "range" and model.sel_indices == [1, 3]
    assert model.sel_anchor is None  # a hand-picked set has no anchor

    model.click_select(1, additive=True)  # drop 1 back out -> collapses to residue 3
    assert model.sel_kind == "residue" and model.sel_indices == [3]

    model.click_select(3, additive=True)  # drop the last one -> deselect
    assert model.sel_kind is None and model.sel_indices == []


def test_click_select_out_of_range_deselects():
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)
    assert model.sel_kind == "residue"
    assert model.click_select(999) is None
    assert model.sel_kind is None


def test_select_scope_jumps_the_anchor_to_every_chip():
    """`select_scope` (the breadcrumb chip jump) resolves every scope key."""
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)  # anchor = 8, a paired nt

    sel = model.select_scope("helix")
    assert sel.kind == "helix" and set(sel.indices) == {7, 8, 9, 10, 15, 16, 17, 18}

    sel = model.select_scope("all")
    assert sel.kind == "all" and len(sel.indices) == len(model._pair_map)

    sel = model.select_scope("pair")
    assert sel.kind == "pair" and set(sel.indices) == {8, 17}

    sel = model.select_scope("residue")
    assert sel.kind == "residue" and sel.indices == [8]

    unpaired = EditorModel.from_ss(DEMO_SS)
    unpaired.click_select(5)  # anchor = 5, unpaired
    sel = unpaired.select_scope("loop")
    assert sel.kind == "loop" and 5 in sel.indices
    assert unpaired.select_scope("pair") is None  # no pair chip exists there
    assert unpaired.select_scope("bogus-key") is None


def test_select_scope_with_no_anchor_is_a_no_op():
    model = EditorModel.from_ss(DEMO_SS)
    assert model.sel_anchor is None
    assert model.select_scope("all") is None


def test_stylize_helix_scope_arms_no_rotation():
    """A Stylize `sel_kind == "helix"` must never be able to arm Arrange's rotate.

    `can_flip`/`reset_selection` (transform.py) both require `_pivot`/
    `_sel_start` alongside the kind; `_select_scope_helix` never sets either.
    """
    model = EditorModel.from_ss(DEMO_SS)
    model.click_select(8)
    model.click_select(8)  # widen residue -> helix
    assert model.sel_kind == "helix"
    assert model.selection is None
    assert model.pivot is None
    assert model.can_flip() is False


# -- (3) the empty-box deselect fix (Qt, no real mouse needed) ---------------


def test_empty_marquee_deselects_instead_of_selecting_an_empty_range(win_stylize):
    view, model = win_stylize._view, win_stylize._model
    nt_pos = view._scene.nt_positions()[0]
    _click(view, nt_pos)
    assert model.sel_kind == "residue"

    far_rect = QtCore.QRectF(nt_pos.x() + 9000, nt_pos.y() + 9000, 1, 1)
    view._finish_box(far_rect)
    assert model.sel_kind is None  # deselected, NOT a stale kind=="range" over {}
    assert model.sel_indices == []


# -- (4) the mode gates (real mouse; fail if the branch is deleted) ----------


def test_arrange_click_twice_never_widens(win):
    """`unified_select` gate A: Arrange's clicks NEVER widen (they re-resolve
    at the fixed granularity every time), and never drift to `"all"`."""
    assert win._mode_controller.current is EditorMode.ARRANGE
    view = win._view
    nt_pos = view._scene.nt_positions()[0]  # a paired nt
    _click(view, nt_pos)
    assert win._model.sel_kind == "helix"  # the default granularity's answer
    _click(view, nt_pos)
    assert win._model.sel_kind == "helix"
    assert win._model.sel_kind != "all"


def test_stylize_ignores_the_arrange_granularity_combo(win):
    """Gate B: Stylize's click resolves through `click_select`, NEVER `granularity`."""
    win._arrange_panel.gran_combo.setCurrentText("Motif")
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    assert win._view._options.granularity == "motif"  # still copied (Arrange owns it)

    view = win._view
    unpaired_pt = view._scene.nt_positions()[5]  # nt 5 is unpaired in _BOND_SS
    _click(view, unpaired_pt)
    assert win._model.sel_kind == "residue"  # NOT "motif"


def test_stylize_shift_click_adds_a_second_residue(win_stylize):
    """Gate C: a real Shift-click in Stylize ADDS, producing kind `"range"`."""
    view = win_stylize._view
    positions = view._scene.nt_positions()
    _click(view, positions[0])
    assert win_stylize._model.sel_kind == "residue"

    _click(view, positions[1], shift=True)
    assert win_stylize._model.sel_kind == "range"
    assert set(win_stylize._model.sel_indices) == {0, 1}


def test_stylize_click_never_arms_a_drag_or_rotate(win_stylize):
    """Gate D: a Stylize click only ever selects -- never a geometry gesture."""
    view = win_stylize._view
    nt_pos = view._scene.nt_positions()[0]  # a paired nt (would arm rotate in Arrange)
    _click(view, nt_pos)
    assert win_stylize._model.sel_kind == "residue"
    assert view._drag_residue is None
    assert view._rotating is False


def test_stylize_drag_on_empty_space_starts_a_marquee_and_box_selects(win_stylize):
    """Positive counterpart of `test_mode_shell.py`'s Build-only marquee gate.

    Stylize's `allow_box_select` flips True in Stage 2 (spec §2: "Drag on
    empty -> box select") -- this fails if that flag is reverted to False.
    """
    view = win_stylize._view
    positions = view._scene.nt_positions()
    xs = [p.x() for p in positions]
    ys = [p.y() for p in positions]
    top_left = QtCore.QPointF(min(xs) - 30, min(ys) - 30)
    bottom_right = QtCore.QPointF(max(xs) + 30, max(ys) + 30)

    _mouse(view, "press", top_left)
    _mouse(view, "move", bottom_right)
    assert view._sel_rect is not None  # fails if allow_box_select gate is deleted
    _mouse(view, "release", bottom_right)
    assert view._sel_rect is None  # committed
    assert win_stylize._model.sel_kind == "range"
    assert set(win_stylize._model.sel_indices) == set(range(len(positions)))
