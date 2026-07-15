"""Headless tests for the overhauled desktop editor UI.

Covers the UI-only changes: the single LEFT dock swapping THREE mode pages
(Stylize/Arrange/Build) via a `QStackedWidget` (no right Options dock), the
folding behavior, the Structure & Sequence inputs (now on Build) applied via
Draw, the pre-filled demo sequence (letters on launch), VARNA-style residue
numbering (now on Stylize), and that the render-type combo carries its full
item text (the cutoff fix). All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.collapsible import CollapsibleSection  # noqa: E402
from rna_draw.gui.model import DEMO_SEQ, DEMO_SS, EditorModel  # noqa: E402

# title -> the window attribute holding the panel it now lives on, post-shell.
# Stylize redesign Pass 2 (`.claude/mockups/stylize_styles.html`): the Style
# gallery and "Color by" are pinned blocks (not sections); the four element
# folds (Circles/Letters/Backbone/Pairing) replace the old Nucleotides/Base
# pairs/Pseudoknots/Backbone & numbering/Canvas accordions, and "Advanced"
# (the preset combo) is gone -- presets are now the gallery. "Selection
# styling" became the contextual `SelectionCard` (see tests/test_stylize_panel.py).
_SECTION_PANELS = {
    "Circles": "_stylize_panel",
    "Letters": "_stylize_panel",
    "Backbone": "_stylize_panel",
    "Pairing": "_stylize_panel",
    "Numbering & canvas": "_stylize_panel",
    "Annotation": "_stylize_panel",
    "Export": "_stylize_panel",
    "Selection scope": "_arrange_panel",
    "Editing": "_arrange_panel",
    "Versions": "_arrange_panel",
    "Structure & Sequence": "_build_panel",
}


def _section(win, title: str):
    panel = getattr(win, _SECTION_PANELS[title])
    return panel.section(title)


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


# -- (1) one left dock, no right Options dock -------------------------------


def test_single_left_dock_no_right_options_dock(win):
    # exactly one dock widget, docked LEFT
    from PySide6 import QtCore, QtWidgets

    docks = win.findChildren(QtWidgets.QDockWidget)
    assert len(docks) == 1
    assert win.dockWidgetArea(win._dock) == QtCore.Qt.DockWidgetArea.LeftDockWidgetArea
    # the old right Options dock is gone
    assert not hasattr(win, "_options_dock")


def test_all_sections_present(win):
    for title in _SECTION_PANELS:
        sec = _section(win, title)
        assert isinstance(sec, CollapsibleSection), f"missing section {title!r}"


def test_default_fold_state(win):
    # Structure & Sequence (Build) and Selection scope (Arrange) open by
    # default; every Stylize section now starts FOLDED -- the pinned blocks
    # (Selection card / Render / Color by) are not `CollapsibleSection`s.
    open_by_default = (
        "Structure & Sequence",
        "Selection scope",
    )
    for title in open_by_default:
        assert _section(win, title).is_expanded() is True
    for title in set(_SECTION_PANELS) - set(open_by_default):
        assert _section(win, title).is_expanded() is False


# -- (2) folding hides/shows content ----------------------------------------


def test_collapsible_toggles_content_visibility(win):
    sec = win._stylize_panel.section("Circles")
    content = sec.content_widget()
    sec.set_expanded(True)
    assert sec.is_expanded() is True
    assert content.isHidden() is False
    sec.set_expanded(False)
    assert sec.is_expanded() is False
    assert content.isHidden() is True  # content explicitly hidden when folded
    sec.set_expanded(True)
    assert content.isHidden() is False


def test_multiple_sections_open_at_once(win):
    win._stylize_panel.section("Pairing").set_expanded(True)
    win._stylize_panel.section("Circles").set_expanded(True)
    assert win._stylize_panel.section("Circles").is_expanded() is True
    assert win._stylize_panel.section("Pairing").is_expanded() is True


# -- (2b) structure + sequence moved out of the toolbar, applied via Draw ----


def test_structure_and_sequence_apply_via_draw(win):
    ss = "((((....))))"
    seq = "GGGGAAAACCCC"
    win._ss_edit.setText(ss)
    win._seq_edit.setText(seq)
    win._draw_from_edit()
    scene = win._model.scene()
    assert len(scene["nucleotides"]) == len(ss)
    labels = "".join(nt["label"] for nt in scene["nucleotides"])
    assert labels == seq


def test_returnpressed_triggers_draw(win):
    win._ss_edit.setText("(((...)))")
    win._seq_edit.setText("GGGAAACCC")
    win._ss_edit.returnPressed.emit()
    assert len(win._model.scene()["nucleotides"]) == 9


def test_structure_fields_not_in_toolbar(win):
    from PySide6 import QtWidgets

    bars = win.findChildren(QtWidgets.QToolBar)
    toolbar_edits = []
    for bar in bars:
        toolbar_edits.extend(bar.findChildren(QtWidgets.QLineEdit))
    assert toolbar_edits == []  # ss/seq line edits left the toolbar


# -- (4) demo starts with a sequence (letters on launch) --------------------


def test_demo_starts_with_sequence(win):
    # the Sequence field is pre-filled and the disks carry the demo letters
    assert win._seq_edit.text() == DEMO_SEQ
    labels = "".join(nt["label"] for nt in win._model.scene()["nucleotides"])
    assert labels == DEMO_SEQ
    assert win._model.scene()["style"]["show_letters"] is True


# -- (3) the "Color by" segmented control replaces the render-type combo ----


def test_color_by_has_four_segments(win):
    labels = set(win._panel._color_by_section._buttons)
    assert labels == {"None", "Base", "Paired", "Data"}
    # the dock is wide enough that the segmented control never clips
    assert win._dock.minimumWidth() >= 280


# -- (5) residue numbering --------------------------------------------------


def test_numbering_toggle_adds_numbers_at_expected_indices(win):
    win._numbers_cb.setChecked(True)
    win._number_interval_sp.setValue(10)
    scene = win._model.scene()
    assert "numbers" in scene
    nums = scene["numbers"]
    idxs = sorted(n["index"] for n in nums)
    n = len(DEMO_SS)  # 41
    expected = sorted({0, n - 1} | {i for i in range(n) if (i + 1) % 10 == 0})
    assert idxs == expected  # 1, 10, 20, 30, 40, and the last (41)
    texts = {n["index"]: n["text"] for n in nums}
    assert texts[0] == "1"
    assert texts[9] == "10"
    assert texts[n - 1] == str(n)


def test_numbering_off_emits_no_numbers(win):
    win._numbers_cb.setChecked(False)
    scene = win._model.scene()
    assert scene.get("numbers", []) == []


def test_numbering_interval_changes_count():
    model = EditorModel.from_ss(DEMO_SS)
    model.set_numbering(True, 5)
    every5 = {nn["index"] for nn in model.scene()["numbers"]}
    model.set_numbering(True, 10)
    every10 = {nn["index"] for nn in model.scene()["numbers"]}
    assert every10 < every5  # a wider interval -> fewer numbers


def test_numbers_absent_from_jupyter_style_payload():
    # a plain model (numbering off) never adds the optional numbers key
    model = EditorModel.from_ss(DEMO_SS)
    assert "numbers" not in model.scene()
