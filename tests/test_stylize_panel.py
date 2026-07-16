"""Headless + Qt tests for Stage 3 of the Stylize redesign.

The contextual `SelectionCard` (verbs per selection kind), the scope
`ScopeBreadcrumb` (chip-click re-scoping), the shared `popover.clamp_near`
anchoring, and the 3-pinned/4-folded/Advanced menu shape. Mirrors
`.claude/mockups/stylize_redesign.html` -- that file is the interaction
truth this stage implements. All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.breadcrumb import ScopeBreadcrumb  # noqa: E402
from rna_draw.gui.desktop.collapsible import CollapsibleSection  # noqa: E402
from rna_draw.gui.desktop.color_by_section import ColorBySection  # noqa: E402
from rna_draw.gui.desktop.lw_picker import LwPickerPopover  # noqa: E402
from rna_draw.gui.desktop.modes import EditorMode  # noqa: E402
from rna_draw.gui.desktop.popover import clamp_near  # noqa: E402
from rna_draw.gui.desktop.render_row import RenderRow  # noqa: E402
from rna_draw.gui.desktop.style_gallery import StyleGallery  # noqa: E402
from rna_draw.gui.model import Scope  # noqa: E402

# Same fixture hairpin as `test_editor_pair_style.py`'s `win_stylize`: from
# outside in, pairs are (0,11)/(1,10)/(2,9)/(3,8); 4-7 is the hairpin loop.
_BOND_SS = "((((....))))"
_BOND_SEQ = "GAGGAAAAAUUC"


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


@pytest.fixture
def win():
    _, w = build_app(ss=_BOND_SS, seq=_BOND_SEQ)
    yield w
    w.close()


@pytest.fixture
def win_stylize(win):
    win._mode_controller.set_mode(EditorMode.STYLIZE)
    return win


# -- popover anchoring (`popover.clamp_near`, both consumers) ----------------


def test_clamp_near_keeps_a_big_popover_inside_a_small_viewport():
    size = QtCore.QSize(300, 300)
    anchor = QtCore.QRect(10, 10, 5, 5)
    viewport = QtCore.QRect(0, 0, 100, 80)
    pos = clamp_near(size, anchor, viewport)
    assert pos.x() >= 0
    assert pos.y() >= 0


def test_lw_picker_stays_inside_the_viewport():
    popover = LwPickerPopover()
    viewport = QtCore.QRect(0, 0, 260, 600)  # small, but bigger than the popover
    popover.place_top_right(viewport)
    geo = popover.geometry()
    assert geo.left() >= 0
    assert geo.top() >= 0
    assert geo.right() <= viewport.right()
    assert geo.bottom() <= viewport.bottom()


def test_lw_picker_anchors_next_to_the_selected_pair(win_stylize):
    model, view = win_stylize._model, win_stylize._view
    model.select_pair(0, 11)
    view.restyle()
    rect = view.selection_view_rect()
    assert rect is not None

    win_stylize._stylize.toggle_lw_picker()
    geo = win_stylize._stylize.lw_picker.geometry()
    viewport_rect = view.viewport().rect()
    assert geo.left() >= viewport_rect.left() - geo.width()
    # anchored near the pair's own bbox, not pinned to the far corner
    assert abs(geo.center().x() - rect.center().x()) < viewport_rect.width()


# -- the card's verbs per selection kind --------------------------------------


def test_card_empty_state_when_nothing_selected(win_stylize):
    win_stylize._model.deselect()
    win_stylize._stylize.refresh()
    card = win_stylize._stylize.card
    assert card._empty_lbl.isHidden() is False
    for widget in (
        card._residue_widget,
        card._pair_widget,
        card._helix_widget,
        card._loop_all_widget,
        card._range_widget,
    ):
        assert widget.isHidden() is True


def test_card_shows_symbol_picker_for_a_pair_and_not_for_a_loop(win_stylize):
    model = win_stylize._model
    model.select_pair(0, 11)
    win_stylize._stylize.refresh()
    card = win_stylize._stylize.card
    assert card._pair_widget.isHidden() is False
    assert card.pair_picker.parent() is card._pair_mount

    model.click_select(5)  # unpaired residue (replace)
    model.click_select(5)  # click again -> widen to its loop scope
    assert model.sel_kind == "loop"
    win_stylize._stylize.refresh()
    assert card._pair_widget.isHidden() is True
    assert card._loop_all_widget.isHidden() is False


def test_card_shows_symbol_picker_for_a_helix_too(win_stylize):
    model = win_stylize._model
    model.click_select(0)
    model.click_select(0)  # widen residue -> the whole helix
    assert model.sel_kind == "helix"
    win_stylize._stylize.refresh()
    card = win_stylize._stylize.card
    assert card._helix_widget.isHidden() is False
    assert card.pair_picker.parent() is card._helix_mount


def test_card_shows_only_common_verbs_for_a_hand_picked_range(win_stylize):
    model = win_stylize._model
    model.click_select(0, additive=True)
    model.click_select(3, additive=True)
    assert model.sel_kind == "range"
    win_stylize._stylize.refresh()
    card = win_stylize._stylize.card
    assert card._range_widget.isHidden() is False
    for widget in (
        card._residue_widget,
        card._pair_widget,
        card._helix_widget,
        card._loop_all_widget,
    ):
        assert widget.isHidden() is True
    assert card.breadcrumb.isHidden() is True  # a hand-picked set has no scope path


# -- the breadcrumb ------------------------------------------------------------


def test_breadcrumb_hidden_when_path_empty():
    crumb = ScopeBreadcrumb()
    assert crumb.isHidden() is True
    crumb.set_path([Scope("residue", "Residue 1", True)])
    assert crumb.isHidden() is False
    crumb.set_path([])
    assert crumb.isHidden() is True


def test_breadcrumb_chip_click_jumps_scope(win_stylize):
    model = win_stylize._model
    model.click_select(0)  # a paired residue anchor
    win_stylize._stylize.refresh()
    card = win_stylize._stylize.card
    chips = card.breadcrumb.findChildren(QtWidgets.QPushButton)
    all_chip = next(c for c in chips if c.text() == "All")
    all_chip.click()
    assert model.sel_kind == "all"


def test_breadcrumb_offers_only_scopes_that_exist_at_the_anchor(win_stylize):
    model = win_stylize._model
    model.click_select(5)  # unpaired -> no Pair/Helix chip, only a loop one
    win_stylize._stylize.refresh()
    chips = win_stylize._stylize.card.breadcrumb.findChildren(QtWidgets.QPushButton)
    labels = {c.text() for c in chips}
    assert "Pair" not in labels
    assert "Helix" not in labels
    assert "All" in labels


# -- StylizeActions: undo shape + pair quick-pick ------------------------------


def test_card_color_is_one_undo_step(win_stylize):
    model = win_stylize._model
    model.click_select(0)
    assert model.can_undo() is False
    win_stylize._stylize.card.colorRequested.emit("#123456")
    assert model.can_undo() is True
    assert len(model._undo) == 1


def test_pair_quick_pick_auto_clears_the_per_pair_override(win_stylize):
    model = win_stylize._model
    model.select_pair(0, 11)
    model.set_pair_symbol(0, 11, "wh_cis")
    assert model.pair_symbols == {(0, 11): "wh_cis"}
    win_stylize._stylize.card.pairSymbolRequested.emit("auto")
    assert model.pair_symbols == {}


# -- the menu: 3 pinned + 4 folded + Advanced ---------------------------------


def test_panel_has_three_pinned_blocks_and_folded_sections(win):
    panel = win._panel
    assert isinstance(panel._gallery, StyleGallery)
    assert isinstance(panel._color_by_section, ColorBySection)
    # The four element folds (Circles/Letters/Backbone/Pairing) + the
    # Numbering & canvas / Annotation / Export utility folds -- the Stylize
    # redesign Pass 2 shape (`.claude/mockups/stylize_styles.html`).
    for title in (
        "Circles",
        "Letters",
        "Backbone",
        "Pairing",
        "Numbering & canvas",
        "Annotation",
        "Export",
    ):
        assert isinstance(panel.section(title), CollapsibleSection)
        assert panel.section(title).is_expanded() is False  # every one folded


def test_data_loader_is_hidden_until_color_by_data(win):
    section = win._panel._color_by_section
    assert section.data_overlay.isHidden() is True
    section._buttons["Data"].click()
    assert section.data_overlay.isHidden() is False
    section._buttons["Base"].click()
    assert section.data_overlay.isHidden() is True


def _pair_style_segment(panel):
    """The `_segmented` control whose buttons write `pair_style` (Line/classic)."""
    for read_fn, buttons, group in panel._segments:
        if set(buttons) == {"line", "classic"}:
            return buttons, group
    raise AssertionError("pair_style segment not found")


def test_pair_style_segment_shows_line_checked_for_style_4(win):
    win._panel._apply_named_preset("Style 4")  # pair_style == "line"
    buttons, _ = _pair_style_segment(win._panel)
    assert buttons["line"].isChecked() is True
    assert buttons["classic"].isChecked() is False


def test_pair_style_segment_unchecks_all_when_value_matches_none(win):
    # Reset -> pair_style "auto", which matches NEITHER segment button; an
    # exclusive QButtonGroup would leave "line" stuck checked (the reviewer's
    # bug). _sync_segments must honestly show none-checked.
    win._panel._apply_named_preset("Style 4")  # check "line" first
    win._panel.reset()
    buttons, _ = _pair_style_segment(win._panel)
    assert all(not btn.isChecked() for btn in buttons.values())


# -- the Render row: 4 element-visibility toggles, moved OUT of the folds ----


def test_render_row_sits_under_color_by_with_stable_button_names(win):
    """The `RenderRow` is a real widget directly under Color by, and the
    four tiles keep the SAME attribute names the old fold checkboxes used
    (`_sync_toggles`/`test_editor_sliders.py` drive them unchanged)."""
    panel = win._panel
    assert isinstance(panel._render_row, RenderRow)
    index = panel._form.indexOf(panel._render_row)
    assert index == panel._form.indexOf(panel._color_by_section) + 1
    for attr in ("_show_spheres_cb", "_show_letters_cb", "_show_pairs_cb", "_show_backbone_cb"):
        btn = getattr(panel, attr)
        assert btn.isCheckable() is True


def test_render_row_tiles_drive_their_view_keys(win):
    panel, model = win._panel, win._model
    for attr, key in (
        ("_show_spheres_cb", "show_spheres"),
        ("_show_pairs_cb", "show_pairs"),
        ("_show_backbone_cb", "show_backbone"),
    ):
        getattr(panel, attr).setChecked(False)
        assert model.scene()["style"][key] is False
        getattr(panel, attr).setChecked(True)
        assert model.scene()["style"][key] is True


def test_render_row_letters_tile_drives_render_in_letters(win):
    panel = win._panel
    panel._show_letters_cb.setChecked(True)
    assert panel.preset().layout_defaults.render_in_letters is True
    panel._show_letters_cb.setChecked(False)
    assert panel.preset().layout_defaults.render_in_letters is False


def test_element_folds_no_longer_have_show_rows(win):
    """The four element folds are styling-only now -- no "Show X" checkbox
    lives inside them (moved to the Render row)."""
    for title in ("Circles", "Letters", "Backbone", "Pairing"):
        section = win._panel.section(title)
        checkboxes = section.findChildren(QtWidgets.QCheckBox)
        labels = {cb.text() for cb in checkboxes}
        assert not any(label.startswith("Show ") for label in labels)


def test_no_selection_styling_section_exists(win):
    assert win._panel.section("Selection styling") is None


def test_selection_styling_module_is_deleted():
    with pytest.raises(ModuleNotFoundError):
        __import__("rna_draw.gui.desktop.selection_styling")
