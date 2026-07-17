"""`StylizeActions`: wires the `SelectionCard` + LW picker to `EditorModel` and
the view (the `ArrangeActions` twin for Stylize).

Every Stylize-only handler that used to live directly on `MainWindow`
(recolor/highlight/clear, the per-pair quick picks, the LW popover wiring,
the breadcrumb's scope jump) lives here instead, sharing one push_undo ->
mutate -> restyle -> re-sync shape (`_mutate`) -- one undo entry per gesture.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable

from rna_draw.gui.model import PAIR_SYMBOLS, PairSymbol
from rna_draw.gui.model.style import resolved_view

from .lw_picker import LwPickerPopover
from .selection_card import SelectionCard

if TYPE_CHECKING:
    from rna_draw.gui.model import EditorModel, Selection

    from .main_window import MainWindow
    from .scene_view import RnaGraphicsView
    from .style_panel import StylePanel


def _label_for(kind: str | None, indices: list[int]) -> str:
    """A short human-readable label for the card's title (e.g. ``"Residue 20"``)."""
    n = len(indices)
    if n == 0 or kind is None:
        return ""
    if kind == "helix":
        lo, hi = min(indices) + 1, max(indices) + 1
        return f"Helix {lo}–{hi} · {n} nt"
    if kind == "residue" and n == 1:
        return f"Residue {indices[0] + 1}"
    if kind == "pair" and n == 2:
        lo, hi = min(indices) + 1, max(indices) + 1
        return f"Pair {lo}·{hi}"
    if kind == "loop":
        return f"Loop · {n} nt"
    if kind == "all":
        return f"Whole structure · {n} nt"
    return f"{n} residues"


class StylizeActions:
    """Owns the `SelectionCard` and the `LwPickerPopover`.

    `refresh()` is the single entry point that keeps both in sync with
    the model; every mutation goes through `_mutate` (one undo entry each).
    """

    def __init__(self, window: MainWindow, panel: StylePanel, view: RnaGraphicsView) -> None:
        self._window = window
        self._panel = panel
        self._view = view
        self.card = SelectionCard()
        panel.set_selection_card(self.card)
        self.lw_picker = LwPickerPopover(view.viewport())
        self._wire_card()
        self._wire_lw_picker()
        # The Annotation fold's moved `PairStyleSection` "LW…" button (panel's
        # `lwRequested`) opens the SAME popover as the card's -- one popover,
        # two launch points.
        panel.lwRequested.connect(self.toggle_lw_picker)
        # -- Layout fold's live "Residue spacing" slider (geometry, not a view
        # key -- see `style_groups.StyleGroupsMixin._build_layout_group`).
        # `_spacing_prev` anchors the INCREMENTAL ratio between consecutive
        # `valueChanged` ticks; `_spacing_active` coalesces a whole mouse drag
        # into ONE undo entry (armed on press, cleared on release); `_spacing_syncing`
        # marks a PROGRAMMATIC reset (`reset_spacing_slider`) so it re-anchors
        # `_spacing_prev` without ever calling `scale_spacing`.
        self._spacing_prev = 100
        self._spacing_active = False
        self._spacing_syncing = False
        panel._spacing_slider.sliderPressed.connect(self._spacing_begin)
        panel._spacing_slider.valueChanged.connect(self._spacing_changed)
        panel._spacing_slider.sliderReleased.connect(self._spacing_end)

    def _model(self) -> EditorModel | None:
        return self._window._model

    def _mutate(self, fn: Callable[[EditorModel], None]) -> None:
        """One undo entry: `push_undo` -> `fn(model)` -> restyle -> re-sync."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        fn(model)
        self._view.restyle()
        self._window._sync_edit_actions()

    # -- wiring -----------------------------------------------------------

    def _wire_card(self) -> None:
        card = self.card
        card.colorRequested.connect(self.apply_color)
        card.highlightRequested.connect(self.apply_highlight)
        card.clearColorRequested.connect(self.clear_color)
        card.clearHighlightsRequested.connect(self.clear_highlights)
        card.pairSymbolRequested.connect(self.on_pair_symbol)
        card.lwRequested.connect(self.toggle_lw_picker)
        card.scopeChosen.connect(self.on_scope_chosen)

    def _wire_lw_picker(self) -> None:
        picker = self.lw_picker
        picker.symbolChosen.connect(self.on_lw_symbol)
        picker.clearRequested.connect(self.on_lw_clear)
        picker.closed.connect(picker.hide)
        self._view.pairSelected.connect(self._on_pair_selected)
        self._view.horizontalScrollBar().valueChanged.connect(self.reposition_lw_picker)
        self._view.verticalScrollBar().valueChanged.connect(self.reposition_lw_picker)

    # -- refresh (card + LW picker, from the live selection) ---------------

    def refresh(self) -> None:
        """Sync the SelectionCard and the LW picker to `_model()`.

        There is no longer a floating popover: the contextual card on the left
        supersedes it, and duplicating the same verbs in two places (one of
        which occluded the drawing) was redundant.
        """
        model = self._model()
        if model is None:
            self.card.refresh(None, 0, "", [])
            return
        indices = model.sel_indices
        kind = model.sel_kind
        self.card.refresh(kind, len(indices), _label_for(kind, indices), model.scope_path())
        self.sync_lw_picker()

    # -- residue/loop/all/range styling verbs ------------------------------

    def apply_color(self, hex_color: str) -> None:
        """Recolor the selection (push_undo + model + restyle). Undoable, visual."""
        self._mutate(lambda m: m.apply_color_to_selection(hex_color))

    def apply_highlight(self, hex_color: str) -> None:
        """Add a highlight halo over the selection (push_undo + model + restyle)."""
        self._mutate(lambda m: m.highlight_selection(hex_color))

    def clear_color(self) -> None:
        """Drop the selection's color override (revert to the scheme fill)."""
        self._mutate(lambda m: m.clear_color_on_selection())

    def clear_highlights(self) -> None:
        """Remove every highlight halo (visual)."""
        self._mutate(lambda m: m.clear_highlights())

    # -- per-pair quick picks (card's "pair"/"helix" symbol picker) --------

    def on_pair_symbol(self, key: str) -> None:
        """A quick pick (``"large" | "auto" | "circle"``) on the card's picker.

        No new model API: ``"auto"`` clears every pair's override (reverting
        to the document-default resolution); anything else is a per-pair
        override via `set_pair_symbol_on_selection`.
        """
        self._mutate(lambda m: self._apply_pair_symbol(m, key))
        self.refresh()

    @staticmethod
    def _apply_pair_symbol(model: EditorModel, key: str) -> None:
        if key == "auto":
            for lo, hi in model.pairs_in_selection():
                model.clear_pair_symbol(lo, hi)
        else:
            model.set_pair_symbol_on_selection(key)

    # -- breadcrumb ---------------------------------------------------------

    def on_scope_chosen(self, key: str) -> None:
        """A breadcrumb chip was clicked: jump the anchor to scope `key`."""
        model = self._model()
        if model is None:
            return
        sel: Selection | None = model.select_scope(key)
        self._view.restyle()
        indices = sel.indices if sel is not None else []
        self._window._on_selection((indices[0], indices[-1]) if indices else None)

    # -- the full Leontis-Westhof popover -----------------------------------

    def toggle_lw_picker(self) -> None:
        """ "LW…" clicked: show (positioned + synced) or hide the popover."""
        if self.lw_picker.isVisible():
            self.lw_picker.hide()
            return
        self.sync_lw_picker()
        self._place_lw_picker()
        self.lw_picker.show()
        self.lw_picker.raise_()

    def _place_lw_picker(self) -> None:
        viewport_rect = self._view.viewport().rect()
        rect = self._view.selection_view_rect()
        if rect is not None:
            self.lw_picker.place_near(rect, viewport_rect)
        else:
            self.lw_picker.place_top_right(viewport_rect)

    def reposition_lw_picker(self) -> None:
        """Re-anchor the popover as the canvas pans/zooms (while visible)."""
        if not self.lw_picker.isVisible():
            return
        self._place_lw_picker()

    def _on_pair_selected(self, _pair: object) -> None:
        """A pair was (de)selected on the canvas: retarget the popover if open."""
        if self.lw_picker.isVisible():
            self.sync_lw_picker()
            self._place_lw_picker()

    def sync_lw_picker(self) -> None:
        """Refresh the popover's "Assigning to: ..." line + document-default row."""
        model = self._model()
        if model is None:
            return
        view = resolved_view(model.preset)
        self.lw_picker.sync_default(str(view.get("pair_lw_default", "ww_cis")))
        pair = model.sel_pair
        if pair is not None:
            self.lw_picker.set_target("pair", f"Pair {pair[0] + 1}·{pair[1] + 1}")
        elif model.pairs_in_selection():
            n = len(model.pairs_in_selection())
            self.lw_picker.set_target("selection", f"{n} pair(s) in selection")
        else:
            self.lw_picker.set_target("default", "Default (all pairs)")

    def on_lw_symbol(self, key: str) -> None:
        """A popover row was clicked: annotate the selected pair(s), or set the default."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        label = PAIR_SYMBOLS[PairSymbol(key)].label
        pair = model.sel_pair
        if pair is not None or model.pairs_in_selection():
            model.set_pair_symbol_on_selection(key)
            target = f"Pair {pair[0] + 1}·{pair[1] + 1}" if pair else "Selection"
        else:
            self._panel.set_view_values({"pair_style": "lw", "pair_lw_default": key})
            self._panel._pair_style_section.set_style("lw")
            target = "Default"
        self._view.restyle()
        self.sync_lw_picker()
        self._window.statusBar().showMessage(f"{target} → {label} (manual annotation)", 6000)
        self._window._sync_edit_actions()

    def on_lw_clear(self) -> None:
        """Footer "Clear": drop the selected pair(s)' override, or reset the default."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        pair = model.sel_pair
        if pair is not None:
            model.clear_pair_symbol(*pair)
        elif model.pairs_in_selection():
            for lo, hi in model.pairs_in_selection():
                model.clear_pair_symbol(lo, hi)
        else:
            self._panel.set_view_values({"pair_style": "auto"})
            self._panel._pair_style_section.set_style("auto")
        self._view.restyle()
        self.sync_lw_picker()
        self._window.statusBar().showMessage("Cleared -- back to Auto", 4000)
        self._window._sync_edit_actions()

    # -- "Residue spacing" slider (Layout fold, GEOMETRY) --------------------

    def _spacing_begin(self) -> None:
        """Mouse press on the handle: arm ONE undo entry for the whole drag."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        self._spacing_active = True
        self._spacing_prev = self._panel._spacing_slider.value()

    def _spacing_changed(self, value: int) -> None:
        """Scale the drawing by the INCREMENTAL ratio since the last tick.

        A no-op push_undo for every tick of a drag (`_spacing_active` gates
        it -- `_spacing_begin` already pushed one for the gesture); a
        keyboard/track step (no press signal) gets its own undo entry
        instead. Routes through `EditorModel.scale_spacing`, so the
        never-silent re-check runs on every tick, never just at the end.
        """
        if self._spacing_syncing:
            self._spacing_prev = value
            return
        model = self._model()
        if model is None:
            return
        if not self._spacing_active:
            model.push_undo()
        ratio = value / self._spacing_prev
        if ratio == 1.0:
            return
        result = model.scale_spacing(ratio)
        self._spacing_prev = value
        self._view.restyle()
        self._window._on_overlap(result.flagged, len(result.overlaps))
        self._window._sync_edit_actions()

    def _spacing_end(self) -> None:
        """Mouse release: close out the drag gesture (the next tick undoes alone)."""
        self._spacing_active = False

    def reset_spacing_slider(self) -> None:
        """Reset "Residue spacing" to 100% -- a fresh/restored model's spacing
        IS the new 100%, not whatever percent was left over from before.

        Guarded via `_spacing_syncing` so the resulting `valueChanged` tick
        is treated as programmatic: `_spacing_changed` just re-anchors
        `_spacing_prev` and returns, never calling `scale_spacing`.
        """
        self._spacing_syncing = True
        try:
            self._panel._spacing_slider.setValue(100)
        finally:
            self._spacing_syncing = False


__all__ = ["StylizeActions"]
