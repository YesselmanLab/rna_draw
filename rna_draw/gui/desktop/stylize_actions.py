"""`StylizeActions`: wires the `SelectionCard`/floating popover/LW picker to
`EditorModel` + the view (the `ArrangeActions` twin for Stylize).

Every Stylize-only handler that used to live directly on `MainWindow`
(recolor/highlight/clear, the per-pair quick picks, the LW popover wiring,
the breadcrumb's scope jump) lives here instead, sharing one push_undo ->
mutate -> restyle -> re-sync shape (`_mutate`) -- one undo entry per gesture.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Callable

from rna_draw.gui.model import PAIR_SYMBOLS, PairSymbol
from rna_draw.gui.model.style import resolved_view

from .floating_selection import FloatingSelectionPanel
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
    """Owns the `SelectionCard`, `FloatingSelectionPanel`, and `LwPickerPopover`.

    `refresh()` is the single entry point that keeps all three in sync with
    the model; every mutation goes through `_mutate` (one undo entry each).
    """

    def __init__(self, window: MainWindow, panel: StylePanel, view: RnaGraphicsView) -> None:
        self._window = window
        self._panel = panel
        self._view = view
        self.card = SelectionCard()
        panel.set_selection_card(self.card)
        self.floating = FloatingSelectionPanel(view.viewport())
        self.lw_picker = LwPickerPopover(view.viewport())
        self._wire_card()
        self._wire_floating()
        self._wire_lw_picker()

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

    def _wire_floating(self) -> None:
        floating = self.floating
        floating.colorRequested.connect(self.apply_color)
        floating.highlightRequested.connect(self.apply_highlight)
        floating.clearRequested.connect(self.clear_styling)
        floating.closed.connect(floating.hide)
        self._view.horizontalScrollBar().valueChanged.connect(self.reposition_floating)
        self._view.verticalScrollBar().valueChanged.connect(self.reposition_floating)

    def _wire_lw_picker(self) -> None:
        picker = self.lw_picker
        picker.symbolChosen.connect(self.on_lw_symbol)
        picker.clearRequested.connect(self.on_lw_clear)
        picker.closed.connect(picker.hide)
        self._view.pairSelected.connect(self._on_pair_selected)
        self._view.horizontalScrollBar().valueChanged.connect(self.reposition_lw_picker)
        self._view.verticalScrollBar().valueChanged.connect(self.reposition_lw_picker)

    # -- refresh (card + floating + LW picker, from the live selection) --

    def refresh(self) -> None:
        """Sync the card, the floating popover, and the LW picker to `_model()`."""
        model = self._model()
        if model is None:
            self.card.refresh(None, 0, "", [])
            self.floating.hide()
            return
        indices = model.sel_indices
        kind = model.sel_kind
        self.card.refresh(kind, len(indices), _label_for(kind, indices), model.scope_path())
        self._refresh_floating(model, kind, indices)
        self.sync_lw_picker()

    def _refresh_floating(self, model: EditorModel, kind: str | None, indices: list[int]) -> None:
        if not indices:
            self.floating.hide()
            return
        self.floating.set_selection(kind, indices)
        rect = self._view.selection_view_rect()
        if rect is not None:
            self.floating.place_near(rect, self._view.viewport().rect())
        self.floating.show()
        self.floating.raise_()

    def reposition_floating(self) -> None:
        """Re-anchor the popover to the current selection's viewport bbox."""
        if not self.floating.isVisible():
            return
        rect = self._view.selection_view_rect()
        if rect is not None:
            self.floating.place_near(rect, self._view.viewport().rect())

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

    def clear_styling(self) -> None:
        """Clear the selection's color override + highlight halos (one undo).

        The floating popover's single "Clear" chip -- kept as ONE undo entry
        (mirrors the pre-card `_clear_selection_styling`), unlike the card's
        residue kind, which offers "Clear color"/"Clear highlights" as two
        distinct, separately-undoable verbs.
        """

        def _both(m: EditorModel) -> None:
            m.clear_color_on_selection()
            m.clear_highlights()

        self._mutate(_both)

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


__all__ = ["StylizeActions"]
