"""`StyleSyncMixin`: push a `StylePanel`'s preset/view state into its widgets.

Split out of `style_panel.py`'s `_sync_widgets` (line-budget -- see its
module docstring) once font/bold/pairing-segment/number-start syncing pushed
it well past 30 lines. Each helper below owns one category of widget
(colors / percentage sliders / `_segmented` controls / checkboxes+combos) so
every function stays under the project's 30-line/complexity-10 ceiling;
`_sync_widgets` (still on `StylePanel` -- it owns the `self._loading` guard)
calls all four under ONE guard, so no partial sync ever re-emits mid-way.

Mirrors the `gui/model/` mixin pattern: methods typed `def _sync_x(self:
StylePanelState) -> None` under `TYPE_CHECKING` (`StylePanelState` is the
`_style_typing.py` `Protocol` stand-in -- see its docstring), mixed in at
runtime via `StylePanel(StyleGroupsMixin, StyleSyncMixin, QtWidgets.QWidget)`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from rna_draw.gui.model import DEFAULT_VIEW, view_style

if TYPE_CHECKING:
    from ._style_typing import StylePanelState


class StyleSyncMixin:
    """The four `_sync_*` widget-refresh helpers `_sync_widgets` calls."""

    def _full_view(self: StylePanelState) -> dict:
        """`DEFAULT_VIEW` merged with the live preset's view band (every key present)."""
        return {**DEFAULT_VIEW, **self._preset.extra.get("view", {})}

    def _sync_colors(self: StylePanelState) -> None:
        """Push every `ColorButton` swatch from the resolved preset/view."""
        resolved = view_style(self._preset)
        view = self._full_view()
        self._default_fill_btn.set_color(resolved["default_fill"])
        self._edge_color_btn.set_color(view["nt_edge_color"])
        self._letter_color_btn.set_color(view["letter_color"])
        self._pair_color_btn.set_color(resolved["pair_color"])
        self._pk_conn_btn.set_color(resolved["crossing_color"])
        self._pk_line_btn.set_color(resolved["routed_color"])
        self._backbone_color_btn.set_color(view["backbone_color"])
        self._bg_btn.set_color(view["background"])

    def _sync_sliders(self: StylePanelState) -> None:
        """Push every percentage slider (+ readout) from the stored view band."""
        view = self._full_view()
        for key, slider in self._pct_sliders.items():
            pct = int(round(float(view.get(key, 100))))
            slider.setValue(pct)
            self._pct_readouts[key].setText(f"{pct}%")

    def _sync_segments(self: StylePanelState) -> None:
        """Push each `_segmented` control's checked button from its `read_fn`.

        When the stored value matches NO button (e.g. `pair_style="auto"` after
        Reset/Load), an exclusive `QButtonGroup` refuses to drop its last-checked
        button, leaving a stale checkmark -- so briefly lift exclusivity to
        honestly show none-checked (same trick as `StyleGallery.set_active`).
        """
        for read_fn, buttons, group in self._segments:
            current = read_fn()
            if current not in buttons:
                group.setExclusive(False)
                for btn in buttons.values():
                    btn.setChecked(False)
                group.setExclusive(True)
                continue
            for value, btn in buttons.items():
                btn.setChecked(value == current)

    def _sync_toggles(self: StylePanelState) -> None:
        """Push checkboxes/combos/the pair quick-pick section from the view."""
        view = self._full_view()
        ld = self._preset.layout_defaults
        self._show_spheres_cb.setChecked(bool(view.get("show_spheres", True)))
        self._show_backbone_cb.setChecked(bool(view.get("show_backbone", True)))
        self._show_pairs_cb.setChecked(bool(view.get("show_pairs", True)))
        self._show_letters_cb.setChecked(bool(ld.render_in_letters))
        self._color_by_section.set_values(view)
        self._routed_style_cb.setCurrentText(view["routed_style"])
        self._backbone_style_cb.setCurrentText(view["backbone_style"])
        self._pair_style_line_cb.setCurrentText(view["pair_line_style"])
        self._pair_style_section.set_style(str(view.get("pair_style", "auto")))
        self._number_start_sp.setValue(int(view.get("number_start", 1)))


__all__ = ["StyleSyncMixin"]
