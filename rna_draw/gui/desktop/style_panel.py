"""`StylePanel`: the left-dock style editor bound to a `StylePreset`.

Selection card (inserted externally by `StylizeActions`) -> the Style
gallery (`StyleGallery`, 4 one-click presets) -> `ColorBySection` -> the
`RenderRow` (4 prominent show/hide toggles: Circles / Letters / Pairing /
Backbone) -> four independent, COLLAPSED element folds (styling-only now,
built by `StyleGroupsMixin`) -> Numbering & canvas -> Annotation -> Export.
Mirrors `.claude/mockups/stylize_styles.html`. Visual changes (colors,
widths, letters, background, render-type, a style click) emit
`visualChanged` for an immediate, layout-free canvas restyle.

GEOMETRY (node_r / spacing / Relayout) is Arrange's job, not Stylize's. This
panel is DISPLAY-ONLY: it never runs the overlap checker and never moves a
coordinate, so the never-silent-overlap contract is untouched by this
module -- every control writes an ALREADY-EXISTING `DEFAULT_VIEW` key (or a
`StylePreset` field), the same guarantee this panel always had.

The panel imports Qt but no layout/checker code: it edits a preset and
emits; `MainWindow` (via `StylizeActions` for the card) wires the emissions
to `EditorModel.set_style`. `exportRequested` (the Export fold's "Save
image…") is wired by `MainWindow` to the existing `export_dialog.
prompt_and_export`, so format/scale/background stay in ONE place.
"""

from __future__ import annotations

import copy
from collections.abc import Callable

from PySide6 import QtCore, QtWidgets

from rna_draw.gui.model import DEFAULT_VIEW
from rna_draw.style import StylePreset, default_preset

from .collapsible import CollapsibleSection
from .color_button import ColorButton
from .color_by_section import ColorBySection
from .render_row import RenderRow
from .style_gallery import StyleGallery
from .style_groups import StyleGroupsMixin
from .style_presets import named_preset
from .style_sync import StyleSyncMixin
from .style_widgets import StyleWidgetsMixin

#: Render-row tile key -> the view key it toggles. "letters" is handled
#: separately (`set_show_letters`) -- it drives `layout_defaults.render_in_letters`,
#: not a `view` key.
_RENDER_VIEW_KEYS: dict[str, str] = {
    "circles": "show_spheres",
    "pairing": "show_pairs",
    "backbone": "show_backbone",
}


class StylePanel(StyleGroupsMixin, StyleSyncMixin, StyleWidgetsMixin, QtWidgets.QWidget):
    """Grouped style controls over one live `StylePreset`.

    Signals:
        visualChanged: a live-visual property changed; restyle the canvas
            without re-laying-out (safe -- no geometry moved).
        lwRequested: the Annotation fold's pair-style section's "LW…" was
            clicked; `MainWindow`/`StylizeActions` shows/hides the
            `LwPickerPopover`.
        exportRequested: the Export fold's "Save image…" was clicked;
            `MainWindow` opens `export_dialog.prompt_and_export`.
    """

    visualChanged = QtCore.Signal()
    lwRequested = QtCore.Signal()
    exportRequested = QtCore.Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._preset: StylePreset = self._fresh_default()
        self._loading = False
        self._active_style: str | None = None
        self._sections: dict[str, CollapsibleSection] = {}
        # Percentage sliders keyed by their `extra["view"]` key, plus their live
        # "NN%" readout labels, so `_sync_sliders` can push stored percents back.
        self._pct_sliders: dict[str, QtWidgets.QSlider] = {}
        self._pct_readouts: dict[str, QtWidgets.QLabel] = {}
        # `_segmented` controls: (read_fn, {value: button}, group) so
        # `_sync_segments` can check the right button from the stored view value
        # (and drop all when it matches none), no emit.
        self._segments: list[
            tuple[Callable[[], object], dict[object, QtWidgets.QPushButton], QtWidgets.QButtonGroup]
        ] = []
        self._build_ui()
        self._sync_widgets()

    # -- public API ---------------------------------------------------------

    def preset(self) -> StylePreset:
        """The live preset (mutated in place by the controls)."""
        return self._preset

    def load_preset(self, preset: StylePreset) -> None:
        """Adopt `preset`, refresh every control, and signal a visual restyle.

        Not a named-style pick (a file load or Reset), so the gallery's
        active tile is cleared.

        Deep-copied so the panel owns a preset independent of the model's:
        the panel edits its view dict in place, and that must not reach the
        model until `_on_style_visual` calls `set_style` -- otherwise the
        model mutates before `push_undo` snapshots it and undo can't revert
        the edit (see `EditorModel.set_style`).
        """
        self._preset = copy.deepcopy(preset)
        self._preset.extra.setdefault("view", dict(DEFAULT_VIEW))
        # ensure all view keys present
        merged = dict(DEFAULT_VIEW)
        merged.update(self._preset.extra["view"])
        self._preset.extra["view"] = merged
        self._active_style = None
        self._sync_widgets()
        self.visualChanged.emit()

    def load_preset_file(self, path: str) -> None:
        """Load a `.rnastyle.json` from `path` (reuses `StylePreset.load`)."""
        self.load_preset(StylePreset.load(path))

    def save_preset_file(self, path: str) -> None:
        """Save the live preset to `path` as `.rnastyle.json`."""
        self._preset.save(path)

    def set_view_values(self, band: dict) -> None:
        """Bulk-update view extras from an injected section, then restyle.

        The shared write path for `ColorBySection`/`DataOverlaySection` -- a
        live visual change like any other, never touching geometry.
        """
        if self._loading:
            return
        self._view().update(band)
        self.visualChanged.emit()

    def reset(self) -> None:
        """Restore the built-in default preset and signal a restyle."""
        self.load_preset(self._fresh_default())

    @staticmethod
    def _fresh_default() -> StylePreset:
        """Default preset with the panel's view extras + letters on by default."""
        preset = default_preset()
        preset.extra["view"] = dict(DEFAULT_VIEW)
        preset.layout_defaults.render_in_letters = True
        return preset

    def set_style_thumbnails(self, scenes: dict[str, dict]) -> None:
        """Refresh the gallery's tile previews, keeping the active tile checked."""
        self._gallery.set_scenes(scenes)
        self._gallery.set_active(self._active_style)

    # -- convenience setters (also used by tests) ---------------------------

    def _view(self) -> dict:
        return self._preset.extra.setdefault("view", dict(DEFAULT_VIEW))

    def render_style(self) -> str:
        """The current overall render style (``"spheres"`` or ``"letters"``)."""
        return str(self._view().get("render_style", "spheres"))

    def set_render_type(self, name: str) -> None:
        """Set the coloring scheme (none/res_type/paired) and restyle."""
        self._view()["render_type"] = name
        self._sync_widgets()
        self.visualChanged.emit()

    def set_render_style(self, value: str) -> None:
        """Set the overall render style ("spheres"/"letters") and restyle."""
        self._view()["render_style"] = value
        self._sync_widgets()
        self.visualChanged.emit()

    def set_show_letters(self, on: bool) -> None:
        """Toggle nucleotide letters and restyle (skipped mid-sync)."""
        if self._loading:
            return
        self._preset.layout_defaults.render_in_letters = bool(on)
        self._sync_widgets()
        self.visualChanged.emit()

    def set_default_fill(self, hex_color: str) -> None:
        """Set the default nucleotide fill (hex) and restyle."""
        self._preset.default_color = hex_color
        self._sync_widgets()
        self.visualChanged.emit()

    # -- construction -------------------------------------------------------

    def _build_ui(self) -> None:
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.setSpacing(0)

        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        body = QtWidgets.QWidget()
        self._form = QtWidgets.QVBoxLayout(body)
        self._form.setContentsMargins(8, 8, 8, 8)
        self._form.setSpacing(4)
        scroll.setWidget(body)
        outer.addWidget(scroll, 1)

        # Pinned blocks (no accordion). The `SelectionCard` is inserted at
        # index 0 externally via `set_selection_card` (owned + wired by
        # `StylizeActions`, built after this panel).
        self._gallery = StyleGallery()
        self._gallery.styleChosen.connect(self._apply_named_preset)
        self._form.addWidget(self._gallery)

        self._color_by_section = ColorBySection()
        self._color_by_section.viewChanged.connect(self.set_view_values)
        self._form.addWidget(self._color_by_section)

        # The prominent Render toggle row (mockup's `#renders`), directly
        # under "Color by" and above the (now styling-only) element folds.
        self._render_row = RenderRow()
        self._render_row.toggled.connect(self._on_render_toggled)
        self._form.addWidget(self._render_row)
        self._show_spheres_cb = self._render_row.button("circles")
        self._show_letters_cb = self._render_row.button("letters")
        self._show_pairs_cb = self._render_row.button("pairing")
        self._show_backbone_cb = self._render_row.button("backbone")

        # Folded groups, every one collapsed by default (`StyleGroupsMixin`).
        self._build_circles_group()
        self._build_letters_group()
        self._build_backbone_group()
        self._build_pairing_group()
        self._build_layout_group()
        self._build_numbering_group()
        self._build_annotation_group()
        self._build_export_group()
        self._form.addStretch(1)

    def set_selection_card(self, widget: QtWidgets.QWidget) -> None:
        """Insert the externally-owned `SelectionCard` at the very top."""
        self._form.insertWidget(0, widget)

    def section(self, title: str) -> CollapsibleSection | None:
        """The `CollapsibleSection` for `title` (for tests / default folding)."""
        return self._sections.get(title)

    def _apply_named_preset(self, label: str) -> None:
        """Apply a built-in `NamedPreset` (a Style gallery tile click).

        Loads the preset's whole view band like `load_preset` (a full
        WYSIWYG reset -- decided in the redesign plan, not re-litigated
        here), then applies its numbering state directly on the (already
        built) numbering widgets -- they fire their own `toggled`/
        `valueChanged`, which `MainWindow` already listens to -- and marks
        the clicked tile active.
        """
        entry = named_preset(label)
        if entry is None:
            return
        self.load_preset(entry.build())
        self._numbers_cb.setChecked(entry.show_numbers)
        self._number_interval_sp.setValue(entry.number_interval)
        self._active_style = label
        self._gallery.set_active(label)

    # -- widget <-> preset sync ---------------------------------------------

    def _sync_widgets(self) -> None:
        """Push every preset value into the widgets without re-emitting.

        The four `_sync_*` helpers (`StyleSyncMixin`) each own one category
        of widget; this orchestrator owns the `self._loading` guard so no
        partial sync ever re-emits `visualChanged` mid-way through.
        """
        self._loading = True
        try:
            self._sync_colors()
            self._sync_sliders()
            self._sync_segments()
            self._sync_toggles()
            self._gallery.set_active(self._active_style)
        finally:
            self._loading = False

    # -- change handlers (emit only on genuine user edits) ------------------

    def _set_view(self, key: str, value) -> None:
        if self._loading:
            return
        self._view()[key] = value
        self.visualChanged.emit()

    def _set_connector(self, key: str, hex_color: str) -> None:
        if self._loading:
            return
        self._preset.connector_colors[key] = hex_color
        self.visualChanged.emit()

    def _on_default_fill(self, hex_color: str) -> None:
        if self._loading:
            return
        self._preset.default_color = hex_color
        self.visualChanged.emit()

    def _on_pair_style(self, name: str) -> None:
        """A quick-pick was clicked (``"large" | "auto" | "circle"``)."""
        self._set_view("pair_style", name)

    def _on_render_toggled(self, key: str, on: bool) -> None:
        """A Render-row tile flipped -- dispatch exactly like the old fold checkbox did."""
        if key == "letters":
            self.set_show_letters(on)
            return
        self._set_view(_RENDER_VIEW_KEYS[key], on)

    # -- file dialogs -------------------------------------------------------

    def _load_dialog(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Load style preset", "", "RNA style (*.rnastyle.json *.json);;All files (*)"
        )
        if path:
            try:
                self.load_preset_file(path)
            except (OSError, ValueError):
                pass

    def _save_dialog(self) -> None:
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save style preset", "style.rnastyle.json", "RNA style (*.rnastyle.json *.json)"
        )
        if path:
            try:
                self.save_preset_file(path)
            except OSError:
                pass


__all__ = ["StylePanel", "ColorButton"]
