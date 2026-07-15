"""`StylePanel`: the left-dock style editor bound to a `StylePreset`.

3 pinned blocks (`SelectionCard` -- inserted externally by `StylizeActions`,
`RenderSection`, `ColorBySection`) + folded `CollapsibleSection`s (Nucleotides
/ Base pairs / Pseudoknots / Backbone & numbering / Canvas) + a folded
"Advanced" section (presets). Visual changes (colors, widths, letters,
background, render-type) emit `visualChanged` for an immediate, layout-free
canvas restyle. GEOMETRY (node_r / spacing / Relayout) is Arrange's job, not
Stylize's -- it lives in `ArrangePanel` instead; this panel's Canvas section
holds only the Background color.

The panel imports Qt but no layout/checker code: it edits a preset and emits;
`MainWindow` (via `StylizeActions` for the card) wires the emissions to
`EditorModel.set_style`.
"""

from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from rna_draw.gui.model import DEFAULT_VIEW, view_style
from rna_draw.style import StylePreset, default_preset

from .collapsible import CollapsibleSection
from .color_by_section import ColorBySection
from .pair_style_section import PairStyleSection
from .render_section import RenderSection
from .style_presets import build_preset_row, named_preset

_LINE_STYLES = ["solid", "dash", "dot"]


class ColorButton(QtWidgets.QPushButton):
    """A swatch button that opens `QColorDialog` and reports the chosen hex.

    Signals:
        colorChanged: emits the new ``#rrggbb`` string when the user picks one.
    """

    colorChanged = QtCore.Signal(str)

    def __init__(self, color: str = "#ffffff", parent=None) -> None:
        super().__init__(parent)
        self._color = "#ffffff"
        self.setFixedSize(QtCore.QSize(46, 22))
        self.setCursor(QtCore.Qt.CursorShape.PointingHandCursor)
        self.clicked.connect(self._pick)
        self.set_color(color)

    def color(self) -> str:
        """The current ``#rrggbb`` swatch color."""
        return self._color

    def set_color(self, color: str) -> None:
        """Set the swatch color WITHOUT emitting (for programmatic sync)."""
        c = QtGui.QColor(color)
        if not c.isValid():
            return
        self._color = c.name()
        self.setStyleSheet(
            f"background:{self._color}; border:1px solid #9098a3; border-radius:4px;"
        )

    def _pick(self) -> None:
        chosen = QtWidgets.QColorDialog.getColor(QtGui.QColor(self._color), self, "Pick a color")
        if chosen.isValid():
            self.set_color(chosen.name())
            self.colorChanged.emit(self._color)


class StylePanel(QtWidgets.QWidget):
    """Grouped style controls over one live `StylePreset`.

    Signals:
        visualChanged: a live-visual property changed; restyle the canvas
            without re-laying-out (safe -- no geometry moved).
        lwRequested: the GLOBAL pair-style section's "LW…" was clicked;
            `MainWindow`/`StylizeActions` shows/hides the `LwPickerPopover`.
    """

    visualChanged = QtCore.Signal()
    lwRequested = QtCore.Signal()

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self._preset: StylePreset = self._fresh_default()
        self._loading = False
        self._sections: dict[str, CollapsibleSection] = {}
        # Percentage sliders keyed by their `extra["view"]` key, plus their live
        # "NN%" readout labels, so `_sync_widgets` can push stored percents back.
        self._pct_sliders: dict[str, QtWidgets.QSlider] = {}
        self._pct_readouts: dict[str, QtWidgets.QLabel] = {}
        self._build_ui()
        self._sync_widgets()

    # -- public API ---------------------------------------------------------

    def preset(self) -> StylePreset:
        """The live preset (mutated in place by the controls)."""
        return self._preset

    def load_preset(self, preset: StylePreset) -> None:
        """Adopt `preset`, refresh every control, and signal a visual restyle."""
        self._preset = preset
        self._preset.extra.setdefault("view", dict(DEFAULT_VIEW))
        # ensure all view keys present
        merged = dict(DEFAULT_VIEW)
        merged.update(self._preset.extra["view"])
        self._preset.extra["view"] = merged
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

        The shared write path for `RenderSection`/`ColorBySection`/
        `DataOverlaySection` -- a live visual change like any other, never
        touching geometry.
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
        """Toggle nucleotide letters and restyle."""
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
        self._render_section = RenderSection()
        self._render_section.viewChanged.connect(self.set_view_values)
        self._render_section.lettersToggled.connect(self.set_show_letters)
        self._form.addWidget(self._render_section)

        self._color_by_section = ColorBySection()
        self._color_by_section.viewChanged.connect(self.set_view_values)
        self._form.addWidget(self._color_by_section)

        # Folded groups, every one collapsed by default.
        self._build_nucleotides_group()
        self._build_pair_style_group()
        self._build_pk_style_group()
        self._build_backbone_group()
        self._build_canvas_group()
        self._form.addStretch(1)
        self._build_advanced_section()

    def set_selection_card(self, widget: QtWidgets.QWidget) -> None:
        """Insert the externally-owned `SelectionCard` at the very top."""
        self._form.insertWidget(0, widget)

    def section(self, title: str) -> CollapsibleSection | None:
        """The `CollapsibleSection` for `title` (for tests / default folding)."""
        return self._sections.get(title)

    def _group(self, title: str, expanded: bool = False) -> QtWidgets.QFormLayout:
        section = CollapsibleSection(title, expanded=expanded)
        form = QtWidgets.QFormLayout()
        form.setLabelAlignment(QtCore.Qt.AlignmentFlag.AlignRight)
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        form.setContentsMargins(6, 4, 6, 8)
        form.setSpacing(6)
        section.set_content_layout(form)
        self._sections[title] = section
        self._form.addWidget(section)
        return form

    def _color_row(self, on_change) -> ColorButton:
        btn = ColorButton()
        btn.colorChanged.connect(on_change)
        return btn

    def _vset(self, key: str):
        """A change-handler that writes `key` into the view extras."""
        return lambda value: self._set_view(key, value)

    def _pct_slider(self, key: str, lo: int, hi: int) -> QtWidgets.QWidget:
        """A horizontal % slider bound to `extra["view"][key]` with a live readout.

        Sizes are expressed as a PERCENT of a base default (100% = the default
        look); the slider writes the integer percent into the view extras and
        emits `visualChanged` live for a layout-free restyle. The slider + its
        "NN%" label are registered so `_sync_widgets` can push the stored percent
        back without re-emitting. Range ``[lo, hi]`` in percent.
        """
        row = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        h.setSpacing(6)
        slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        slider.setRange(lo, hi)
        slider.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )
        readout = QtWidgets.QLabel("100%")
        readout.setMinimumWidth(40)
        readout.setAlignment(
            QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter
        )

        def _changed(value: int) -> None:
            readout.setText(f"{int(value)}%")
            self._set_view(key, int(value))

        slider.valueChanged.connect(_changed)
        h.addWidget(slider, 1)
        h.addWidget(readout)
        self._pct_sliders[key] = slider
        self._pct_readouts[key] = readout
        return row

    def _combo(self, items) -> QtWidgets.QComboBox:
        """A combobox that expands to fill its field so long item text never clips."""
        cb = QtWidgets.QComboBox()
        cb.addItems(items)
        cb.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)
        cb.setMinimumContentsLength(10)
        return cb

    def _build_nucleotides_group(self) -> None:
        # Merges the old "Nucleotides" + "Letters" controls (the show-spheres/
        # show-letters TOGGLES themselves moved to the pinned `RenderSection`;
        # only their sizing/color knobs stay here). The legacy single-letter
        # (r/g/b/...) CLI color-key "Palette" swatches were removed -- they had
        # no discoverable purpose in this panel.
        f = self._group("Nucleotides")
        self._default_fill_btn = self._color_row(self._on_default_fill)
        f.addRow("Default fill", self._default_fill_btn)
        # 100% is both the DEFAULT and the MAXIMUM: spheres of radius node_r
        # exactly TOUCH their neighbours at 100% (the layout's own primary
        # spacing), so anything above that is spheres grossly overlapping --
        # this slider only ever goes DOWN from there, same as "Letter size".
        f.addRow("Sphere size", self._pct_slider("sphere_pct", 20, 100))
        self._edge_color_btn = self._color_row(lambda c: self._set_view("nt_edge_color", c))
        f.addRow("Outline color", self._edge_color_btn)
        f.addRow("Outline width", self._pct_slider("edge_pct", 0, 300))
        # 100% is now the DEFAULT and the MAXIMUM (what used to be 200%) -- the
        # user asked for today's biggest letters to become the new default, so
        # this slider only ever goes DOWN from there.
        f.addRow("Letter size", self._pct_slider("letter_pct", 40, 100))
        self._letter_color_btn = self._color_row(lambda c: self._set_view("letter_color", c))
        f.addRow("Letter color", self._letter_color_btn)
        # Letters-mode connector end-gap (item 3): independent of the letter
        # size above -- see `letters_render._BASE_BOND_GAP_FRAC`/`_end_gap`.
        f.addRow("Bond gap (letters)", self._pct_slider("bond_gap_pct", 20, 250))

    def _build_pair_style_group(self) -> None:
        """ "Base pairs": the nested-pair symbol + its color/width only.

        The routed/crossing PSEUDOKNOT knobs used to be buried here too; they
        now have their own "Pseudoknots" section (`_build_pk_style_group`).
        """
        f = self._group("Base pairs")
        self._pair_style_section = PairStyleSection()
        self._pair_style_section.styleSelected.connect(self._on_pair_style)
        self._pair_style_section.lwRequested.connect(self.lwRequested.emit)
        f.addRow("Symbol", self._pair_style_section)
        self._pair_color_btn = self._color_row(lambda c: self._set_connector("nested_pair", c))
        f.addRow("Base-pair color", self._pair_color_btn)
        f.addRow("Base-pair width", self._pct_slider("pair_pct", 0, 300))
        # Rung end-gap (item 3): DECOUPLED from the letters-mode backbone's
        # own "Bond gap" (under Nucleotides) -- lower = less clearance = a
        # LONGER visible ladder rung, reaching closer to both spheres/glyphs.
        f.addRow("Pair gap", self._pct_slider("pair_gap_pct", 20, 200))
        # Line STYLE (item 4), separate from the length/gap control (item 3)
        # and from the width above. NESTED pairs only -- crossing (PK) rungs
        # keep solid; their own presentation lives under "Pseudoknots".
        self._pair_style_line_cb = self._combo(_LINE_STYLES)
        self._pair_style_line_cb.currentTextChanged.connect(self._vset("pair_line_style"))
        f.addRow("Base-pair style", self._pair_style_line_cb)

    def _build_pk_style_group(self) -> None:
        """ "Pseudoknots": the routed/crossing-pair styling, on its own now.

        Previously buried inside "Base pairs" -- pseudoknot presentation is a
        distinct enough concern (its own connector color, routed line color/
        width/style) to earn its own collapsed section, in the same visual
        language as the others.
        """
        f = self._group("Pseudoknots")
        self._pk_conn_btn = self._color_row(lambda c: self._set_connector("pk_connector", c))
        f.addRow("PK connector color", self._pk_conn_btn)
        self._pk_line_btn = self._color_row(lambda c: self._set_connector("pk_line", c))
        f.addRow("PK routed color", self._pk_line_btn)
        f.addRow("PK routed width", self._pct_slider("routed_pct", 0, 300))
        self._routed_style_cb = self._combo(_LINE_STYLES)
        self._routed_style_cb.currentTextChanged.connect(self._vset("routed_style"))
        f.addRow("PK routed style", self._routed_style_cb)

    def _build_backbone_group(self) -> None:
        f = self._group("Backbone & numbering")
        self._backbone_color_btn = self._color_row(lambda c: self._set_view("backbone_color", c))
        f.addRow("Backbone color", self._backbone_color_btn)
        f.addRow("Backbone width", self._pct_slider("backbone_pct", 0, 300))
        # Line STYLE (item 4), separate from the length/gap control (item 3,
        # "Bond gap (letters)" under Nucleotides) and from the width above.
        self._backbone_style_cb = self._combo(_LINE_STYLES)
        self._backbone_style_cb.currentTextChanged.connect(self._vset("backbone_style"))
        f.addRow("Backbone style", self._backbone_style_cb)
        # VARNA-style residue numbering (drives the model's scene numbers, not
        # a view-band key -- `MainWindow` wires these two widgets directly).
        self._numbers_cb = QtWidgets.QCheckBox("Show residue numbers")
        self._numbers_cb.setChecked(True)
        f.addRow("", self._numbers_cb)
        self._number_interval_sp = QtWidgets.QSpinBox()
        self._number_interval_sp.setRange(1, 100)
        self._number_interval_sp.setValue(10)
        f.addRow("Number every (nt)", self._number_interval_sp)

    def _build_canvas_group(self) -> None:
        """ "Canvas": the Background color only.

        The layout GEOMETRY knobs (node_r / primary & pair space) and their
        "Relayout" button used to live here too, but they change the LAYOUT,
        not the styling -- that is ARRANGE's job (its "Layout template"
        section). Moving them out is exactly the mode boundary the 3-mode
        design rests on; see `ArrangePanel`.
        """
        f = self._group("Canvas")
        self._bg_btn = self._color_row(lambda c: self._set_view("background", c))
        f.addRow("Background", self._bg_btn)

    def _build_advanced_section(self) -> None:
        """ "Advanced": built-in presets + Reset/Load/Save -- a folded section.

        Export DPI/scale is not wired anywhere yet (SHELL ONLY, like the
        Arrange/Build pages' own advanced disclosures); data clamp + ignore
        G/U already live inline under Color by -> Data (`DataOverlaySection`).
        """
        section = CollapsibleSection("Advanced", expanded=False)
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(8)
        note = QtWidgets.QLabel(
            "Export DPI/scale is not wired yet. Data clamp + ignore G/U live "
            "under Color by → Data. Built-in presets, or your own:"
        )
        note.setWordWrap(True)
        note.setStyleSheet("color:#7a828d; font-size:11px; font-style:italic;")
        col.addWidget(note)
        col.addWidget(build_preset_row(self._apply_named_preset))
        col.addWidget(self._build_button_row())
        section.set_content_layout(col)
        self._sections["Advanced"] = section
        self._form.addWidget(section)

    def _apply_named_preset(self, label: str) -> None:
        """Apply a built-in `NamedPreset` (Advanced -> Preset combo).

        Loads the preset's whole view band like `load_preset`, then applies
        its numbering state directly on the (already-built) numbering
        widgets -- they fire their own `toggled`/`valueChanged` signals,
        which `MainWindow` already listens to, so no extra wiring is needed.
        """
        entry = named_preset(label)
        if entry is None:
            return
        self.load_preset(entry.build())
        self._numbers_cb.setChecked(entry.show_numbers)
        self._number_interval_sp.setValue(entry.number_interval)

    def _build_button_row(self) -> QtWidgets.QWidget:
        row_widget = QtWidgets.QWidget()
        row = QtWidgets.QHBoxLayout(row_widget)
        row.setContentsMargins(0, 0, 0, 0)
        reset_btn = QtWidgets.QPushButton("Reset")
        reset_btn.clicked.connect(self.reset)
        load_btn = QtWidgets.QPushButton("Load...")
        load_btn.clicked.connect(self._load_dialog)
        save_btn = QtWidgets.QPushButton("Save...")
        save_btn.clicked.connect(self._save_dialog)
        row.addWidget(reset_btn)
        row.addWidget(load_btn)
        row.addWidget(save_btn)
        return row_widget

    # -- widget <-> preset sync ---------------------------------------------

    def _sync_widgets(self) -> None:
        """Push every preset value into the widgets without re-emitting."""
        self._loading = True
        try:
            resolved = view_style(self._preset)
            ld = self._preset.layout_defaults
            view = {**DEFAULT_VIEW, **self._preset.extra.get("view", {})}
            self._render_section.set_values(view, bool(ld.render_in_letters))
            self._color_by_section.set_values(view)
            self._default_fill_btn.set_color(resolved["default_fill"])
            self._edge_color_btn.set_color(view["nt_edge_color"])
            self._letter_color_btn.set_color(view["letter_color"])
            self._pair_color_btn.set_color(resolved["pair_color"])
            self._pk_conn_btn.set_color(resolved["crossing_color"])
            self._pk_line_btn.set_color(resolved["routed_color"])
            self._routed_style_cb.setCurrentText(view["routed_style"])
            self._backbone_color_btn.set_color(view["backbone_color"])
            self._backbone_style_cb.setCurrentText(view["backbone_style"])
            self._pair_style_line_cb.setCurrentText(view["pair_line_style"])
            self._pair_style_section.set_style(str(view.get("pair_style", "auto")))
            # Percentage sliders (and their readouts) from the stored view band.
            for key, slider in self._pct_sliders.items():
                pct = int(round(float(view.get(key, 100))))
                slider.setValue(pct)
                self._pct_readouts[key].setText(f"{pct}%")
            self._bg_btn.set_color(view["background"])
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
