"""`StyleGroupsMixin`: the Stylize panel's seven element/utility fold builders.

Split out of `style_panel.py` (already at its line budget -- see its module
docstring) to keep every module readable. Mirrors the `gui/model/` mixin
pattern (`13417c5d`): each builder is typed `def _build_..._group(self:
StylePanelState) -> None` under `TYPE_CHECKING` (`StylePanelState` is the
`Protocol` stand-in `rna_draw.gui.desktop._style_typing` defines -- see its
docstring for why a Protocol, not the concrete `StylePanel`, is required)
so mypy resolves the panel's real attributes/helpers without a runtime
import (`StylePanel(StyleGroupsMixin, QtWidgets.QWidget)` supplies them).

Every builder uses the panel's EXISTING helpers (`self._group`,
`self._pct_slider`, `self._color_row`, `self._combo`, `self._segmented`,
`self._set_view`, `self._set_connector`, `self._vset`, `self._on_default_fill`)
and writes only ALREADY-EXISTING `DEFAULT_VIEW` keys -- no rendering/model
code changes. Display-only, same as the panel it extends.

Each element fold is styling-only: the four "Show X" toggles moved OUT to
the prominent `RenderRow` (`render_row.py`), built directly under "Color by"
in `style_panel.py._build_ui` -- see that module's docstring. The stable
attribute names (`_show_spheres_cb`/`_show_letters_cb`/`_show_pairs_cb`/
`_show_backbone_cb`) live on `StylePanel` now, not built by this mixin, but
`StyleSyncMixin._sync_toggles` and the tests still address them unchanged.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6 import QtCore, QtWidgets

from .pair_style_section import PairStyleSection

if TYPE_CHECKING:
    from ._style_typing import StylePanelState

_LINE_STYLES = ["solid", "dash", "dot"]


class StyleGroupsMixin:
    """The seven `_build_*_group` fold builders + the moved button row."""

    def _build_circles_group(self: StylePanelState) -> None:
        """ "Circles": fill/edge/size/edge-width (mockup's `◯ Circles`).

        Show/hide moved to the Render row (`RenderRow`, `_show_spheres_cb`);
        this fold is styling-only.
        """
        f = self._group("Circles")
        self._default_fill_btn = self._color_row(self._on_default_fill)
        f.addRow("Fill", self._default_fill_btn)
        self._edge_color_btn = self._color_row(lambda c: self._set_view("nt_edge_color", c))
        f.addRow("Edge color", self._edge_color_btn)
        f.addRow("Size", self._pct_slider("sphere_pct", 20, 100))
        f.addRow("Edge width", self._pct_slider("edge_pct", 0, 300))

    def _build_letters_group(self: StylePanelState) -> None:
        """ "Letters": color/font/bold/size (mockup's `A Letters`).

        Show/hide moved to the Render row (`RenderRow`, `_show_letters_cb`);
        this fold is styling-only. The connector-gap control lives ONLY in
        Pairing ("Pair gap") -- Letters has no gap slider of its own.
        """
        f = self._group("Letters")
        self._letter_color_btn = self._color_row(lambda c: self._set_view("letter_color", c))
        f.addRow("Color", self._letter_color_btn)
        font_row = self._segmented(
            [("Sans", "sans"), ("Mono", "mono")],
            self._vset("letter_font"),
            lambda: self._view().get("letter_font", "sans"),
        )
        f.addRow("Font", font_row)
        bold_row = self._segmented(
            [("Regular", False), ("Bold", True)],
            lambda v: self._set_view("letter_bold", v),
            lambda: bool(self._view().get("letter_bold", True)),
        )
        f.addRow("Style", bold_row)
        # Up to 200%: letters-only styles (e.g. "Style 3" at 155%) need to
        # exceed 100%, and the slider must be able to return there after a nudge.
        f.addRow("Size", self._pct_slider("letter_pct", 40, 200))

    def _build_backbone_group(self: StylePanelState) -> None:
        """ "Backbone": color/thickness/style (mockup's `╲ Backbone`).

        Show/hide moved to the Render row (`RenderRow`, `_show_backbone_cb`);
        this fold is styling-only.
        """
        f = self._group("Backbone")
        self._backbone_color_btn = self._color_row(lambda c: self._set_view("backbone_color", c))
        f.addRow("Color", self._backbone_color_btn)
        f.addRow("Thickness", self._pct_slider("backbone_pct", 0, 300))
        self._backbone_style_cb = self._combo(_LINE_STYLES)
        self._backbone_style_cb.currentTextChanged.connect(self._vset("backbone_style"))
        f.addRow("Style", self._backbone_style_cb)

    def _build_pairing_group(self: StylePanelState) -> None:
        """ "Pairing": style/color/length/gap/line-style + the Pseudoknots
        sub-controls (mockup's `= Pairing`).

        Show/hide moved to the Render row (`RenderRow`, `_show_pairs_cb`);
        this fold is styling-only.
        """
        f = self._group("Pairing")
        style_row = self._segmented(
            [("Line", "line"), ("= − o", "classic")],
            lambda v: self._set_view("pair_style", v),
            lambda: self._view().get("pair_style"),
        )
        f.addRow("Style", style_row)
        self._pair_color_btn = self._color_row(lambda c: self._set_connector("nested_pair", c))
        f.addRow("Color", self._pair_color_btn)
        f.addRow("Length", self._pct_slider("pair_pct", 0, 300))
        f.addRow("Pair gap", self._pct_slider("pair_gap_pct", 20, 200))
        self._pair_style_line_cb = self._combo(_LINE_STYLES)
        self._pair_style_line_cb.currentTextChanged.connect(self._vset("pair_line_style"))
        f.addRow("Line style", self._pair_style_line_cb)
        self._build_pk_subgroup(f)

    def _build_pk_subgroup(self: StylePanelState, f: QtWidgets.QFormLayout) -> None:
        """Pseudoknot sub-controls inside the Pairing fold (kept, no new fold)."""
        divider = QtWidgets.QLabel("Pseudoknots")
        divider.setStyleSheet("color:#7a828d; font-size:10px; font-weight:600; margin-top:6px;")
        f.addRow(divider)
        self._pk_conn_btn = self._color_row(lambda c: self._set_connector("pk_connector", c))
        f.addRow("PK connector color", self._pk_conn_btn)
        self._pk_line_btn = self._color_row(lambda c: self._set_connector("pk_line", c))
        f.addRow("PK routed color", self._pk_line_btn)
        f.addRow("PK routed width", self._pct_slider("routed_pct", 0, 300))
        self._routed_style_cb = self._combo(_LINE_STYLES)
        self._routed_style_cb.currentTextChanged.connect(self._vset("routed_style"))
        f.addRow("PK routed style", self._routed_style_cb)

    def _build_layout_group(self: StylePanelState) -> None:
        """ "Layout": the live "Residue spacing" slider -- GEOMETRY, not display.

        Unlike every other fold this mixin builds, this control MOVES
        coordinates, so it deliberately does NOT go through `_pct_slider`
        (whose `valueChanged` writes a `DEFAULT_VIEW` key): a plain `QSlider`
        is built here and wired by `StylizeActions` to
        `EditorModel.scale_spacing`, keeping the never-silent-overlap
        contract owned by the model layer, not this display-only panel. Not
        registered in `self._pct_sliders` -- `_sync_*` must never touch it.
        """
        f = self._group("Layout")
        row = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        h.setSpacing(6)
        slider = QtWidgets.QSlider(QtCore.Qt.Orientation.Horizontal)
        slider.setRange(50, 200)
        slider.setValue(100)
        slider.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )
        readout = QtWidgets.QLabel("100%")
        readout.setMinimumWidth(40)
        readout.setAlignment(
            QtCore.Qt.AlignmentFlag.AlignRight | QtCore.Qt.AlignmentFlag.AlignVCenter
        )
        slider.valueChanged.connect(lambda v: readout.setText(f"{int(v)}%"))
        h.addWidget(slider, 1)
        h.addWidget(readout)
        f.addRow("Residue spacing", row)
        self._spacing_slider = slider

    def _build_numbering_group(self: StylePanelState) -> None:
        """ "Numbering & canvas": residue numbers + start + background."""
        f = self._group("Numbering & canvas")
        self._numbers_cb = QtWidgets.QCheckBox("Show residue numbers")
        self._numbers_cb.setChecked(True)
        f.addRow("", self._numbers_cb)
        self._number_interval_sp = QtWidgets.QSpinBox()
        self._number_interval_sp.setRange(1, 100)
        self._number_interval_sp.setValue(10)
        f.addRow("Number every (nt)", self._number_interval_sp)
        self._number_start_sp = QtWidgets.QSpinBox()
        self._number_start_sp.setRange(0, 9999)
        self._number_start_sp.setValue(1)
        self._number_start_sp.valueChanged.connect(lambda v: self._set_view("number_start", int(v)))
        f.addRow("Start at", self._number_start_sp)
        self._bg_btn = self._color_row(lambda c: self._set_view("background", c))
        f.addRow("Background", self._bg_btn)

    def _build_annotation_group(self: StylePanelState) -> None:
        """ "Annotation": the per-pair type / Leontis-Westhof picker.

        `PairStyleSection` MOVED here (was "Base pairs") -- the attribute
        name `_pair_style_section` is preserved for `stylize_actions.py`.
        """
        f = self._group("Annotation")
        self._pair_style_section = PairStyleSection()
        self._pair_style_section.styleSelected.connect(self._on_pair_style)
        self._pair_style_section.lwRequested.connect(self.lwRequested.emit)
        f.addRow("Pair type / LW", self._pair_style_section)

    def _build_export_group(self: StylePanelState) -> None:
        """ "Export": Save image… (the full dialog) + Reset/Load/Save."""
        f = self._group("Export")
        export_btn = QtWidgets.QPushButton("Save image…")
        export_btn.setObjectName("primaryButton")
        export_btn.clicked.connect(self.exportRequested.emit)
        f.addRow("", export_btn)
        f.addRow(self._build_button_row())

    def _build_button_row(self: StylePanelState) -> QtWidgets.QWidget:
        """Reset / Load… / Save… -- moved verbatim from the deleted Advanced fold."""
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


__all__ = ["StyleGroupsMixin"]
