"""`ArrangePanel`: the ARRANGE mode's left-dock page.

Hosts the tools for spatial layout work: what granularity a click selects
("Selection scope"), rigid moves on the current selection ("Move & rotate"),
a whole-drawing orientation preset ("Layout template"), the overlap-highlight
behavior toggles ("Editing"), and the version-snapshot history ("Versions").
Selection STYLING (color/highlight) lives in Stylize instead (D3) -- Arrange
only edits geometry + interaction behavior, never per-nt visual style.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from rna_draw.gui.model.constants import LAYOUT_TEMPLATES

from .collapsible import CollapsibleSection, advanced_disclosure_label
from .modes import MODE_META, EditorMode
from .nudge_pad import NudgePad
from .options_panel import OptionsPanel

#: Arrange's accent, taken from the single source of truth (`modes.MODE_META`) so
#: it cannot drift. `modes` imports only QtCore, so there is no cycle.
_ACCENT = MODE_META[EditorMode.ARRANGE].accent

#: Corrected hint (see the plan's "the mockup's hint text over-promises"
#: note): only RESIDUE granularity arms a free drag today, so this must not
#: advertise "drag any element to move it freely" the way the mockup does.
_MOVE_HINT = (
    "Drag a helix to rotate it about its junction; drag a residue to move it. "
    "Flip mirrors a terminal helix (or the whole drawing); Nudge fine-moves the "
    "selection; Reset restores it to its laid-out pose."
)

#: Explanation shown on a disabled Flip button (an interior-helix selection):
#: mirroring it is topologically forced to cross the backbone (see
#: `TransformMixin.flip_selection`'s docstring) -- "Flip drawing" is offered
#: instead.
_FLIP_DISABLED_TOOLTIP = (
    "Mirroring a helix that is attached at both ends would cross the backbone at "
    "its junction -- unavoidable in 2D. Available for a terminal helix, or use "
    "Flip drawing."
)

_TEMPLATE_TOOLTIP = (
    "Rotates the finished drawing onto an axis -- the layout engines have no orientation mode."
)


class ArrangePanel(QtWidgets.QWidget):
    """Grouped Arrange-mode controls: selection scope, move & rotate, layout
    template, editing, versions.

    Signals:
        granularityChanged: the "Selection scope" combo changed; emits the
            lowercase granularity string (``"residue"``/``"helix"``/
            ``"motif"``).
        flipRequested: "Flip" clicked (mirror the selection; see `can_flip`).
        flipDrawingRequested: "Flip drawing" clicked (always available).
        resetRequested: "Reset" clicked (restore the selection's baseline).
        nudgeRequested: an arrow (button or pad) fine-moves the selection;
            emits ``"up"``/``"down"``/``"left"``/``"right"``.
        fitRequested: "Fit" clicked (view-only, no geometry change).
        relayoutRequested: "Relayout" clicked (re-run layout + re-orient).
        templateChanged: the Layout-template segment changed; emits
            ``"radial"``/``"horizontal"``/``"vertical"``.
    """

    granularityChanged = QtCore.Signal(str)
    flipRequested = QtCore.Signal()
    flipDrawingRequested = QtCore.Signal()
    resetRequested = QtCore.Signal()
    nudgeRequested = QtCore.Signal(str)
    fitRequested = QtCore.Signal()
    relayoutRequested = QtCore.Signal()
    templateChanged = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._sections: dict[str, CollapsibleSection] = {}
        self._template_buttons: dict[str, QtWidgets.QPushButton] = {}
        self._form = QtWidgets.QVBoxLayout(self)
        self._form.setContentsMargins(8, 8, 8, 8)
        self._form.setSpacing(4)
        self.options_panel = OptionsPanel()
        self._build_scope_section()
        self._build_move_section()
        self._build_template_section()
        self._build_editing_section()
        self._build_versions_section()
        self._form.addStretch(1)
        self._form.addWidget(
            advanced_disclosure_label(
                _ACCENT, "exact angle / coordinate, constraint weights, snapping tolerance"
            )
        )

    def section(self, title: str) -> CollapsibleSection | None:
        """The `CollapsibleSection` for `title` (for tests / default folding)."""
        return self._sections.get(title)

    def granularity(self) -> str:
        """The current selection granularity (``"residue"``/``"helix"``/``"motif"``)."""
        return self.gran_combo.currentText().strip().lower()

    def template(self) -> str:
        """The currently-checked layout template (``"radial"`` by default)."""
        for name, btn in self._template_buttons.items():
            if btn.isChecked():
                return name
        return "radial"

    def set_capabilities(self, can_flip: bool, can_move: bool, can_reset: bool) -> None:
        """Enable/disable Flip / Nudge / Reset from the model's current state.

        `flip_drawing_btn` is deliberately NOT gated here -- mirroring the
        whole drawing is always available.
        """
        self.flip_btn.setEnabled(can_flip)
        tip = "Mirror the selected helix" if can_flip else _FLIP_DISABLED_TOOLTIP
        self.flip_btn.setToolTip(tip)
        self.nudge_btn.setEnabled(can_move)
        self.reset_btn.setEnabled(can_reset)

    def _add_section(self, title: str, expanded: bool, layout: QtWidgets.QLayout) -> None:
        section = CollapsibleSection(title, expanded=expanded)
        section.set_content_layout(layout)
        self._sections[title] = section
        self._form.addWidget(section)

    def _build_scope_section(self) -> None:
        row = QtWidgets.QWidget()
        h = QtWidgets.QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        h.setSpacing(6)
        h.addWidget(QtWidgets.QLabel("Click selects:"))
        self.gran_combo = QtWidgets.QComboBox()
        self.gran_combo.addItems(["Residue", "Helix", "Motif"])
        self.gran_combo.setCurrentText("Helix")  # default preserves current behavior
        self.gran_combo.setToolTip("What a click selects/drags in Arrange mode")
        self.gran_combo.currentTextChanged.connect(self._on_granularity)
        h.addWidget(self.gran_combo, 1)
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.addWidget(row)
        self._add_section("Selection scope", True, col)

    def _on_granularity(self, text: str) -> None:
        self.granularityChanged.emit(text.strip().lower())

    def _build_move_section(self) -> None:
        """The 'Move & rotate' section: hint, Flip/Nudge/Reset row, nudge pad."""
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)
        hint = QtWidgets.QLabel(_MOVE_HINT)
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#7a828d; font-style:italic;")
        col.addWidget(hint)
        col.addLayout(self._build_move_buttons())
        self.nudge_pad = NudgePad()
        self.nudge_pad.setVisible(False)
        self.nudge_pad.nudged.connect(self.nudgeRequested)
        pad_row = QtWidgets.QHBoxLayout()
        pad_row.addStretch(1)
        pad_row.addWidget(self.nudge_pad)
        pad_row.addStretch(1)
        col.addLayout(pad_row)
        self._add_section("Move & rotate", True, col)

    def _build_move_buttons(self) -> QtWidgets.QHBoxLayout:
        """Flip / Flip drawing / Nudge / Reset button row."""
        row = QtWidgets.QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        self.flip_btn = QtWidgets.QPushButton("Flip")
        self.flip_btn.clicked.connect(lambda: self.flipRequested.emit())
        row.addWidget(self.flip_btn)
        self.flip_drawing_btn = QtWidgets.QPushButton("Flip drawing")
        self.flip_drawing_btn.setToolTip("Mirror the whole drawing left-right (always available)")
        self.flip_drawing_btn.clicked.connect(lambda: self.flipDrawingRequested.emit())
        row.addWidget(self.flip_drawing_btn)
        self.nudge_btn = QtWidgets.QPushButton("Nudge")
        self.nudge_btn.setCheckable(True)
        self.nudge_btn.setToolTip("Show the arrow pad (arrow keys nudge the selection too)")
        self.nudge_btn.toggled.connect(lambda on: self.nudge_pad.setVisible(on))
        row.addWidget(self.nudge_btn)
        self.reset_btn = QtWidgets.QPushButton("Reset")
        self.reset_btn.setToolTip("Restore the selection to its laid-out pose")
        self.reset_btn.clicked.connect(lambda: self.resetRequested.emit())
        row.addWidget(self.reset_btn)
        return row

    def _build_template_section(self) -> None:
        """The 'Layout template' section: segmented control + Fit/Relayout."""
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)
        col.addWidget(self._build_template_segments())
        row = QtWidgets.QHBoxLayout()
        row.setSpacing(6)
        self.fit_btn = QtWidgets.QPushButton("Fit")
        self.fit_btn.clicked.connect(lambda: self.fitRequested.emit())
        row.addWidget(self.fit_btn)
        self.relayout_btn = QtWidgets.QPushButton("Relayout")
        self.relayout_btn.setObjectName("primaryButton")
        self.relayout_btn.clicked.connect(lambda: self.relayoutRequested.emit())
        row.addWidget(self.relayout_btn)
        col.addLayout(row)
        self._add_section("Layout template", False, col)

    def _build_template_segments(self) -> QtWidgets.QWidget:
        """The exclusive Radial/Horizontal/Vertical segmented control."""
        wrap = QtWidgets.QWidget()
        wrap.setToolTip(_TEMPLATE_TOOLTIP)
        row = QtWidgets.QHBoxLayout(wrap)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4)
        group = QtWidgets.QButtonGroup(wrap)
        group.setExclusive(True)
        self._template_group = group
        for name in LAYOUT_TEMPLATES:
            btn = QtWidgets.QPushButton(name.capitalize())
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            btn.setChecked(name == "radial")
            btn.clicked.connect(lambda _checked, n=name: self.templateChanged.emit(n))
            group.addButton(btn)
            self._template_buttons[name] = btn
            row.addWidget(btn)
        return wrap

    def _build_editing_section(self) -> None:
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)
        col.addWidget(self.options_panel)
        self._add_section("Editing", False, col)

    def _build_versions_section(self) -> None:
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)
        self.snapshot_btn = QtWidgets.QPushButton("＋ Snapshot current")
        self.snapshot_btn.setObjectName("primaryButton")  # teal-filled primary action
        self.snapshot_btn.setToolTip(
            "Capture the current drawing as a version you can jump back to"
        )
        col.addWidget(self.snapshot_btn)
        self.versions_list = QtWidgets.QListWidget()
        self.versions_list.setToolTip("Double-click a version to restore it")
        col.addWidget(self.versions_list)
        self.restore_btn = QtWidgets.QPushButton("Restore selected")
        col.addWidget(self.restore_btn)
        self._add_section("Versions", False, col)


__all__ = ["ArrangePanel"]
