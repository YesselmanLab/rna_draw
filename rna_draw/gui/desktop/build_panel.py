"""`BuildPanel`: the BUILD mode's left-dock page.

Currently a SHELL: the real "Structure & Sequence" input (dot-bracket +
optional sequence + Draw), moved verbatim from the old toolbar/panel, plus
disabled stub controls previewing future structure-editing tools (sequence
edit, add/remove pairs, refold) -- no behavior wired for the stubs; real
structure editing is a later phase.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from .collapsible import CollapsibleSection, advanced_disclosure_label
from .modes import MODE_META, EditorMode

#: Build's accent, taken from the single source of truth (`modes.MODE_META`) so
#: it cannot drift. `modes` imports only QtCore, so there is no cycle.
_ACCENT = MODE_META[EditorMode.BUILD].accent

_EXPANDING_FIXED = (
    QtWidgets.QSizePolicy.Policy.Expanding,
    QtWidgets.QSizePolicy.Policy.Fixed,
)


class BuildPanel(QtWidgets.QWidget):
    """Structure & Sequence input (real) + disabled "coming soon" stubs.

    Signals:
        drawRequested: the user asked to (re)lay out the current Structure /
            Sequence text; emits whether to run the layout on a background
            thread (`True` for the Draw button, `False` for return-pressed).
        compactToggled: the "Compact layout (circular)" checkbox changed;
            emits its new checked state. OPT-IN and OFF by default -- see
            `rna_draw.gui.model.arrange.LayoutOpsMixin.compact_layout`.
    """

    drawRequested = QtCore.Signal(bool)
    compactToggled = QtCore.Signal(bool)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._sections: dict[str, CollapsibleSection] = {}
        self._form = QtWidgets.QVBoxLayout(self)
        self._form.setContentsMargins(8, 8, 8, 8)
        self._form.setSpacing(4)
        self._build_structure_section()
        self._build_sequence_stub()
        self._build_pairs_stub()
        self._build_fold_stub()
        self._form.addStretch(1)
        self._form.addWidget(
            advanced_disclosure_label(
                _ACCENT, "folding engine & parameters, constraint fold, batch mutate"
            )
        )

    def section(self, title: str) -> CollapsibleSection | None:
        """The `CollapsibleSection` for `title` (for tests / default folding)."""
        return self._sections.get(title)

    def _add_section(self, title: str, expanded: bool, layout: QtWidgets.QLayout) -> None:
        section = CollapsibleSection(title, expanded=expanded)
        section.set_content_layout(layout)
        self._sections[title] = section
        self._form.addWidget(section)

    def _build_structure_section(self) -> None:
        """VARNA-style Structure + Sequence on separate lines + a Draw button."""
        form = QtWidgets.QFormLayout()
        form.setLabelAlignment(QtCore.Qt.AlignmentFlag.AlignRight)
        form.setFieldGrowthPolicy(QtWidgets.QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        form.setContentsMargins(6, 4, 6, 8)
        form.setSpacing(6)

        self.ss_edit = QtWidgets.QLineEdit()
        self.ss_edit.setPlaceholderText("Dot-bracket, e.g. ((((....))))")
        self.ss_edit.setSizePolicy(*_EXPANDING_FIXED)
        self.ss_edit.returnPressed.connect(lambda: self.drawRequested.emit(False))
        form.addRow("Structure:", self.ss_edit)

        self.seq_edit = QtWidgets.QLineEdit()
        self.seq_edit.setPlaceholderText("Optional sequence, e.g. GGGG....CCCC")
        self.seq_edit.setSizePolicy(*_EXPANDING_FIXED)
        self.seq_edit.returnPressed.connect(lambda: self.drawRequested.emit(False))
        form.addRow("Sequence:", self.seq_edit)

        self.draw_btn = QtWidgets.QPushButton("Draw")
        self.draw_btn.setToolTip("Lay out and draw the structure with its sequence letters")
        self.draw_btn.clicked.connect(lambda: self.drawRequested.emit(True))
        form.addRow("", self.draw_btn)

        self.compact_cb = QtWidgets.QCheckBox("Compact layout (circular)")
        self.compact_cb.setToolTip(
            "Curl a wide structure's exterior loop onto a circular arc so it fits "
            "a square window better. Opt-in: may flag new overlaps (never silently)."
        )
        self.compact_cb.toggled.connect(self.compactToggled)
        form.addRow("", self.compact_cb)

        self._add_section("Structure & Sequence", True, form)

    def _build_sequence_stub(self) -> None:
        col = _stub_column(
            "Select a range to delete, or type a new sequence to overwrite (coming soon)."
        )
        for label in ("Insert", "Delete", "Replace…"):
            col.addWidget(_disabled_button(label))
        self._add_section("Sequence", False, col)

    def _build_pairs_stub(self) -> None:
        col = _stub_column("Add or remove a base pair by hand (coming soon).")
        for label in ("Add pair", "Remove"):
            col.addWidget(_disabled_button(label))
        self._add_section("Base pairs", False, col)

    def _build_fold_stub(self) -> None:
        col = _stub_column("Never automatic -- the structure only refolds when you ask.")
        col.addWidget(_disabled_button("Refold now"))
        self._add_section("Fold", False, col)


def _stub_column(hint: str) -> QtWidgets.QVBoxLayout:
    """A section-content column with a faint italic hint at the top."""
    col = QtWidgets.QVBoxLayout()
    col.setContentsMargins(6, 4, 6, 8)
    col.setSpacing(6)
    note = QtWidgets.QLabel(hint)
    note.setWordWrap(True)
    note.setStyleSheet("color:#7a828d; font-style:italic;")
    col.addWidget(note)
    return col


def _disabled_button(label: str) -> QtWidgets.QPushButton:
    """A disabled "coming soon" stub button (no behavior -- later phase)."""
    btn = QtWidgets.QPushButton(label)
    btn.setEnabled(False)
    btn.setToolTip("Coming soon")
    return btn


__all__ = ["BuildPanel"]
