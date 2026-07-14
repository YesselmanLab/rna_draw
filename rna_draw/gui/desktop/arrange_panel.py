"""`ArrangePanel`: the ARRANGE mode's left-dock page.

Hosts the tools for spatial layout work: what granularity a click selects
("Selection scope"), the overlap-highlight behavior toggles ("Editing"), and
the version-snapshot history ("Versions"). Selection STYLING (color /
highlight) lives in Stylize instead (D3) -- Arrange only edits geometry +
interaction behavior, never per-nt visual style.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from .collapsible import CollapsibleSection, advanced_disclosure_label
from .options_panel import OptionsPanel

#: Arrange's own accent (matches `modes.MODE_META[EditorMode.ARRANGE].accent`);
#: a bare literal here avoids a `modes` import purely for one disclosure label.
_ACCENT = "#2bd4c2"


class ArrangePanel(QtWidgets.QWidget):
    """Grouped Arrange-mode controls: selection scope, editing, versions.

    Signals:
        granularityChanged: the "Selection scope" combo changed; emits the
            lowercase granularity string (``"residue"``/``"helix"``/
            ``"motif"``).
    """

    granularityChanged = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._sections: dict[str, CollapsibleSection] = {}
        self._form = QtWidgets.QVBoxLayout(self)
        self._form.setContentsMargins(8, 8, 8, 8)
        self._form.setSpacing(4)
        self.options_panel = OptionsPanel()
        self._build_scope_section()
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
