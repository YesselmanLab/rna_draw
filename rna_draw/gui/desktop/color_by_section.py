"""`ColorBySection`: the Stylize panel's pinned "Color by" block.

The mockup's `None | Base | Paired | Data` segmented control (absorbed from
the old "Color scheme" accordion, spec §4). Choosing **Data** unfolds the
existing `DataOverlaySection` (the SHAPE/DMS loader) INLINE, right under the
segments, instead of it living in its own permanent section -- the section
is HOSTED here, not rebuilt; `MainWindow` keeps its `self._data_overlay`
reference pointed at this same instance.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from .data_overlay import DataOverlaySection

#: Display label -> `extra["view"]["render_type"]` value ("Data" carries no
#: render-type of its own; it toggles `data_overlay` instead, see `view_band`).
_RENDER_TYPE_FOR: dict[str, str] = {
    "None": "none",
    "Base": "res_type",
    "Paired": "paired",
    "Data": "none",
}
_LABELS: tuple[str, ...] = ("None", "Base", "Paired", "Data")


class ColorBySection(QtWidgets.QWidget):
    """The pinned Color-by block: 4-way segments + the inline data loader.

    Signals:
        viewChanged: emits ``{"render_type", "data_overlay"}`` on a segment
            click (the `DataOverlaySection` it hosts emits its OWN
            `viewChanged`, wired separately by `MainWindow` -- unchanged).
    """

    viewChanged = QtCore.Signal(dict)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._loading = False
        self._buttons: dict[str, QtWidgets.QPushButton] = {}
        self.data_overlay = DataOverlaySection()
        self._build_ui()

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)

        heading = QtWidgets.QLabel("COLOR BY")
        heading.setObjectName("pinnedHeading")
        col.addWidget(heading)

        row = QtWidgets.QHBoxLayout()
        row.setSpacing(4)
        group = QtWidgets.QButtonGroup(self)
        group.setExclusive(True)
        for label in _LABELS:
            btn = QtWidgets.QPushButton(label)
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            btn.clicked.connect(lambda _checked, name=label: self._on_clicked(name))
            group.addButton(btn)
            self._buttons[label] = btn
            row.addWidget(btn)
        col.addLayout(row)
        col.addWidget(self.data_overlay)

        self._buttons["None"].setChecked(True)
        self.data_overlay.setVisible(False)

    # -- change handlers --------------------------------------------------

    def _on_clicked(self, label: str) -> None:
        if self._loading:
            return
        self.data_overlay.setVisible(label == "Data")
        self.viewChanged.emit(self.view_band(label))

    # -- public API -----------------------------------------------------

    def active_label(self) -> str:
        """The currently-checked segment's label."""
        return next((label for label, btn in self._buttons.items() if btn.isChecked()), "None")

    def view_band(self, label: str | None = None) -> dict:
        """``{"render_type", "data_overlay"}`` for `label` (default: active)."""
        label = label or self.active_label()
        return {"render_type": _RENDER_TYPE_FOR[label], "data_overlay": label == "Data"}

    def set_values(self, view: dict) -> None:
        """Sync the segments + the data loader's visibility from `view` (no emit)."""
        self._loading = True
        try:
            label = self._label_for(view)
            for name, btn in self._buttons.items():
                btn.setChecked(name == label)
            self.data_overlay.setVisible(label == "Data")
        finally:
            self._loading = False

    @staticmethod
    def _label_for(view: dict) -> str:
        if view.get("data_overlay"):
            return "Data"
        render_type = view.get("render_type", "none")
        for label, value in _RENDER_TYPE_FOR.items():
            if label != "Data" and value == render_type:
                return label
        return "None"


__all__ = ["ColorBySection"]
