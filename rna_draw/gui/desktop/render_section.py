"""`RenderSection`: the Stylize panel's pinned "Render" block.

The mockup's big `Spheres | Letters` segmented control ("the beautiful
buttons going back and forth") plus the Show-spheres / Show-letters / Show-
backbone toggles -- absorbed from the old "Render style"/"Letters" accordions
(spec §4). Pure widget + signals: `StylePanel` wires
`viewChanged`/`lettersToggled` into the live preset, exactly like every other
group.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

#: Display label -> stored `extra["view"]["render_style"]` value.
_STYLES: dict[str, str] = {"Spheres": "spheres", "Letters": "letters"}
_LABEL_FOR_VALUE = {v: k for k, v in _STYLES.items()}


class RenderSection(QtWidgets.QWidget):
    """The pinned Render block: render-style segments + show toggles.

    Signals:
        viewChanged: emits ``{"render_style", "show_spheres",
            "show_backbone"}`` on any genuine user edit (the view-band keys
            this section owns).
        lettersToggled: emits the new "Show letters" state -- a
            `StylePreset.layout_defaults` field, not a view-band key, so it
            is kept separate from `viewChanged`.
    """

    viewChanged = QtCore.Signal(dict)
    lettersToggled = QtCore.Signal(bool)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._loading = False
        self._render_style = "spheres"
        self._buttons: dict[str, QtWidgets.QPushButton] = {}
        self._build_ui()

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)

        heading = QtWidgets.QLabel("RENDER")
        heading.setObjectName("pinnedHeading")
        col.addWidget(heading)

        row = QtWidgets.QHBoxLayout()
        row.setSpacing(4)
        group = QtWidgets.QButtonGroup(self)
        group.setExclusive(True)
        for label in _STYLES:
            btn = QtWidgets.QPushButton(label)
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            btn.clicked.connect(lambda _checked, name=label: self._on_style_clicked(name))
            group.addButton(btn)
            self._buttons[label] = btn
            row.addWidget(btn)
        col.addLayout(row)

        # All 3 show-toggles sit on ONE row under the segments (they are peers,
        # and stacking them wasted lines and read as a column of unrelated
        # options).
        toggles = QtWidgets.QHBoxLayout()
        toggles.setSpacing(12)

        self.spheres_cb = QtWidgets.QCheckBox("Show spheres")
        self.spheres_cb.setChecked(True)
        self.spheres_cb.toggled.connect(self._emit_view)
        toggles.addWidget(self.spheres_cb)

        self.letters_cb = QtWidgets.QCheckBox("Show letters")
        self.letters_cb.toggled.connect(self._emit_letters)
        toggles.addWidget(self.letters_cb)

        # Item 4: a top-level "Show backbone" toggle, alongside spheres/
        # letters -- pairs/numbers/letters keep drawing when it is off.
        self.backbone_cb = QtWidgets.QCheckBox("Show backbone")
        self.backbone_cb.setChecked(True)
        self.backbone_cb.toggled.connect(self._emit_view)
        toggles.addWidget(self.backbone_cb)

        toggles.addStretch(1)
        col.addLayout(toggles)

        self._buttons["Spheres"].setChecked(True)

    # -- change handlers --------------------------------------------------

    def _on_style_clicked(self, label: str) -> None:
        if self._loading:
            return
        self._render_style = _STYLES[label]
        self._emit_view()

    def _emit_view(self, *_args: object) -> None:
        if self._loading:
            return
        self.viewChanged.emit(self.view_band())

    def _emit_letters(self, on: bool) -> None:
        if self._loading:
            return
        self.lettersToggled.emit(bool(on))

    # -- public API ---------------------------------------------------------

    def view_band(self) -> dict:
        """The view-band keys this section owns, ready for `set_view_values`."""
        return {
            "render_style": self._render_style,
            "show_spheres": self.spheres_cb.isChecked(),
            "show_backbone": self.backbone_cb.isChecked(),
        }

    def render_style(self) -> str:
        """The current render style value (``"spheres"`` or ``"letters"``)."""
        return self._render_style

    def _apply_render_style(self, value: str) -> None:
        """Set the segment state for `value` WITHOUT touching `_loading`."""
        self._render_style = value
        label = _LABEL_FOR_VALUE.get(value, "Spheres")
        for name, btn in self._buttons.items():
            btn.setChecked(name == label)

    def set_render_style(self, value: str) -> None:
        """Sync the checked segment to `value`, without emitting."""
        self._loading = True
        try:
            self._apply_render_style(value)
        finally:
            self._loading = False

    def set_values(self, view: dict, show_letters: bool) -> None:
        """Push `view`'s render knobs + the preset's letters flag, no emit."""
        self._loading = True
        try:
            self._apply_render_style(view.get("render_style", "spheres"))
            self.spheres_cb.setChecked(bool(view.get("show_spheres", True)))
            self.backbone_cb.setChecked(bool(view.get("show_backbone", True)))
            self.letters_cb.setChecked(bool(show_letters))
        finally:
            self._loading = False


__all__ = ["RenderSection"]
