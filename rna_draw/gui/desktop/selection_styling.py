"""`SelectionStylingSection`: the Stylize page's per-region styling controls.

Per-region styling: recolor the current selection or add a highlight halo
(D3 -- this lives on STYLIZE, not Arrange, so the flow "select in Arrange ->
switch to Stylize -> color it" works). Purely a widget + signals -- it holds
no `EditorModel` reference; `MainWindow` wires the signals to the model
mutations (push_undo + apply + restyle) and calls `refresh` after any
selection change or mode switch to Stylize.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from .style_panel import ColorButton


class SelectionStylingSection(QtWidgets.QWidget):
    """Recolor / highlight / clear controls over the CURRENT selection.

    Signals:
        colorRequested: "Color selection" clicked; emits the swatch hex.
        highlightRequested: "Highlight selection" clicked; emits the swatch hex.
        clearColorRequested: "Clear color" clicked.
        clearHighlightsRequested: "Clear highlights" clicked.
    """

    colorRequested = QtCore.Signal(str)
    highlightRequested = QtCore.Signal(str)
    clearColorRequested = QtCore.Signal()
    clearHighlightsRequested = QtCore.Signal()

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)

        self.readout = QtWidgets.QLabel("No selection")
        self.readout.setStyleSheet("color:#7a828d; font-style:italic;")
        col.addWidget(self.readout)

        self.color_btn = ColorButton("#e5484d")
        self.color_btn.setToolTip("Color to paint the selected nucleotides")
        color_apply = self._apply_row(
            col,
            self.color_btn,
            "Color selection",
            "Recolor the selected nucleotides (overrides the scheme)",
            lambda: self.colorRequested.emit(self.color_btn.color()),
        )

        self.highlight_btn = ColorButton("#ffd300")
        self.highlight_btn.setToolTip("Halo color for the highlighted region")
        hl_apply = self._apply_row(
            col,
            self.highlight_btn,
            "Highlight selection",
            "Add a persistent translucent halo over the selected region",
            lambda: self.highlightRequested.emit(self.highlight_btn.color()),
        )

        clear_color = self._plain_button(
            "Clear color",
            "Revert the selected nucleotides to the scheme color",
            self.clearColorRequested.emit,
        )
        clear_hl = self._plain_button(
            "Clear highlights",
            "Remove every highlight halo",
            self.clearHighlightsRequested.emit,
        )
        clear_row = QtWidgets.QWidget()
        clear_lay = QtWidgets.QHBoxLayout(clear_row)
        clear_lay.setContentsMargins(0, 0, 0, 0)
        clear_lay.setSpacing(6)
        clear_lay.addWidget(clear_color)
        clear_lay.addWidget(clear_hl)
        col.addWidget(clear_row)

        # Widgets that only make sense with a live selection.
        self.apply_widgets = [color_apply, hl_apply, clear_color]

    def _apply_row(
        self,
        col: QtWidgets.QVBoxLayout,
        swatch: ColorButton,
        label: str,
        tip: str,
        on_click,
    ) -> QtWidgets.QPushButton:
        """A swatch + apply-button row, appended to `col`; returns the button."""
        row = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(row)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)
        apply_btn = QtWidgets.QPushButton(label)
        apply_btn.setToolTip(tip)
        apply_btn.clicked.connect(on_click)
        lay.addWidget(swatch)
        lay.addWidget(apply_btn, 1)
        col.addWidget(row)
        return apply_btn

    def _plain_button(self, label: str, tip: str, on_click) -> QtWidgets.QPushButton:
        btn = QtWidgets.QPushButton(label)
        btn.setToolTip(tip)
        btn.clicked.connect(on_click)
        return btn

    def refresh(self, has_selection: bool, count: int, kind: str) -> None:
        """Update the readout + apply-widget enablement from the selection."""
        for w in self.apply_widgets:
            w.setEnabled(has_selection)
        if has_selection:
            self.readout.setText(f"{count} nt selected ({kind})")
        else:
            self.readout.setText("No selection")


__all__ = ["SelectionStylingSection"]
