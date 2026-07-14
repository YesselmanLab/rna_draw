"""`DataOverlaySection`: the Stylize page's "Data / SHAPE overlay" controls.

Load a reactivity file, toggle the overlay, and tune its palette/clamp/
ignore-restype knobs -- the desktop half of the reactivity stage-2 plan (the
LOADER, `rna_draw.reactivity`, is the actual feature; this is a thin front
end over it). Purely a widget + signals: it holds no `EditorModel` reference
and never touches geometry. `MainWindow` wires `loadRequested` to
`EditorModel.load_reactivity_file` and `viewChanged` to
`StylePanel.set_view_values`.
"""

from __future__ import annotations

import matplotlib
from PySide6 import QtCore, QtGui, QtWidgets

#: Reds first -- the SHAPE/DMS field convention, and rna_draw's default.
_DATA_PALETTES = ["Reds", "viridis", "plasma", "inferno", "magma", "cividis", "coolwarm"]

#: The default reactivity colormap (also `DEFAULT_VIEW["data_palette"]`).
DEFAULT_DATA_PALETTE = _DATA_PALETTES[0]

# Number of gradient stops sampled from the matplotlib colormap for the
# legend bar -- enough to look continuous without repainting per-pixel.
_GRADIENT_STOPS = 64


class GradientBar(QtWidgets.QWidget):
    """A horizontal legend bar: the chosen colormap sampled at 64 stops."""

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._palette_name = DEFAULT_DATA_PALETTE
        self.setFixedHeight(16)
        self.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )

    def set_palette(self, name: str) -> None:
        """Adopt a new colormap NAME and repaint; falls back to the default."""
        try:
            matplotlib.colormaps[name]
        except KeyError:
            name = DEFAULT_DATA_PALETTE
        self._palette_name = name
        self.update()

    def paintEvent(self, event: QtGui.QPaintEvent) -> None:  # noqa: N802 (Qt override)
        """Paint the colormap as a `QLinearGradient` across the widget's width."""
        painter = QtGui.QPainter(self)
        gradient = QtGui.QLinearGradient(0, 0, self.width(), 0)
        cmap = matplotlib.colormaps[self._palette_name]
        for stop in range(_GRADIENT_STOPS):
            frac = stop / (_GRADIENT_STOPS - 1)
            r, g, b, _a = cmap(frac)
            gradient.setColorAt(frac, QtGui.QColor.fromRgbF(r, g, b))
        painter.fillRect(self.rect(), gradient)
        painter.end()


class DataOverlaySection(QtWidgets.QWidget):
    """ "Data / SHAPE overlay": load, toggle, and tune a reactivity overlay.

    Signals:
        loadRequested: the user picked a file to load; emits its path.
        viewChanged: a display knob changed; emits the FULL data-view band
            (`{"data_overlay", "data_palette", "data_vmin", "data_vmax",
            "data_ignore_restype"}`) for `StylePanel.set_view_values`.
    """

    loadRequested = QtCore.Signal(str)
    viewChanged = QtCore.Signal(dict)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._auto_range = True
        self._build_ui()
        self.set_loaded(False, "")

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(6, 4, 6, 8)
        col.setSpacing(6)

        load_row = QtWidgets.QHBoxLayout()
        self.load_btn = QtWidgets.QPushButton("Load…")
        self.load_btn.clicked.connect(self._pick_file)
        self.status_label = QtWidgets.QLabel("no data loaded")
        self.status_label.setStyleSheet("color:#7a828d; font-style:italic;")
        load_row.addWidget(self.load_btn)
        load_row.addWidget(self.status_label, 1)
        col.addLayout(load_row)

        self.overlay_cb = QtWidgets.QCheckBox("Overlay")
        self.overlay_cb.toggled.connect(self._emit_view)
        col.addWidget(self.overlay_cb)

        form = QtWidgets.QFormLayout()
        form.setContentsMargins(0, 0, 0, 0)
        form.setSpacing(6)
        self.palette_cb = QtWidgets.QComboBox()
        self.palette_cb.addItems(_DATA_PALETTES)
        self.palette_cb.currentTextChanged.connect(self._on_palette_changed)
        form.addRow("Palette", self.palette_cb)

        self.auto_cb = QtWidgets.QCheckBox("Auto")
        self.auto_cb.setChecked(True)
        self.auto_cb.toggled.connect(self._on_auto_toggled)
        form.addRow("", self.auto_cb)
        self.vmin_sp = self._range_spin(self._emit_view)
        form.addRow("vmin", self.vmin_sp)
        self.vmax_sp = self._range_spin(self._emit_view)
        form.addRow("vmax", self.vmax_sp)

        self.ignore_gu_cb = QtWidgets.QCheckBox("Ignore G/U (DMS)")
        self.ignore_gu_cb.toggled.connect(self._emit_view)
        form.addRow("", self.ignore_gu_cb)
        col.addLayout(form)

        self.gradient = GradientBar()
        col.addWidget(self.gradient)
        legend_row = QtWidgets.QHBoxLayout()
        self.vmin_label = QtWidgets.QLabel("0.0")
        self.vmax_label = QtWidgets.QLabel("1.0")
        legend_row.addWidget(self.vmin_label)
        legend_row.addStretch(1)
        legend_row.addWidget(self.vmax_label)
        col.addLayout(legend_row)
        self._sync_range_enabled()

    def _range_spin(self, on_change) -> QtWidgets.QDoubleSpinBox:
        sp = QtWidgets.QDoubleSpinBox()
        sp.setRange(-1e6, 1e6)
        sp.setDecimals(3)
        sp.setSingleStep(0.1)
        sp.valueChanged.connect(on_change)
        return sp

    # -- public API (MainWindow drives these) ----------------------------

    def set_loaded(self, loaded: bool, status: str) -> None:
        """Reflect the model's load state: enable the toggle, show `status`."""
        self.overlay_cb.setEnabled(loaded)
        if not loaded:
            self.overlay_cb.setChecked(False)
        self.status_label.setText(status or "no data loaded")

    def set_range(self, vmin: float, vmax: float) -> None:
        """Push the data's own min/max into the spin boxes + legend labels."""
        self.vmin_sp.blockSignals(True)
        self.vmax_sp.blockSignals(True)
        self.vmin_sp.setValue(vmin)
        self.vmax_sp.setValue(vmax)
        self.vmin_sp.blockSignals(False)
        self.vmax_sp.blockSignals(False)
        self.vmin_label.setText(f"{vmin:.2f}")
        self.vmax_label.setText(f"{vmax:.2f}")

    def view_band(self) -> dict:
        """The current data-view band, ready for `StylePanel.set_view_values`."""
        return {
            "data_overlay": self.overlay_cb.isChecked(),
            "data_palette": self.palette_cb.currentText(),
            "data_vmin": None if self._auto_range else self.vmin_sp.value(),
            "data_vmax": None if self._auto_range else self.vmax_sp.value(),
            "data_ignore_restype": "GU" if self.ignore_gu_cb.isChecked() else "",
        }

    # -- handlers ---------------------------------------------------------

    def _pick_file(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(
            self,
            "Load reactivity data",
            "",
            "Reactivity data (*.shape *.map *.txt *.csv *.tsv *.dat);;All files (*)",
        )
        if path:
            self.loadRequested.emit(path)

    def _on_palette_changed(self, name: str) -> None:
        self.gradient.set_palette(name)
        self._emit_view()

    def _on_auto_toggled(self, on: bool) -> None:
        self._auto_range = bool(on)
        self._sync_range_enabled()
        self._emit_view()

    def _sync_range_enabled(self) -> None:
        self.vmin_sp.setEnabled(not self._auto_range)
        self.vmax_sp.setEnabled(not self._auto_range)

    def _emit_view(self, *_args) -> None:
        self.viewChanged.emit(self.view_band())


__all__ = ["DataOverlaySection", "GradientBar"]
