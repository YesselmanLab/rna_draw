"""`StyleWidgetsMixin`: the Stylize panel's small reusable widget factories.

Split out of `style_panel.py` (line budget -- see its module docstring):
`_group` (a folded `CollapsibleSection` + its `QFormLayout`), `_color_row`
(a `ColorButton` wired to a callback), `_vset` (a `key`-writing closure),
`_pct_slider` (a synced percentage slider + readout), `_combo` (an
expanding combobox), and `_segmented` (a row of exclusive `#segButton`s).
Every fold builder in `style_groups.py` composes its controls from just
these six primitives, so they are grouped together here rather than split
across two mixins.

Mirrors the `gui/model/` mixin pattern: methods typed `def _x(self:
StylePanelState) -> ...` under `TYPE_CHECKING` (`StylePanelState` is the
`_style_typing.py` `Protocol` stand-in -- see its docstring), mixed in at
runtime via `StylePanel(StyleGroupsMixin, StyleSyncMixin, StyleWidgetsMixin,
QtWidgets.QWidget)`.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import TYPE_CHECKING

from PySide6 import QtCore, QtWidgets

from .collapsible import CollapsibleSection
from .color_button import ColorButton

if TYPE_CHECKING:
    from ._style_typing import StylePanelState


class StyleWidgetsMixin:
    """The six small widget-factory helpers every fold builder composes from."""

    def _group(self: StylePanelState, title: str, expanded: bool = False) -> QtWidgets.QFormLayout:
        """A folded `CollapsibleSection` titled `title`, registered + mounted."""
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

    def _color_row(self: StylePanelState, on_change: Callable[[str], None]) -> ColorButton:
        """A `ColorButton` wired to `on_change` on a genuine pick."""
        btn = ColorButton()
        btn.colorChanged.connect(on_change)
        return btn

    def _vset(self: StylePanelState, key: str) -> Callable[[object], None]:
        """A change-handler that writes `key` into the view extras."""
        return lambda value: self._set_view(key, value)

    def _pct_slider(self: StylePanelState, key: str, lo: int, hi: int) -> QtWidgets.QWidget:
        """A horizontal % slider bound to `extra["view"][key]` with a live readout.

        Sizes are expressed as a PERCENT of a base default (100% = the
        default look); the slider writes the integer percent into the view
        extras and emits `visualChanged` live. The slider + its "NN%" label
        are registered so `_sync_sliders` can push the stored percent back
        without re-emitting. Range ``[lo, hi]`` in percent.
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

    def _combo(self: StylePanelState, items: list[str]) -> QtWidgets.QComboBox:
        """A combobox that expands to fill its field so long item text never clips."""
        cb = QtWidgets.QComboBox()
        cb.addItems(items)
        cb.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)
        cb.setMinimumContentsLength(10)
        return cb

    def _segmented(
        self: StylePanelState,
        options: list[tuple[str, object]],
        on_change: Callable[[object], None],
        read_fn: Callable[[], object],
    ) -> QtWidgets.QWidget:
        """A row of exclusive checkable `#segButton`s writing via `on_change`.

        `read_fn` reads back the CURRENT stored value so `_sync_segments`
        can check the matching button without emitting; the button map is
        registered in `self._segments`.
        """
        row_widget = QtWidgets.QWidget()
        row = QtWidgets.QHBoxLayout(row_widget)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(4)
        group = QtWidgets.QButtonGroup(row_widget)
        group.setExclusive(True)
        buttons: dict[object, QtWidgets.QPushButton] = {}
        for label, value in options:
            btn = QtWidgets.QPushButton(label)
            btn.setObjectName("segButton")
            btn.setCheckable(True)
            btn.clicked.connect(lambda _checked, v=value: on_change(v))
            group.addButton(btn)
            buttons[value] = btn
            row.addWidget(btn)
        self._segments.append((read_fn, buttons, group))
        return row_widget


__all__ = ["StyleWidgetsMixin"]
