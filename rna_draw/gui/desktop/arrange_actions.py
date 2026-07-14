"""`ArrangeActions`: wires `ArrangePanel`'s signals to `EditorModel` + the view.

`main_window.py` (1026 lines) and `scene_view.py` (974 lines) already exceed
the >=300-line style budget; every new Arrange handler lives here instead,
following the codebase's existing undo pattern (`RnaGraphicsView.mouseMoveEvent`):
the FRONTEND pushes exactly one undo entry per user gesture, before calling
the model op -- the model itself never pushes.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6 import QtCore, QtGui

from .modes import EditorMode

if TYPE_CHECKING:
    from rna_draw.gui.model import EditorModel
    from rna_draw.gui.model.transform import Result

    from .arrange_panel import ArrangePanel
    from .main_window import MainWindow
    from .scene_view import RnaGraphicsView

#: Arrow direction -> engine-space UNIT delta (engine y is UP; the view flips
#: y for screen). Scaled by `EditorModel.nudge_step()` in `on_nudge`.
_DIRECTIONS: dict[str, tuple[float, float]] = {
    "up": (0.0, 1.0),
    "down": (0.0, -1.0),
    "left": (-1.0, 0.0),
    "right": (1.0, 0.0),
}

#: Arrow-key shortcuts for nudging the selection (one press = one undo entry;
#: see `_build_shortcuts`).
_ARROW_KEYS: dict[QtCore.Qt.Key, str] = {
    QtCore.Qt.Key.Key_Up: "up",
    QtCore.Qt.Key.Key_Down: "down",
    QtCore.Qt.Key.Key_Left: "left",
    QtCore.Qt.Key.Key_Right: "right",
}


class ArrangeActions(QtCore.QObject):
    """Owns the Move&rotate + Layout-template undo pushes, view refresh, and
    the honest status readout; also arms the arrow-key nudge shortcuts.
    """

    def __init__(self, window: MainWindow, panel: ArrangePanel, view: RnaGraphicsView) -> None:
        super().__init__(window)
        self._window = window
        self._panel = panel
        self._view = view
        panel.flipRequested.connect(self.on_flip)
        panel.flipDrawingRequested.connect(self.on_flip_drawing)
        panel.resetRequested.connect(self.on_reset)
        panel.nudgeRequested.connect(self.on_nudge)
        panel.templateChanged.connect(self.on_template)
        panel.fitRequested.connect(self.on_fit)
        panel.relayoutRequested.connect(self.on_relayout)
        self._build_shortcuts()

    def _model(self) -> EditorModel | None:
        return self._window._model

    def _apply(self, result: Result) -> None:
        """Refresh the view + status bar from a committed op's honest verdict."""
        self._view.restyle()
        self._window._on_overlap(result.flagged, len(result.overlaps))
        self.sync_capabilities()

    def on_flip(self) -> None:
        """Mirror the selection (gated: a no-op unless `can_flip()`)."""
        model = self._model()
        if model is None or not model.can_flip():
            return
        model.push_undo()
        self._apply(model.flip_selection())

    def on_flip_drawing(self) -> None:
        """Mirror the whole drawing (always available)."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        self._apply(model.flip_drawing())

    def on_nudge(self, direction: str) -> None:
        """Fine-move the selection by one nudge step in `direction`."""
        model = self._model()
        if model is None or direction not in _DIRECTIONS:
            return
        ux, uy = _DIRECTIONS[direction]
        step = model.nudge_step()
        model.push_undo()
        self._apply(model.nudge_selection(ux * step, uy * step))

    def on_reset(self) -> None:
        """Restore the selection to its baseline pose (a no-op unless `can_reset()`)."""
        model = self._model()
        if model is None or not model.can_reset():
            return
        model.push_undo()
        self._apply(model.reset_selection())

    def on_template(self, name: str) -> None:
        """Rotate the whole drawing onto the chosen template's axis."""
        model = self._model()
        if model is None:
            return
        model.push_undo()
        self._apply(model.orient_layout(name))

    def on_fit(self) -> None:
        """Fit the view to the drawing -- purely visual: no model, no undo."""
        self._view.fit()

    def on_relayout(self) -> None:
        """Apply the panel's staged geometry, re-run layout, re-apply the template.

        node_r/primary_space/pair_space are staged on the panel's spinboxes
        (never-silently-rescaling B3: nothing moves until this click); the
        live `StylePreset` object is the Stylize panel's (`MainWindow._panel`
        -- the single source of truth `EditorModel.set_style`/`relayout`
        already read from), so writing the staged values there before
        `relayout` keeps Stylize's own visual knobs on that same preset
        untouched.
        """
        model = self._model()
        if model is None:
            return
        preset = self._window._panel.preset()
        ld = preset.layout_defaults
        ld.node_r = self._panel.node_r()
        ld.primary_space = self._panel.primary_space()
        ld.pair_space = self._panel.pair_space()
        model.push_undo()
        model.relayout(preset)
        result = model.orient_layout(self._panel.template())
        self._view.set_model(model)
        self._window._refresh_engine_label()
        self._window._on_overlap(result.flagged, len(result.overlaps))
        self.sync_capabilities()

    def sync_capabilities(self) -> None:
        """Refresh the panel's Flip/Nudge/Reset enablement from the model."""
        model = self._model()
        if model is None:
            self._panel.set_capabilities(False, False, False)
            return
        self._panel.set_capabilities(model.can_flip(), bool(model.sel_indices), model.can_reset())

    def _build_shortcuts(self) -> None:
        """Arrow-key nudge shortcuts, ARRANGE-mode-and-selection gated.

        `setAutoRepeat(False)`: a held key must fire exactly once, not flood
        the 100-entry undo history with an auto-repeat stream.
        """
        for key, direction in _ARROW_KEYS.items():
            shortcut = QtGui.QShortcut(QtGui.QKeySequence(key), self._window)
            shortcut.setAutoRepeat(False)
            shortcut.activated.connect(lambda d=direction: self._on_shortcut_nudge(d))

    def _on_shortcut_nudge(self, direction: str) -> None:
        model = self._model()
        if model is None or self._window._mode_controller.current is not EditorMode.ARRANGE:
            return
        if not model.sel_indices:
            return
        self.on_nudge(direction)


__all__ = ["ArrangeActions"]
