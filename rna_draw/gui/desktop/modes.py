"""Editor-wide MODE state: the three top-level modes (Stylize / Arrange / Build).

`EditorMode` is the enum `MainWindow` switches between; `ModeMeta` records
each mode's display info + the canvas-interaction spec (rotate/box-select/
residue-drag/style-only flags). `ModeController` owns which mode is CURRENT
and emits `modeChanged` on a real switch. Pure Qt (`QObject` for the signal
only) -- no model/view imports, so it is testable in isolation.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass

from PySide6 import QtCore


class EditorMode(enum.Enum):
    """The three non-interchangeable top-level editor modes."""

    STYLIZE = "stylize"
    ARRANGE = "arrange"
    BUILD = "build"


@dataclass(frozen=True)
class ModeMeta:
    """Display + canvas-interaction spec for one `EditorMode`.

    Args:
        key: Stable string key (matches `EditorMode.value`).
        title: Display label on the mode switch + panel header.
        role: Short lowercase tagline for the panel header / tooltip (e.g.
            ``"arrange the layout"``).
        accent: Hex accent color for the active segment + this mode's page.
        hint: The persistent status-bar affordance for THIS mode. Must describe
            only gestures the mode actually allows -- e.g. Stylize must not say
            "drag to rotate", because its clicks are select-for-style only.
        allow_rotate: Whether grabbing a selected helix arms drag-to-rotate.
        allow_box_select: Whether an empty-space drag starts a marquee.
        allow_residue_drag: Whether a residue-granularity click arms a
            free-form drag.
        select_for_style_only: Whether a click must only ever select (for
            styling) and never arm a geometry gesture -- defensive: normally
            implied already by the two drag flags being False, but kept
            explicit so `scene_view._select_at` can assert it directly
            rather than relying on flag combinations alone.
        allow_pair_select: Whether a click on a base-pair RUNG (between two
            already-drawn nucleotides) selects that PAIR (see
            `EditorModel.select_pair`) -- True for Stylize only, so a helix
            drag near a rung in Arrange is completely untouched.
        unified_select: Whether a nucleotide click resolves through
            `EditorModel.click_select` (replace/widen/Shift-toggle -- see
            `gui.model.scope.ScopeMixin`) instead of `select_at(granularity)`.
            True for Stylize ONLY; Arrange/Build keep the granularity combo
            untouched (`scene_view.RnaGraphicsView._select_at`).
    """

    key: str
    title: str
    role: str
    accent: str
    hint: str
    allow_rotate: bool
    allow_box_select: bool
    allow_residue_drag: bool
    select_for_style_only: bool
    allow_pair_select: bool = False
    unified_select: bool = False


MODE_META: dict[EditorMode, ModeMeta] = {
    EditorMode.STYLIZE: ModeMeta(
        key="stylize",
        title="Stylize",
        role="style & present",
        accent="#3aa0ff",
        hint="Click to select, click again to widen; Shift-click adds; drag to box-select.",
        allow_rotate=False,
        allow_box_select=True,
        allow_residue_drag=False,
        select_for_style_only=True,
        allow_pair_select=True,
        unified_select=True,
    ),
    EditorMode.ARRANGE: ModeMeta(
        key="arrange",
        title="Arrange",
        role="arrange the layout",
        accent="#2bd4c2",
        # Kept SHORT: the status bar truncates. It must also stay true at every
        # selection scope -- rotate only fires at Helix scope, free-drag only at
        # Residue scope, so the hint names both rather than promising either
        # unconditionally. (The fuller Flip/Nudge/Reset copy lives in the panel.)
        hint="Drag a helix to rotate it about its junction; drag a residue to move it.",
        allow_rotate=True,
        allow_box_select=True,
        allow_residue_drag=True,
        select_for_style_only=False,
        allow_pair_select=False,
    ),
    EditorMode.BUILD: ModeMeta(
        key="build",
        title="Build",
        role="change the molecule",
        accent="#f0a94c",
        hint="Enter a structure and sequence, then press Draw. Refold never runs on its own.",
        allow_rotate=False,
        allow_box_select=False,
        allow_residue_drag=False,
        select_for_style_only=False,
        allow_pair_select=False,
    ),
}

#: Left-to-right order the mode switch AND the dock's page stack both use.
MODE_ORDER: tuple[EditorMode, ...] = (
    EditorMode.BUILD,
    EditorMode.ARRANGE,
    EditorMode.STYLIZE,
)


class ModeController(QtCore.QObject):
    """Holds the single CURRENT `EditorMode` and emits on a real change.

    Signals:
        modeChanged: emits the new `EditorMode` when `set_mode` actually
            changes it (re-setting the same mode is a silent no-op).
    """

    modeChanged = QtCore.Signal(object)

    def __init__(self, parent: QtCore.QObject | None = None) -> None:
        super().__init__(parent)
        self.current: EditorMode = EditorMode.BUILD  # default landing mode (build first)

    def set_mode(self, mode: EditorMode) -> None:
        """Adopt `mode`, emitting `modeChanged` only if it actually changed."""
        if mode == self.current:
            return
        self.current = mode
        self.modeChanged.emit(mode)


def soft_rgba(hex_color: str, alpha: float) -> str:
    """A ``rgba(r, g, b, a)`` string for `hex_color` at `alpha` (0..1).

    Used for the mode switch's + panel accents' subtle translucent fill, so
    it reads correctly over either theme's panel background.
    """
    hex_color = hex_color.lstrip("#")
    r = int(hex_color[0:2], 16)
    g = int(hex_color[2:4], 16)
    b = int(hex_color[4:6], 16)
    return f"rgba({r}, {g}, {b}, {alpha})"


__all__ = ["EditorMode", "ModeMeta", "MODE_META", "MODE_ORDER", "ModeController", "soft_rgba"]
