"""Named, built-in style presets for the Stylize panel (item 5).

Kept in its own module (not `style_panel.py`, already far over the project's
line budget -- see its module docstring). Each `NamedPreset` builds a FULL,
fresh `StylePreset` (view band + layout defaults + default fill) plus the
residue-numbering state that goes with the look -- numbering is not a
view-band key (see `main_window._on_numbering_changed`), so it has to travel
alongside the preset rather than inside it.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from PySide6 import QtWidgets

from rna_draw.gui.model import DEFAULT_VIEW
from rna_draw.style import StylePreset, default_preset


def _preset(view: dict, default_color: str = "e") -> Callable[[], StylePreset]:
    """A factory closure building a FRESH `StylePreset` for `view` each call.

    Fresh every call so picking a preset twice (or into two panels) never
    shares mutable state between the resulting presets.
    """

    def _build() -> StylePreset:
        preset = default_preset()
        preset.extra["view"] = {**DEFAULT_VIEW, **view}
        preset.layout_defaults.render_in_letters = True
        preset.default_color = default_color
        return preset

    return _build


@dataclass(frozen=True)
class NamedPreset:
    """One built-in preset: its whole view band + numbering state."""

    label: str
    build: Callable[[], StylePreset]
    show_numbers: bool = True
    number_interval: int = 10


NAMED_PRESETS: tuple[NamedPreset, ...] = (
    NamedPreset("Default", _preset({})),
    NamedPreset(
        "Publication",
        _preset(
            {
                "render_style": "letters",
                "letter_pct": 70,
                "backbone_pct": 60,
                "pair_pct": 60,
                "routed_pct": 60,
                "bond_gap_pct": 130,
                "render_type": "none",
                "letter_color": "#1a1a1a",
                "backbone_color": "#6b7280",
            }
        ),
    ),
    NamedPreset(
        "Presentation",
        _preset(
            {
                "render_style": "spheres",
                "sphere_pct": 100,
                "letter_pct": 100,
                "edge_pct": 150,
                "pair_pct": 180,
                "backbone_pct": 180,
                "routed_pct": 150,
                "render_type": "res_type",
            }
        ),
        show_numbers=False,
    ),
    NamedPreset(
        "RFview",
        _preset(
            {
                "render_style": "letters",
                "pair_style": "auto",
                "letter_pct": 100,
                "render_type": "res_type",
                "bond_gap_pct": 100,
            }
        ),
    ),
)

_BY_LABEL = {p.label: p for p in NAMED_PRESETS}


def preset_labels() -> list[str]:
    """Display labels, in the built-in order (for the combo box)."""
    return [p.label for p in NAMED_PRESETS]


def named_preset(label: str) -> NamedPreset | None:
    """The `NamedPreset` for `label`, or None if unrecognized."""
    return _BY_LABEL.get(label)


def build_preset_row(on_selected: Callable[[str], None]) -> QtWidgets.QWidget:
    """A "Preset: [combo]" row; calls `on_selected(label)` on a genuine pick.

    Starts on a non-preset placeholder so simply opening "Advanced" never
    silently overwrites the live preset.
    """
    row = QtWidgets.QWidget()
    h = QtWidgets.QHBoxLayout(row)
    h.setContentsMargins(0, 0, 0, 0)
    h.setSpacing(6)
    h.addWidget(QtWidgets.QLabel("Preset"))
    combo = QtWidgets.QComboBox()
    combo.addItem("Choose…")
    combo.addItems(preset_labels())
    combo.setSizePolicy(QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed)

    def _on_change(label: str) -> None:
        if label in _BY_LABEL:
            on_selected(label)

    combo.currentTextChanged.connect(_on_change)
    h.addWidget(combo, 1)
    return row


__all__ = ["NAMED_PRESETS", "NamedPreset", "build_preset_row", "named_preset", "preset_labels"]
