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


def _preset(
    view: dict,
    default_color: str = "e",
    palette: dict[str, list[float]] | None = None,
) -> Callable[[], StylePreset]:
    """A factory closure building a FRESH `StylePreset` for `view` each call.

    Fresh every call so picking a preset twice (or into two panels) never
    shares mutable state between the resulting presets. `palette` overrides
    a few single-letter `colorer.COLORS` keys IN THIS PRESET ONLY (never the
    global palette) -- used by "Classic" to darken the `res_type` fills just
    enough that its white letters stay readable.
    """

    def _build() -> StylePreset:
        preset = default_preset()
        preset.extra["view"] = {**DEFAULT_VIEW, **view}
        preset.layout_defaults.render_in_letters = True
        preset.default_color = default_color
        if palette:
            preset.palette.update(palette)
        return preset

    return _build


#: `res_type` fills darkened just enough for WHITE bold letters to stay
#: readable on top -- the DEFAULT `colorer.COLORS` "r"/"g"/"b"/"y" (G/C/U/A)
#: are bright/pastel and were tuned for the ORIGINAL dark-on-fill letters, not
#: the "Classic" preset's white ones. Scoped to this preset only (`_preset`'s
#: `palette` arg); the global default palette is untouched.
_CLASSIC_PALETTE: dict[str, list[float]] = {
    "r": [168 / 255, 50 / 255, 50 / 255],  # G -- darker red
    "g": [20 / 255, 82 / 255, 44 / 255],  # C -- darker green
    "b": [22 / 255, 74 / 255, 133 / 255],  # U -- darker blue
    "y": [92 / 255, 67 / 255, 5 / 255],  # A -- darker gold
    "e": [74 / 255, 78 / 255, 84 / 255],  # blank/N fallback -- darker gray
}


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
    NamedPreset(
        "Classic",
        # The classic VARNA/RNAcanvas look: opaque, base-colored spheres with
        # bold WHITE letters, a clean base-pair ladder (GC =, AU -, non-
        # canonical a dot -- `pair_style: "classic"`, item 3's longer rung),
        # a solid dark backbone, and a true white canvas (item 5).
        _preset(
            {
                "render_style": "spheres",
                "show_spheres": True,
                "show_backbone": True,
                "sphere_pct": 100,
                "letter_pct": 100,
                "letter_color": "#ffffff",
                "render_type": "res_type",
                "nt_edge_color": "#1a1a1a",
                "edge_pct": 100,
                "backbone_color": "#1a1a1a",
                "backbone_pct": 130,
                "pair_style": "classic",
                "background": "#ffffff",
            },
            palette=_CLASSIC_PALETTE,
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
