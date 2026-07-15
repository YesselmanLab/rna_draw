"""Named, built-in style presets: the Stylize panel's four one-click styles.

Kept in its own module (not `style_panel.py`, already far over the project's
line budget -- see its module docstring). Each `NamedPreset` builds a FULL,
fresh `StylePreset` (view band + layout defaults + default fill) plus the
residue-numbering state that goes with the look -- numbering is not a
view-band key (see `main_window._on_numbering_changed`), so it has to travel
alongside the preset rather than inside it.

The four presets below (Style 1..4) are the Stylize four-styles redesign's
whole point: the mockup's `STYLES` object (`.claude/mockups/stylize_styles.
html`), translated into this app's view-band vocabulary. Each sets ONLY the
four element groups a style is defined by (Circles/Letters/Backbone/Pairing)
-- `render_type` stays `"none"` on Styles 1-2 so "Color by" persists across
picking them; Styles 3-4 explicitly carry `res_type` per the user's own call
(the color IS the letters/backbone in those two looks).
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import TYPE_CHECKING

from rna_draw.gui.model import DEFAULT_VIEW
from rna_draw.style import StylePreset, default_preset

if TYPE_CHECKING:
    from rna_draw.gui.model import EditorModel


def _preset(
    view: dict,
    default_color: str = "e",
    show_letters: bool = True,
) -> Callable[[], StylePreset]:
    """A factory closure building a FRESH `StylePreset` for `view` each call.

    Fresh every call so picking a preset twice (or into two panels) never
    shares mutable state between the resulting presets. `show_letters` sets
    `layout_defaults.render_in_letters` -- confusingly named in the persisted
    schema (a P1-era holdover), it is what `view_style` actually reads for
    the scene's `show_letters` flag (NOT a `DEFAULT_VIEW` key); Style 4 is
    the one preset that turns it off.
    """

    def _build() -> StylePreset:
        preset = default_preset()
        preset.extra["view"] = {**DEFAULT_VIEW, **view}
        preset.layout_defaults.render_in_letters = show_letters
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
    NamedPreset(
        # 1) ORIGINAL: circles nearly touching (hide the backbone), a single
        # THICK pair line pulled back off the residues, letters inside.
        "Style 1",
        _preset(
            {
                "render_style": "spheres",
                "show_spheres": True,
                "sphere_pct": 96,
                "nt_edge_color": "#20261f",
                "edge_pct": 120,
                "letter_color": "#101418",
                "letter_bold": True,
                "show_backbone": True,
                "backbone_pct": 120,
                "pair_style": "line",
                "pair_pct": 250,
                "pair_gap_pct": 140,
                "render_type": "none",
            },
            default_color="#9aa0a6",
        ),
    ),
    NamedPreset(
        # 2) RFVIEW: smaller spheres with visible gaps (backbone shows
        # through), longer bonds (a small pair gap), typed =/-/o symbols.
        "Style 2",
        _preset(
            {
                "render_style": "spheres",
                "show_spheres": True,
                "sphere_pct": 64,
                "nt_edge_color": "#20261f",
                "edge_pct": 130,
                "letter_color": "#101418",
                "letter_bold": True,
                "letter_pct": 70,
                "show_backbone": True,
                "pair_style": "classic",
                "pair_gap_pct": 20,
                "render_type": "none",
            },
            default_color="#cfd3d8",
        ),
    ),
    NamedPreset(
        # 3) LETTERS, no backbone: no circles, BIG letters (that closes the
        # gaps), typed =/-/o symbols; the color is IN the letters (res_type).
        # 155 (not the slider's max of 200) is the largest value that still
        # reads cleanly on the DEMO layout's ~28-unit residue spacing --
        # picked by rendering 120/140/155/165/170/200 and looking: 200 piles
        # adjacent glyphs into an illegible blob (a helix's G/G/G/G merges
        # into one shape) and swallows the typed pair symbols; 155 closes the
        # gaps (glyphs touch/slightly overlap, "big letters" per the mockup)
        # while every glyph -- and every =/-/o rung -- stays individually
        # legible (see Stylize Style-3 follow-up defect 1).
        "Style 3",
        _preset(
            {
                "render_style": "letters",
                "show_spheres": False,
                "show_backbone": False,
                "letter_pct": 155,
                "letter_bold": True,
                "pair_style": "classic",
                "render_type": "res_type",
            }
        ),
    ),
    NamedPreset(
        # 4) BACKBONE + PAIR LINES: the trace colored by base plus a line per
        # pair, the pair lines behind the colored backbone. No letters/spheres.
        "Style 4",
        _preset(
            {
                "render_style": "spheres",
                "show_spheres": False,
                "show_backbone": True,
                "backbone_pct": 275,
                "pair_style": "line",
                "pair_pct": 160,
                "render_type": "res_type",
            },
            show_letters=False,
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


def preset_scenes(model: EditorModel) -> dict[str, dict]:
    """Each built-in preset's scene dict, rendered on `model`'s CURRENT structure.

    Swaps `model.set_style` (a pure visual update, `StyleMixin.set_style` --
    no geometry, no signals) to each `NamedPreset` in turn, captures
    `model.scene()`, then restores the ORIGINAL preset in a `finally` so a
    thumbnail render never leaves the live model on the wrong style. Used
    only to build the Style gallery's cropped preview thumbnails.
    """
    original = model.preset
    scenes: dict[str, dict] = {}
    try:
        for entry in NAMED_PRESETS:
            model.set_style(entry.build())
            scenes[entry.label] = model.scene()
    finally:
        model.set_style(original)
    return scenes


__all__ = ["NAMED_PRESETS", "NamedPreset", "named_preset", "preset_labels", "preset_scenes"]
