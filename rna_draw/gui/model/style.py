"""Visual styling: palette resolution, view knobs, per-region overrides.

Free functions resolve a `StylePreset` to the scene's style dict;
`StyleMixin` owns the palette/preset/override mutators (never geometry).
"""

from __future__ import annotations

import copy
from typing import TYPE_CHECKING

from rna_draw.document import Document
from rna_draw.parameters import RenderType
from rna_draw.scene import _rgb_to_hex

# Absolute import: the EXTERNAL `rna_draw.style` module, not this local one.
from rna_draw.style import StylePreset

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState

# Render-type selector strings (panel + preset.extra["render_type"]) mapped to
# the colorer's `RenderType` enum. "none" means "no scheme -> default fill".
RENDER_TYPES = {"none": None, "res_type": RenderType.RES_TYPE, "paired": RenderType.PAIRED}

# Base (100%) reference values for the percentage sliders in the style panel.
# 100% reproduces the historical default look; `view_style` multiplies each base
# by its stored percent so the scene values below are byte-identical to before
# when every slider sits at 100%.
_BASE_EDGE_WIDTH = 1.0
_BASE_PAIR_WIDTH = 1.6
_BASE_CROSSING_WIDTH = 1.6
_BASE_ROUTED_WIDTH = 1.6
_BASE_BACKBONE_WIDTH = 2.0

# Non-geometry visual knobs that have no home in the canonical `StylePreset`
# fields. They are carried in `preset.extra["view"]` so they round-trip through
# `.rnastyle.json` save/load (via the preset's `extra` merge) without inventing
# a new file format. Sizes are stored as PERCENTAGES of the base defaults above
# (100% = the historical look); `view_style` converts them to concrete widths /
# scales. `sphere_scale` is a LIVE DISPLAY scale on the drawn disk radius only --
# it never touches the layout node_r the overlap checker gates on.
DEFAULT_VIEW = {
    # A blank/"" background means "no override" -- the canvas follows the
    # active theme (Stylize redesign item 5). Any concrete ``#rrggbb`` (an
    # explicit user pick, INCLUDING pure white) is a real, settable fill
    # honored by both the live view and export -- unlike the old scheme,
    # where "#ffffff" itself meant "unset" and a chosen white silently did
    # nothing.
    "background": "",
    "backbone_color": "#8a8f98",
    "backbone_style": "solid",  # solid | dash | dot (item 4)
    "nt_edge_color": "#2b2f36",
    "letter_color": "#101418",
    "pair_line_style": "solid",  # solid | dash | dot -- NESTED pairs (item 4)
    "routed_style": "dash",  # solid | dash | dot
    "render_type": "none",  # none | res_type | paired
    # Overall render STYLE (extensible string): "spheres" = the classic
    # disk/backbone/pair look; "letters" = the RFview-style colored-letters mode
    # (letters, gapped backbone, typed pair symbols). Display-only; add more
    # style strings here as they are implemented.
    "render_style": "spheres",  # spheres | letters
    "data_palette": "Reds",  # SHAPE/DMS colormap; Reds is the field convention
    # Data / SHAPE overlay (Stylize panel, reactivity stage-2). The VALUES
    # themselves live on the model (`ReactivityMixin`), not here -- these are
    # just the display knobs, so they round-trip through `.rnastyle.json`
    # even though the loaded data does not (see the reactivity plan's
    # Non-goals). `data_vmin`/`data_vmax` of `None` means "auto from the data".
    "data_overlay": False,
    "data_vmin": None,
    "data_vmax": None,
    "data_ignore_restype": "",  # e.g. "GU" to skip coloring G/U for DMS
    # Percentage size sliders (100% = base default). Display-only, no relayout.
    # `sphere_pct`'s 100% is both the default AND the maximum (spheres exactly
    # touching, per their layout spacing) -- see item 1 of the Stylize
    # followups; the slider only ever goes DOWN from there, like `letter_pct`.
    "sphere_pct": 100,  # drawn disk radius as % of layout node_r
    "letter_pct": 100,  # letter font size as % (maps to letter_scale)
    "edge_pct": 100,  # nucleotide outline width
    "pair_pct": 100,  # base-pair line width
    "backbone_pct": 100,  # backbone line width
    "routed_pct": 100,  # PK routed line width
    # LETTERS-mode connector end-gap (item 3): independent of `letter_pct` --
    # the glyph only acts as a MINIMUM clearance floor, never the driver. See
    # `scene_view._BASE_BOND_GAP_FRAC` / `_end_gap`.
    "bond_gap_pct": 100,
    # Base-pair RUNG end-gap (item 3 of the Stylize redesign): independent of
    # `bond_gap_pct`, which now governs the LETTERS-mode BACKBONE only. Scales
    # the disk-touch gap in the SPHERES style and the glyph-clearance gap in
    # LETTERS -- so the ladder rung can be tuned (and defaults SHORTER, i.e. a
    # LONGER visible rung) without also stretching the backbone.
    "pair_gap_pct": 100,
    "show_spheres": True,  # draw the nucleotide disks at all
    "show_backbone": True,  # draw the backbone path at all (item 4)
    "show_pairs": True,  # draw base-pair rungs/symbols (+ PK routed lines) at all
    # Base-pair SYMBOL style (display-only; see `basepair.resolve_pair_symbol`).
    # "auto" is the ZERO-REGRESSION default: it resolves to today's plain rung
    # in the spheres style and today's typed composition symbol in letters --
    # byte-identical to what the editor draws without this feature. "classic"
    # is the VARNA/RNAcanvas ladder look (GC =, AU -, GU/other a dot) in
    # EITHER render style -- unlike "auto", never forced to a plain rung in
    # spheres (Styles 2 & 3 use it). "line" is a SINGLE line for
    # every pair (no =/-/o, no ladder) -- Style 1's thick, pulled-back bond
    # (Stylize four-styles redesign, pass 1).
    "pair_style": "auto",  # large | auto | circle | lw | classic | line
    "pair_lw_default": "ww_cis",  # document-default LW symbol when pair_style=="lw"
    # Letter typeface (Stylize four-styles redesign, pass 1). Display-only;
    # resolved into a `QFont` by `render_common._apply_letter_font`, shared by
    # both letter-drawing paths (the spheres-overlay label + the letters-mode
    # glyph) so the two never diverge in how they read these two keys.
    "letter_font": "sans",  # sans | mono
    "letter_bold": True,
    # The FIRST residue's displayed number (VARNA-style numbering). Default 1
    # reproduces today's exact labels; a non-1 start renumbers a domain/slice
    # of a larger RNA correctly instead of always counting from 1 -- a real
    # correctness fix, not just a preference. See `EditorModel._numbers`.
    "number_start": 1,
}


def resolved_view(preset: StylePreset) -> dict:
    """`DEFAULT_VIEW` overlaid with `preset.extra["view"]` (every key present).

    Shared by `_recompute_colors`, `DocumentIOMixin.to_document`, and
    `ReactivityMixin._overlay_data` -- the same merge, so it is a named
    helper rather than three copies of the same dict comprehension.
    """
    return {**DEFAULT_VIEW, **preset.extra.get("view", {})}


def _bond_type(a: str, b: str) -> str:
    """Classify a base pair by its two bases into a drawn ``bond`` type.

    Normalizes ``T -> U`` and uppercases; returns one of ``"gc"`` ({G,C}),
    ``"au"`` ({A,U}), ``"gu"`` ({G,U}), or ``"other"`` (any non-canonical
    combination, or a blank/unknown base at either position). Purely a
    display classification -- it drives which pair SYMBOL the letters render
    style draws (=, -, wobble, LW placeholder); it never affects geometry.
    """
    a = (a or "").upper().replace("T", "U").strip()
    b = (b or "").upper().replace("T", "U").strip()
    if a not in ("A", "C", "G", "U") or b not in ("A", "C", "G", "U"):
        return "other"
    pair = {a, b}
    if pair == {"G", "C"}:
        return "gc"
    if pair == {"A", "U"}:
        return "au"
    if pair == {"G", "U"}:
        return "gu"
    return "other"


def _resolve_rgb(value, palette: dict) -> list[float]:
    """Resolve a color spec to an ``[r, g, b]`` 0..1 triple.

    Accepts a ``#rrggbb`` hex string, a single-letter palette key (looked up
    in ``palette``), or an existing ``[r, g, b]`` triple.
    """
    if isinstance(value, str):
        if value.startswith("#") and len(value) >= 7:
            v = value.lstrip("#")
            return [int(v[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]
        if value in palette:
            return list(palette[value])
    elif isinstance(value, (list, tuple)) and len(value) >= 3:
        return [float(c) for c in value[:3]]
    return [0.588, 0.588, 0.588]


def _resolve_color(value, palette: dict) -> str:
    """Resolve a color spec (hex, palette key, or rgb triple) to ``#rrggbb``."""
    return _rgb_to_hex(_resolve_rgb(value, palette))


def view_style(preset: StylePreset) -> dict:
    """Resolve a `StylePreset` into the flat, Qt-free style dict the scene carries.

    Every color is a ``#rrggbb`` string and every size a float, so the value
    is pure data (no toolkit types) and lands directly in `Scene`'s ``style``
    block. Connector colors are resolved through the preset palette (a
    single-letter key) or taken verbatim if the panel wrote a hex string.
    """
    view = dict(DEFAULT_VIEW)
    view.update(preset.extra.get("view", {}))
    palette = preset.palette
    ld = preset.layout_defaults
    cc = preset.connector_colors

    def _pct(key: str) -> float:
        """Stored percentage for `key` as a 0..1+ multiplier (100 -> 1.0)."""
        return float(view.get(key, 100)) / 100.0

    return {
        "background": view["background"],
        "backbone_color": view["backbone_color"],
        "backbone_width": _BASE_BACKBONE_WIDTH * _pct("backbone_pct"),
        "backbone_style": view["backbone_style"],
        "default_fill": _resolve_color(preset.default_color, palette),
        "nt_edge_color": view["nt_edge_color"],
        "nt_edge_width": _BASE_EDGE_WIDTH * _pct("edge_pct"),
        "show_letters": bool(ld.render_in_letters),
        "show_spheres": bool(view.get("show_spheres", True)),
        "show_backbone": bool(view.get("show_backbone", True)),
        "show_pairs": bool(view.get("show_pairs", True)),
        # Live DISPLAY scale on the drawn disk radius only (not a relayout): the
        # scene draws node_r * sphere_scale, decoupled from the layout node_r the
        # overlap checker gates on. A big visual sphere may look overlapping while
        # the layout is clean -- that is cosmetic and correct.
        "sphere_scale": _pct("sphere_pct"),
        "letter_scale": _pct("letter_pct"),
        "letter_color": view["letter_color"],
        "pair_color": _resolve_color(cc.get("nested_pair", "e"), palette),
        "pair_width": _BASE_PAIR_WIDTH * _pct("pair_pct"),
        "pair_line_style": view["pair_line_style"],
        "crossing_color": _resolve_color(cc.get("pk_connector", "o"), palette),
        "crossing_width": _BASE_CROSSING_WIDTH,
        "routed_color": _resolve_color(cc.get("pk_line", "r"), palette),
        "routed_width": _BASE_ROUTED_WIDTH * _pct("routed_pct"),
        "routed_style": view["routed_style"],
        # LETTERS-mode BACKBONE end-gap scale (item 3); see DEFAULT_VIEW's
        # `bond_gap_pct` docstring.
        "bond_gap_scale": _pct("bond_gap_pct"),
        # Base-pair RUNG end-gap scale (item 3), decoupled from the backbone
        # gap above; see DEFAULT_VIEW's `pair_gap_pct` docstring.
        "pair_gap_scale": _pct("pair_gap_pct"),
        # Overall render style ("spheres" | "letters"); a plain string so more
        # styles can be added without touching the value model.
        "render_style": view.get("render_style", "spheres"),
        # Base-pair symbol style + document-default LW pick (see `basepair.py`);
        # carried through so a test can assert the round trip via `scene()`.
        "pair_style": view.get("pair_style", "auto"),
        "pair_lw_default": view.get("pair_lw_default", "ww_cis"),
        # Letter typeface + numbering start (see `DEFAULT_VIEW`'s docstrings);
        # carried through so a test can assert the round trip via `scene()`.
        "letter_font": view.get("letter_font", "sans"),
        "letter_bold": bool(view.get("letter_bold", True)),
        "number_start": int(str(view.get("number_start", 1))),
    }


class StyleMixin:
    """`EditorModel` mixin: palette/preset, sequence labels, per-nt overrides."""

    @property
    def preset(self: ModelState) -> StylePreset:
        """The live `StylePreset` driving this model's rendering."""
        return self._preset

    def set_style(self: ModelState, preset: StylePreset) -> None:
        """Adopt a new style preset and recompute per-residue fills.

        This is a pure VISUAL update: it never touches coordinates, so it
        cannot introduce an overlap (nothing to re-check). GEOMETRY changes
        (node_r, spacing) must go through `relayout`, never here -- silently
        rescaling stored coordinates is the B3 violation this split avoids.
        Node radius shown on disks stays at the layout's gated `node_r`, so a
        bigger-disk request is a relayout, not a here-and-now resize.

        The preset is DEEP-COPIED so the model never aliases the style panel's
        live preset object. Without this, the panel mutates its view dict in
        place before emitting, which would mutate the model too -- so
        `push_undo` (fired on that emit) would snapshot the already-edited
        state and undo would be a no-op. Copying keeps model and panel
        independent, so the pre-edit state survives for undo.
        """
        self._preset = copy.deepcopy(preset)
        self._recompute_colors()

    def restyle(self: ModelState) -> None:
        """Recompute fills from the current preset (after mutating it in place)."""
        self._recompute_colors()

    def _recompute_colors(self: ModelState) -> None:
        """Recompute per-residue RGB fills via the shared colorer + preset palette.

        Reuses `colorer.Colorer.get_rgb_colors` verbatim -- the same
        `color_str > data > render_type > default` precedence the library
        uses everywhere -- so this never forks the coloring logic. The preset
        palette is applied by scoping the colorer's module `COLORS` table to
        the preset's palette for the duration of the call (restype/paired
        schemes read that table), then restoring it.

        A loaded reactivity overlay (`ReactivityMixin._overlay_data`) WINS
        over a render-type scheme when both are set -- `render_type` is
        forced to `None` in that case so the colorer never sees both (it
        raises if it does).
        """
        n = len(self._x)
        if n == 0:
            self._colors = None
            return
        from rna_draw import colorer as _colorer

        preset = self._preset
        view = resolved_view(preset)
        data = self._overlay_data()
        scheme = view.get("render_type", "none")
        render_type = None if data is not None else RENDER_TYPES.get(scheme)
        # colorer needs seq/ss of matching length; synthesize placeholders when
        # absent (labels still come from the real seq, so this only feeds color).
        seq = self._seq if self._seq is not None else "N" * n
        ss = self._ss if self._ss is not None else "." * n
        default_rgb = _resolve_rgb(preset.default_color, preset.palette)

        saved = dict(_colorer.COLORS)
        try:
            for key, rgb in preset.palette.items():
                if len(key) == 1:
                    _colorer.COLORS[key] = list(rgb)
            self._colors = _colorer.Colorer().get_rgb_colors(
                seq, ss, data=data, render_type=render_type, default_color=default_rgb
            )
        finally:
            _colorer.COLORS.clear()
            _colorer.COLORS.update(saved)

    def set_sequence(self: ModelState, seq: str) -> str:
        """Update the per-nucleotide sequence labels WITHOUT moving coordinates.

        Pure relabel/recolor: the geometry is untouched (no relayout, no
        re-check needed -- letters and fills can never introduce an overlap).
        The sequence is uppercased, whitespace-stripped, then padded with
        spaces or truncated so its length matches the structure's; a
        human-readable note is returned when that adjustment happened (empty
        string otherwise) so the caller can surface it non-blockingly.

        When a non-empty sequence is applied, letters are turned on so the
        labels are visible; the scene fills are recomputed so an active
        ``res_type``/``paired`` scheme repaints from the new sequence.

        Args:
            seq: The raw sequence text (any letters kept; case-normalized).

        Returns:
            A note string describing any length adjustment, or ``""``.
        """
        n = len(self._x)
        cleaned = "".join(ch for ch in (seq or "").upper() if not ch.isspace())
        note = ""
        if n and len(cleaned) != n:
            note = (
                f"sequence length {len(cleaned)} != structure length {n}; "
                f"{'truncated' if len(cleaned) > n else 'padded'} to fit"
            )
            cleaned = cleaned[:n] if len(cleaned) > n else cleaned + " " * (n - len(cleaned))
        self._seq: str | None = cleaned
        if cleaned.strip():
            self._preset.layout_defaults.render_in_letters = True
        self._recompute_colors()
        return note

    def apply_color_to_selection(self: ModelState, hex_color: str) -> None:
        """Recolor every currently-selected nucleotide with ``hex_color``.

        Sets a per-nt color OVERRIDE for each index in `sel_indices`. The
        override wins over the scheme/style fill in `scene()` (highest
        precedence); it is layered on top of the colorer output, never forking
        the coloring logic. Purely visual -- no coordinate is touched, so there
        is nothing to re-check (the never-silent contract is unaffected).
        """
        for i in self._sel_indices:
            self._color_overrides[int(i)] = hex_color

    def clear_color_on_selection(self: ModelState) -> None:
        """Drop any color override on the currently-selected nucleotides.

        Those nts revert to their scheme/style fill (the colorer output).
        """
        for i in self._sel_indices:
            self._color_overrides.pop(int(i), None)

    def clear_all_overrides(self: ModelState) -> None:
        """Remove every per-nt color override (whole structure)."""
        self._color_overrides: dict[int, str] = {}

    def highlight_selection(self: ModelState, hex_color: str) -> None:
        """Highlight the selected region -- ONE color per nucleotide, never stacked.

        A nucleotide may belong to at most ONE highlight group. Re-highlighting a
        residue that is already highlighted MOVES it to the new group rather than
        layering a second translucent region over the first: stacked regions
        muddy each other's color and stop meaning anything, and "what color is
        this residue?" must have exactly one answer.

        So the selected indices are first REMOVED from every existing group (any
        group left empty is dropped), and only then added as the new group.
        No-op when nothing is selected.
        """
        if not self._sel_indices:
            return
        claimed = set(self._sel_indices)
        kept: list[dict] = []
        for hl in self._highlights:
            remaining = [i for i in hl.get("indices", []) if i not in claimed]
            if remaining:
                kept.append({**hl, "indices": remaining})
        kept.append({"indices": sorted(claimed), "color": hex_color})
        self._highlights = kept

    def clear_highlights(self: ModelState) -> None:
        """Remove every persistent highlight."""
        self._highlights: list[dict] = []

    def remove_highlight(self: ModelState, index: int) -> None:
        """Remove the highlight at ``index`` in insertion order (no-op if out of range)."""
        if 0 <= index < len(self._highlights):
            del self._highlights[index]

    @property
    def color_overrides(self: ModelState) -> dict[int, str]:
        """A copy of the per-nt color overrides (index -> ``#rrggbb``)."""
        return dict(self._color_overrides)

    @property
    def highlights(self: ModelState) -> list[dict]:
        """A copy of the persistent highlights (``{indices, color}``)."""
        return [{"indices": list(h["indices"]), "color": h["color"]} for h in self._highlights]

    def _restore_region_styling(self: ModelState, doc: Document) -> None:
        """Restore color overrides + highlights from a Document's `extra` band."""
        self._color_overrides = {}
        for key, value in (doc.extra.get("color_overrides") or {}).items():
            try:
                self._color_overrides[int(key)] = str(value)
            except (TypeError, ValueError):
                continue
        self._highlights = []
        for h in doc.extra.get("highlights") or []:
            try:
                indices = [int(i) for i in h.get("indices", [])]
            except (TypeError, ValueError, AttributeError):
                continue
            self._highlights.append({"indices": indices, "color": str(h.get("color", "#ffff00"))})
