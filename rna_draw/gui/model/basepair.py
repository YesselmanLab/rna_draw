"""Base-pair display-symbol taxonomy: quick picks + the Leontis-Westhof set.

THE HONEST LIMIT (read this first -- it shapes the whole module):

A true Leontis-Westhof pair TYPE is ``(edge_i, edge_j, cis|trans)``. Those
come from **3D structure analysis (DSSR / FR3D) or an annotation file** --
they are **NOT inferable from a dot-bracket**. rna_draw has only the
dot-bracket + the sequence, so:

* AUTO can only ever use base COMPOSITION -- GC ``=``, AU ``-``, GU ``o``
  (wobble, orientation unknown), anything else a filled dot (non-canonical,
  type unknown). See `AUTO_BY_BOND`.
* Everything beyond that is MANUAL (the user annotates a pair via the LW
  picker) or IMPORTED (a later 3D-annotation stage, out of scope here).
* `LWSymbol.inferable` is True ONLY for the composition-derived symbols;
  `resolve_pair_symbol` in AUTO mode is *structurally incapable* of
  returning a symbol with `edge_i`/`edge_j`/`orientation` set (see its
  docstring and `tests/test_basepair_symbols.py`'s honest-limit test).

`PairSymbol` values are a **persisted format** (they round-trip through
`.rnadoc.json` / `.rnastyle.json`): never rename a key, only add new ones.
"""

from __future__ import annotations

import enum
from dataclasses import dataclass


class Edge(enum.Enum):
    """A Leontis-Westhof interaction edge on one base of a pair."""

    WC = "wc"
    HOOGSTEEN = "hoogsteen"
    SUGAR = "sugar"


class Orientation(enum.Enum):
    """Glycosidic-bond orientation of a Leontis-Westhof pair type."""

    CIS = "cis"
    TRANS = "trans"


class Marker(enum.Enum):
    """Shape drawn at a rung marker position (see `pair_symbols.draw_pair_symbol`)."""

    NONE = "none"
    CIRCLE = "circle"
    SQUARE = "square"
    TRIANGLE = "triangle"


@dataclass(frozen=True)
class DrawSpec:
    """How a `PairSymbol` is actually drawn on the rung between two nucleotides.

    Args:
        lines: 1 (a single rung line) or 2 (a GC-style parallel double line).
        markers: () for none, (m,) for one marker at the rung midpoint, or
            (m_i, m_j) for two asymmetric markers -- `m_i` on the ``i`` side.
            Two-marker placement (1/3, 2/3 along the rung) is a rendering
            CHOICE, not the literal LW half-and-half glyph convention; it is
            unambiguous and matches the mockup's two-glyph picker rows.
        filled: Whether markers are drawn filled (cis-style) or open
            (trans-style). Independent of the picker `glyph` text -- see
            `AUTO_BY_BOND`'s docstring for why `gu_wobble` draws OPEN despite
            its filled-dot picker glyph.
    """

    lines: int
    markers: tuple[Marker, ...]
    filled: bool


@dataclass(frozen=True)
class LWSymbol:
    """One entry of the base-pair symbol taxonomy (a picker row + its glyph).

    Args:
        key: STABLE persisted id (the `PairSymbol` value) -- never rename.
        label: Full display label, verbatim from the mockup.
        glyph: The picker's short glyph column, verbatim from the mockup.
        group: ``"quick"`` (segmented-control pick) | ``"canonical"`` |
            ``"edge"`` (the two LW popover sections).
        edge_i: This pair's edge claim at index ``i``, or None (no claim).
        edge_j: This pair's edge claim at index ``j``, or None (no claim).
        orientation: The cis/trans claim, or None (no claim).
        inferable: True only for symbols derivable from base COMPOSITION
            alone (no edge, no orientation) -- see the module docstring.
        draw: The actual rung geometry (see `DrawSpec`).
    """

    key: str
    label: str
    glyph: str
    group: str
    edge_i: Edge | None
    edge_j: Edge | None
    orientation: Orientation | None
    inferable: bool
    draw: DrawSpec


class PairSymbol(str, enum.Enum):
    """Every base-pair display symbol's persisted key (`str` for easy JSON).

    ``large`` / ``circle`` / ``unknown`` are the segmented control's quick
    picks; the ``au_cis_wc``..``gu_wobble_trans`` four are the LW popover's
    "Canonical & wobble" section; the remaining twelve are its "Edge-to-edge"
    section. Exactly the mockup's set -- no bifurcated/water/single-H-bond
    entries (the user removed that section on purpose).
    """

    LARGE = "large"
    CIRCLE = "circle"
    LINE = "line"
    UNKNOWN = "unknown"
    AU_CIS_WC = "au_cis_wc"
    GC_CIS_WC = "gc_cis_wc"
    GU_WOBBLE = "gu_wobble"
    GU_WOBBLE_TRANS = "gu_wobble_trans"
    WW_CIS = "ww_cis"
    WW_TRANS = "ww_trans"
    WH_CIS = "wh_cis"
    WH_TRANS = "wh_trans"
    WS_CIS = "ws_cis"
    WS_TRANS = "ws_trans"
    HH_CIS = "hh_cis"
    HH_TRANS = "hh_trans"
    HS_CIS = "hs_cis"
    HS_TRANS = "hs_trans"
    SS_CIS = "ss_cis"
    SS_TRANS = "ss_trans"


_CIRCLE_1 = DrawSpec(lines=1, markers=(Marker.CIRCLE,), filled=True)
_OPEN_CIRCLE_1 = DrawSpec(lines=1, markers=(Marker.CIRCLE,), filled=False)

# The full taxonomy table, transcribed verbatim from the mockup's `lwmenu`
# (see `.claude/mockups/modes_interactive.html`) plus the 3 quick-only picks.
PAIR_SYMBOLS: dict[PairSymbol, LWSymbol] = {
    PairSymbol.LARGE: LWSymbol(
        "large",
        "Large (plain rung)",
        "—",
        "quick",
        None,
        None,
        None,
        True,
        DrawSpec(1, (), False),
    ),
    PairSymbol.CIRCLE: LWSymbol(
        "circle", "Circle", "○", "quick", None, None, None, True, _OPEN_CIRCLE_1
    ),
    PairSymbol.LINE: LWSymbol(
        # Geometrically identical DrawSpec to LARGE (a single plain rung, no
        # markers) but a DISTINCT symbol: `_build_pair_rungs`'s "large" branch
        # special-cases a full-length line that bypasses the pair-gap entirely
        # (today's exact zero-regression look), while "line" flows through the
        # normal gapped `Rung` path -- Style 1's thick bond, pulled back off
        # the residues (Stylize four-styles redesign, pass 1).
        "line",
        "Line (single rung)",
        "─",
        "quick",
        None,
        None,
        None,
        True,
        DrawSpec(1, (), False),
    ),
    PairSymbol.UNKNOWN: LWSymbol(
        "unknown",
        "Non-canonical · type unknown",
        "•",
        "quick",
        None,
        None,
        None,
        True,
        _CIRCLE_1,
    ),
    PairSymbol.AU_CIS_WC: LWSymbol(
        # edge_i/edge_j/orientation are None, NOT (WC, WC, CIS), even though
        # the label names the LW type most AU pairs turn out to be: this
        # entry is `inferable` (AUTO may return it), and an inferable entry
        # can never carry a claim the dot-bracket cannot support -- that
        # claim is only ever added by a MANUAL edge-group pick.
        "au_cis_wc",
        "AU · cis Watson–Crick",
        "—",
        "canonical",
        None,
        None,
        None,
        True,
        DrawSpec(1, (), False),
    ),
    PairSymbol.GC_CIS_WC: LWSymbol(
        # Same reasoning as `au_cis_wc` above: `inferable`, so no edge/orient claim.
        "gc_cis_wc",
        "GC · cis Watson–Crick",
        "═",
        "canonical",
        None,
        None,
        None,
        True,
        DrawSpec(2, (), False),
    ),
    PairSymbol.GU_WOBBLE: LWSymbol(
        # Orientation deliberately None: AUTO uses this symbol and AUTO may
        # never claim cis/trans. The picker glyph is the mockup's filled "*",
        # but the DRAWN marker stays OPEN (today's look, M-2) -- glyph text
        # and `draw` are independent.
        "gu_wobble",
        "GU wobble",
        "●",
        "canonical",
        None,
        None,
        None,
        True,
        _OPEN_CIRCLE_1,
    ),
    PairSymbol.GU_WOBBLE_TRANS: LWSymbol(
        "gu_wobble_trans",
        "GU wobble · trans",
        "○",
        "canonical",
        None,
        None,
        Orientation.TRANS,
        False,
        _OPEN_CIRCLE_1,
    ),
}

# Per-edge marker + glyph char (filled/open), reused to build the 12
# mechanical "edge-to-edge" rows below without repeating the same 8-arg
# `LWSymbol(...)` call twelve times (leanness: abstract the 3rd+ duplicate).
_EDGE_MARKER = {Edge.WC: Marker.CIRCLE, Edge.HOOGSTEEN: Marker.SQUARE, Edge.SUGAR: Marker.TRIANGLE}
_EDGE_GLYPH = {Edge.WC: ("●", "○"), Edge.HOOGSTEEN: ("■", "□"), Edge.SUGAR: ("▶", "▷")}

# (PairSymbol, label, edge_i, edge_j, orientation) for every "edge" row,
# verbatim from the mockup's `lwmenu` (glyph/marker/filled are derived).
_EDGE_ROWS: tuple[tuple[PairSymbol, str, Edge, Edge, Orientation], ...] = (
    (PairSymbol.WW_CIS, "WC / WC · cis", Edge.WC, Edge.WC, Orientation.CIS),
    (PairSymbol.WW_TRANS, "WC / WC · trans", Edge.WC, Edge.WC, Orientation.TRANS),
    (PairSymbol.WH_CIS, "WC / Hoogsteen · cis", Edge.WC, Edge.HOOGSTEEN, Orientation.CIS),
    (PairSymbol.WH_TRANS, "WC / Hoogsteen · trans", Edge.WC, Edge.HOOGSTEEN, Orientation.TRANS),
    (PairSymbol.WS_CIS, "WC / Sugar · cis", Edge.WC, Edge.SUGAR, Orientation.CIS),
    (PairSymbol.WS_TRANS, "WC / Sugar · trans", Edge.WC, Edge.SUGAR, Orientation.TRANS),
    (PairSymbol.HH_CIS, "Hoogsteen / Hoog · cis", Edge.HOOGSTEEN, Edge.HOOGSTEEN, Orientation.CIS),
    (
        PairSymbol.HH_TRANS,
        "Hoogsteen / Hoog · trans",
        Edge.HOOGSTEEN,
        Edge.HOOGSTEEN,
        Orientation.TRANS,
    ),
    (PairSymbol.HS_CIS, "Hoog / Sugar · cis", Edge.HOOGSTEEN, Edge.SUGAR, Orientation.CIS),
    (PairSymbol.HS_TRANS, "Hoog / Sugar · trans", Edge.HOOGSTEEN, Edge.SUGAR, Orientation.TRANS),
    (PairSymbol.SS_CIS, "Sugar / Sugar · cis", Edge.SUGAR, Edge.SUGAR, Orientation.CIS),
    (PairSymbol.SS_TRANS, "Sugar / Sugar · trans", Edge.SUGAR, Edge.SUGAR, Orientation.TRANS),
)


def _edge_row_symbol(
    key: PairSymbol, label: str, edge_i: Edge, edge_j: Edge, orient: Orientation
) -> LWSymbol:
    """Build one "edge-to-edge" `LWSymbol` from its (edge_i, edge_j, orientation)."""
    filled = orient is Orientation.CIS
    glyph_i = _EDGE_GLYPH[edge_i][0 if filled else 1]
    markers = (
        (_EDGE_MARKER[edge_i],)
        if edge_i is edge_j
        else (_EDGE_MARKER[edge_i], _EDGE_MARKER[edge_j])
    )
    glyph = glyph_i if edge_i is edge_j else glyph_i + _EDGE_GLYPH[edge_j][0 if filled else 1]
    return LWSymbol(
        key.value, label, glyph, "edge", edge_i, edge_j, orient, False, DrawSpec(1, markers, filled)
    )


PAIR_SYMBOLS.update(
    {key: _edge_row_symbol(key, label, ei, ej, orient) for key, label, ei, ej, orient in _EDGE_ROWS}
)

# THE HONEST LIMIT, ENFORCED STRUCTURALLY (not just documented): an
# `inferable` entry -- the only kind AUTO may ever return -- can NEVER carry
# an edge or orientation claim, because that claim needs 3D analysis a
# dot-bracket cannot provide. This runs at IMPORT time, so a future edit that
# violates it fails loudly (an `AssertionError` on `import basepair`), not
# just a test someone could delete.
assert all(
    entry.edge_i is None and entry.edge_j is None and entry.orientation is None
    for entry in PAIR_SYMBOLS.values()
    if entry.inferable
), "an `inferable` PairSymbol must never claim an edge or orientation"

#: The LW popover's section order + copy, verbatim from the mockup. Exactly
#: 4 canonical/wobble rows + 12 edge-to-edge rows -- NO bifurcated / water-
#: mediated / single-H-bond section (the user removed it on purpose).
LW_GROUPS: tuple[tuple[str, tuple[PairSymbol, ...]], ...] = (
    (
        "Canonical & wobble",
        (
            PairSymbol.AU_CIS_WC,
            PairSymbol.GC_CIS_WC,
            PairSymbol.GU_WOBBLE,
            PairSymbol.GU_WOBBLE_TRANS,
        ),
    ),
    (
        "Edge-to-edge  ○ WC · □ Hoogsteen · ▷ Sugar  (● cis / ○ trans)",
        (
            PairSymbol.WW_CIS,
            PairSymbol.WW_TRANS,
            PairSymbol.WH_CIS,
            PairSymbol.WH_TRANS,
            PairSymbol.WS_CIS,
            PairSymbol.WS_TRANS,
            PairSymbol.HH_CIS,
            PairSymbol.HH_TRANS,
            PairSymbol.HS_CIS,
            PairSymbol.HS_TRANS,
            PairSymbol.SS_CIS,
            PairSymbol.SS_TRANS,
        ),
    ),
)

#: `style._bond_type` output -> the AUTO symbol for that base COMPOSITION.
#: This is the ENTIRE inferable set -- AUTO never resolves to anything else.
AUTO_BY_BOND: dict[str, PairSymbol] = {
    "gc": PairSymbol.GC_CIS_WC,
    "au": PairSymbol.AU_CIS_WC,
    "gu": PairSymbol.GU_WOBBLE,
    "other": PairSymbol.UNKNOWN,
}


@dataclass(frozen=True)
class PairStyleContext:
    """The 3 style knobs `resolve_pair_symbol` needs (grouped for the <=4-param rule).

    Args:
        pair_style: ``"large" | "auto" | "circle" | "lw" | "classic" | "line"``
            (the quick-pick / popover choice, `DEFAULT_VIEW["pair_style"]`).
        lw_default: The document-default LW symbol key, used only when
            `pair_style == "lw"` (`DEFAULT_VIEW["pair_lw_default"]`).
        render_style: ``"spheres" | "letters"`` (`DEFAULT_VIEW["render_style"]``).
    """

    pair_style: str
    lw_default: str
    render_style: str


def resolve_pair_symbol(bond: str, override: str | None, ctx: PairStyleContext) -> PairSymbol:
    """Resolve one pair's drawn symbol -- the ONE precedence rule.

    Order: a per-pair override wins over everything; then an explicit LW
    document default; then the Large/Circle/Line quick picks; then CLASSIC
    (the VARNA/RNAcanvas ladder look, by base composition, in EITHER render
    style); then AUTO, which is the render-style-aware, ZERO-REGRESSION
    default -- `LINE` in the spheres style (a gapped rung, pixel-identical to
    the old full-length LARGE at the default gap but responsive to "Pair gap")
    and `AUTO_BY_BOND[bond]` in the letters style (today's typed composition
    symbol). Both AUTO and CLASSIC are *structurally incapable* of returning
    an edge/orientation-bearing symbol: every value on both of AUTO's return
    paths (`LARGE` and `AUTO_BY_BOND`'s values) has `inferable=True` and
    `edge_i=edge_j=orientation=None` (see `PAIR_SYMBOLS`) -- there is no code
    path here that could invent one.

    Args:
        bond: The pair's base-COMPOSITION classification (`style._bond_type`
            output: ``"gc" | "au" | "gu" | "other"``).
        override: A per-pair manual annotation (`PairSymbol` value), or None.
        ctx: The 3 resolution knobs (see `PairStyleContext`).

    Returns:
        The `PairSymbol` to draw for this pair.
    """
    if override is not None:
        return PairSymbol(override)
    if ctx.pair_style == "lw":
        return PairSymbol(ctx.lw_default)
    if ctx.pair_style == "large":
        return PairSymbol.LARGE
    if ctx.pair_style == "circle":
        return PairSymbol.CIRCLE
    if ctx.pair_style == "line":
        return PairSymbol.LINE
    if ctx.pair_style == "classic":
        # Unlike "auto", CLASSIC is never forced to LARGE in the spheres
        # style -- it is the whole point of the ladder look (GC =, AU -,
        # GU/other a dot) with opaque disks (Style 2's rfview look).
        return AUTO_BY_BOND.get(bond, PairSymbol.UNKNOWN)
    # "auto" (or any unrecognized value): the zero-regression default.
    # Spheres: LINE (a single gapped rung), NOT LARGE -- LINE honors the
    # "Pair gap" control while staying pixel-identical to the old full-length
    # LARGE at the default gap (the disks cover the shortened ends). LARGE
    # stays an explicit quick-pick for a true corner-to-corner line.
    if ctx.render_style != "letters":
        return PairSymbol.LINE
    return AUTO_BY_BOND.get(bond, PairSymbol.UNKNOWN)


def pair_key(i: int, j: int) -> str:
    """The normalized, JSON-safe persistence key for pair ``(i, j)`` (``"min-max"``)."""
    lo, hi = (i, j) if i < j else (j, i)
    return f"{lo}-{hi}"


def parse_pair_key(key: str) -> tuple[int, int] | None:
    """Parse a `pair_key` string back to ``(min, max)``, or None if malformed."""
    parts = key.split("-")
    if len(parts) != 2:
        return None
    try:
        a, b = int(parts[0]), int(parts[1])
    except ValueError:
        return None
    return (a, b) if a < b else (b, a)


__all__ = [
    "Edge",
    "Orientation",
    "Marker",
    "DrawSpec",
    "LWSymbol",
    "PairSymbol",
    "PAIR_SYMBOLS",
    "LW_GROUPS",
    "AUTO_BY_BOND",
    "PairStyleContext",
    "resolve_pair_symbol",
    "pair_key",
    "parse_pair_key",
]
