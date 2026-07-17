"""RFview-style "Letters" render path: glyphs, gapped backbone, typed rungs.

Split out of `scene_view.py` (which is already far over the project's line
budget) as free functions taking the target `QGraphicsScene` explicitly,
mirroring the existing `highlight.py`/`pair_symbols.py` convention. The one
public entry point is `build_letters`; everything else is a private
implementation detail of it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from PySide6 import QtCore, QtGui, QtWidgets

from .highlight import add_overlap_halo, add_selection_region
from .pair_symbols import Rung, RungStyle, draw_pair_symbol
from .render_common import (
    BACKBONE,
    CROSSING,
    PAIR,
    _apply_letter_font,
    _color,
    _line_style,
    _rung_color,
)

#: The smallest fraction of a connector's RAW (glyph-to-glyph) length that
#: gap-capping is ever allowed to consume, however tight the spacing or
#: however big the font -- see `_capped_gap`. Proportional (not a flat pixel
#: stub) so it scales with the connector itself: a typed pair symbol (a
#: `=`/`-`/`o`) needs real, visible length to read as its shape rather than a
#: dot, not just "some nonzero pixels" -- Stylize Style 3 follow-up defect 2.
_MIN_VISIBLE_FRAC = 0.45

#: Base (100%) letters-mode BACKBONE connector end-gap, as a fraction of
#: `node_r`. Tuned so `bond_gap_pct == 100` reproduces the historical look at
#: the default (== max) letter size -- see item 3 of the Stylize followups: the
#: gap used to be DERIVED from the measured glyph, coupling bond length to
#: letter size; it is now an explicit, independent control, with the glyph
#: acting only as a floor (`_end_gap`) so a letter never sits on a bond.
#: Measured (bold, node_r=10) glyph half-extents run up to ~17.5px at the max
#: (100%) letter size, so 2.1 * node_r (=21 at node_r=10) clears that floor
#: with a small margin -- keeping the control decoupled across the FULL
#: letter-size range, not just below it.
_BASE_BOND_GAP_FRAC = 2.1

#: Base (100%) letters-mode base-pair RUNG end-gap, as a fraction of `node_r`.
#: DECOUPLED from `_BASE_BOND_GAP_FRAC` (Stylize redesign item 3 -- the pair
#: ladder used to share the backbone's gap, which left rungs looking stubby
#: since letters have no opaque disk to hide the extra clearance under).
#: Deliberately smaller than the backbone's so the ladder reads as a proper
#: ladder rung reaching close to both glyphs, while `_end_gap`'s glyph floor
#: still guarantees it never touches the letter itself.
_BASE_PAIR_GAP_FRAC = 1.15

#: Fraction of a glyph's measured half-DIAGONAL used to size the LETTERS-mode
#: selection region. The half-diagonal fully contains the letter's bounding box
#: (corners included), so a constant-width sweep at that radius reads as baggy
#: -- letters do not fill their bbox corners, and perpendicular to a vertical
#: helix the extra width is very visible. ~0.72 pulls the band in to hug the
#: letters (the "shrink it when the circles are hidden" ask) while still
#: clearing each glyph.
_SEL_GLYPH_FRAC = 0.72


def _capped_gap(gap: float, distance: float) -> float:
    """`gap`, capped so BOTH ends together can never fully consume `distance`.

    Bigger letters (item 1's default-is-the-max change) mean bigger measured
    glyphs, and a glyph-sized gap at EACH end of a short connector (a tight
    backbone step, or two directly bonded residues) can exceed the distance
    between them -- `draw_pair_symbol`/`_gapped_line` then draw NOTHING
    (silently dropping the backbone segment) or draw a near-invisible sliver
    (dropping a typed pair symbol in all but name -- Style 3 follow-up defect
    2). Capping each end at half of `distance`'s reserved portion (`1 -
    _MIN_VISIBLE_FRAC`) guarantees at least `_MIN_VISIBLE_FRAC` of `distance`
    always survives to draw: the symbol WINS over the gap when the two
    conflict, however big the glyphs pushing the gap out get.
    """
    reserved = max(0.0, distance * (1.0 - _MIN_VISIBLE_FRAC))
    return min(gap, reserved / 2.0)


def _end_gap(bond_gap: float, glyph_r: float, margin: float) -> float:
    """One connector tip's end-gap: the explicit `bond_gap` (item 3's
    decoupled length control), floored by the glyph's own footprint (plus a
    small clearance `margin`) so a bond never draws through the letter it is
    supposed to stop short of.
    """
    return max(bond_gap, glyph_r + margin)


@dataclass
class _LetterStyle:
    """Resolved LETTERS-style bits `build_letters` needs (bundles `build`'s locals)."""

    default_fill: str
    letter_scale: float
    backbone_col: QtGui.QColor
    backbone_w: float
    backbone_pen_style: QtCore.Qt.PenStyle
    pair_col: QtGui.QColor
    pair_w: float
    crossing_col: QtGui.QColor
    crossing_w: float
    pair_pen_style: QtCore.Qt.PenStyle
    bond_gap: float
    pair_gap: float
    show_backbone: bool
    show_pairs: bool
    letter_font: str
    letter_bold: bool


def _parse_letter_style(style: dict, node_r: float) -> _LetterStyle:
    """Resolve the scene's `style` dict into `_LetterStyle` for `node_r`.

    Mirrors the parsing `scene_view.build`/`_build_pair_rungs` already do for
    the SPHERES style; `bond_gap` (backbone) and `pair_gap` (rungs) are item
    3's explicit, letter-size-independent, and now MUTUALLY DECOUPLED
    connector lengths (see `_BASE_BOND_GAP_FRAC` / `_BASE_PAIR_GAP_FRAC`).
    """
    bond_gap_scale = float(style.get("bond_gap_scale", 1.0))
    pair_gap_scale = float(style.get("pair_gap_scale", 1.0))
    return _LetterStyle(
        default_fill=style.get("default_fill", "#9aa0a6"),
        letter_scale=float(style.get("letter_scale", 1.0)),
        backbone_col=_color(style.get("backbone_color", ""), BACKBONE),
        backbone_w=float(style.get("backbone_width", 2.0)),
        backbone_pen_style=_line_style(style, "backbone_style"),
        pair_col=_color(style.get("pair_color", ""), PAIR),
        pair_w=float(style.get("pair_width", 1.6)),
        crossing_col=_color(style.get("crossing_color", ""), CROSSING),
        crossing_w=float(style.get("crossing_width", 1.6)),
        pair_pen_style=_line_style(style, "pair_line_style"),
        bond_gap=node_r * _BASE_BOND_GAP_FRAC * bond_gap_scale,
        pair_gap=node_r * _BASE_PAIR_GAP_FRAC * pair_gap_scale,
        show_backbone=bool(style.get("show_backbone", True)),
        show_pairs=bool(style.get("show_pairs", True)),
        letter_font=str(style.get("letter_font", "sans")),
        letter_bold=bool(style.get("letter_bold", True)),
    )


def build_letters(
    scene: QtWidgets.QGraphicsScene,
    node_r: float,
    nts: list[dict],
    pos: list[QtCore.QPointF],
    centers: dict[int, QtCore.QPointF],
    scene_dict: dict,
    style: dict,
    selected_set: set[int],
    overlaps: set[int],
) -> list[float]:
    """Render `scene_dict` as RFview-style COLORED LETTERS (no disks) onto `scene`.

    Each nucleotide is its letter, colored by its OWN resolved ``fill``
    (never overridden by selection/overlap -- same invariant as the disks);
    a blank-sequence position becomes a small dot. Overlap is drawn as a
    per-glyph halo (opaque glyphs, so per-glyph still reads fine); selection
    is ONE merged teal REGION over the whole selected set (see
    `highlight.add_selection_region`) -- a per-glyph ring collided into an
    unreadable tangle once the letters doubled in size, since adjacent glyphs
    sit only ~2*node_r apart. The backbone is a thin line drawn only BETWEEN
    the letters (shortened at both ends so it stops clear of each glyph), and
    each base pair is a TYPE symbol keyed off its ``bond`` (=, -, wobble, LW
    placeholder). Letters sit on top (zvalue 1); backbone/pairs/selection are
    drawn below.

    Returns:
        `glyph_r`: each nt's measured half-extent (index-aligned with `pos`),
        so the caller can size the highlight regions off the GLYPHS rather
        than the invisible layout disk.
    """
    ls = _parse_letter_style(style, node_r)
    glyph_r = _draw_letter_glyphs(scene, node_r, nts, pos, ls)

    # Overlap halo, still PER-GLYPH (opaque glyphs read fine with one each):
    # the mark uses the LARGER of the measured glyph radius and a floor tied
    # to the node radius (a very narrow glyph, e.g. "I", still gets a mark).
    for idx in overlaps:
        if 0 <= idx < len(pos):
            add_overlap_halo(scene, pos[idx], max(glyph_r[idx], node_r * 0.6))

    # Selection: ONE merged region over the whole selected set, not a ring
    # per glyph -- adjacent glyphs are only ~2*node_r apart, and a per-glyph
    # ring collides into an unreadable tangle. Sized off the LARGEST selected
    # glyph's footprint so the band clears every member, not just the
    # average one.
    if selected_set:
        # No disks to hug when circles are hidden, so size the band off the
        # GLYPHS, tightly. `glyph_r` is the bbox half-DIAGONAL, which
        # over-widens a constant-width sweep (most visibly perpendicular to a
        # vertical helix); `_SEL_GLYPH_FRAC` pulls it in to hug the letters, and
        # the floor is glyph-relative (not the sphere-sized `node_r * 0.6` that
        # made the region look drawn for circles that are not there).
        raw = max(max(glyph_r[i], node_r * 0.35) for i in selected_set if 0 <= i < len(pos))
        sel_extent = _SEL_GLYPH_FRAC * raw
        add_selection_region(scene, centers, sorted(selected_set), sel_extent, node_r)

    if ls.show_backbone:
        _draw_letter_backbone(scene, node_r, pos, glyph_r, ls)
    if ls.show_pairs:
        _draw_letter_rungs(scene, node_r, pos, scene_dict, glyph_r, ls)
    return glyph_r


@dataclass(frozen=True)
class _GlyphSpec:
    """One nucleotide's resolved glyph placement + look (bundles the loop locals)."""

    label: str
    center: QtCore.QPointF
    color: QtGui.QColor
    font_pt: float


def _draw_letter_glyphs(
    scene: QtWidgets.QGraphicsScene,
    node_r: float,
    nts: list[dict],
    pos: list[QtCore.QPointF],
    ls: _LetterStyle,
) -> list[float]:
    """Draw each nt's letter (or a dot for a blank sequence position).

    Returns `glyph_r`: each nt's measured half-extent, index-aligned with
    `pos` (letters first so the gaps below can be measured against them).
    """
    glyph_r = [node_r * 0.5] * len(pos)
    # `letter_scale == 1.0` is the new default AND the max (today's old 200%
    # look) -- see `scene_view._add_label`'s matching coefficient. Trimmed
    # ~15% (1.9 -> 1.62, Stylize redesign item 1) so 100% reads slightly
    # smaller than before, mirroring the spheres-overlay label.
    font_pt = max(4.0, node_r * 1.62 * ls.letter_scale)
    for n in nts:
        idx = n["id"]
        center = pos[idx]
        col = QtGui.QColor(n.get("fill", ls.default_fill))
        label = n.get("label", "")
        if label and str(label).strip():
            spec = _GlyphSpec(str(label), center, col, font_pt)
            glyph_r[idx] = _draw_glyph_letter(scene, spec, ls)
        else:
            glyph_r[idx] = _draw_glyph_dot(scene, center, col, node_r * 0.28)
    return glyph_r


def _draw_glyph_letter(
    scene: QtWidgets.QGraphicsScene, spec: _GlyphSpec, ls: _LetterStyle
) -> float:
    """Draw one letter glyph per `spec`, in `ls`'s font/weight; returns its half-extent."""
    text = QtWidgets.QGraphicsSimpleTextItem(spec.label)
    text.setBrush(QtGui.QBrush(spec.color))
    font = text.font()
    font.setPointSizeF(spec.font_pt)
    _apply_letter_font(font, ls.letter_font, ls.letter_bold)
    text.setFont(font)
    br = text.boundingRect()
    text.setPos(spec.center.x() - br.width() / 2, spec.center.y() - br.height() / 2)
    text.setZValue(1)
    scene.addItem(text)
    return 0.5 * math.hypot(br.width(), br.height())


def _draw_glyph_dot(
    scene: QtWidgets.QGraphicsScene, center: QtCore.QPointF, col: QtGui.QColor, dot_r: float
) -> float:
    """Draw a small dot marking a blank-sequence position; returns its half-extent."""
    dot = QtWidgets.QGraphicsEllipseItem(
        center.x() - dot_r, center.y() - dot_r, 2 * dot_r, 2 * dot_r
    )
    dot.setBrush(QtGui.QBrush(col))
    dot.setPen(QtGui.QPen(QtCore.Qt.PenStyle.NoPen))
    dot.setZValue(1)
    scene.addItem(dot)
    return dot_r * 1.4


def _draw_letter_backbone(
    scene: QtWidgets.QGraphicsScene,
    node_r: float,
    pos: list[QtCore.QPointF],
    glyph_r: list[float],
    ls: _LetterStyle,
) -> None:
    """Gapped backbone: a thin line between CONSECUTIVE letters, stopping
    short of each glyph at both ends ("line only between letters").

    Each end's gap is the explicit `ls.bond_gap` (item 3), floored by the
    glyph's own footprint (`_end_gap`) and capped (`_capped_gap`) so a big
    glyph -- or a short step -- can never swallow the connector whole.
    """
    margin = max(1.5, node_r * 0.28)
    bb_pen = QtGui.QPen(ls.backbone_col, ls.backbone_w, ls.backbone_pen_style)
    for a in range(len(pos) - 1):
        dist = math.hypot(pos[a + 1].x() - pos[a].x(), pos[a + 1].y() - pos[a].y())
        _gapped_line(
            scene,
            pos[a],
            pos[a + 1],
            _capped_gap(_end_gap(ls.bond_gap, glyph_r[a], margin), dist),
            _capped_gap(_end_gap(ls.bond_gap, glyph_r[a + 1], margin), dist),
            bb_pen,
            -10.0,
        )


def _draw_letter_rungs(
    scene: QtWidgets.QGraphicsScene,
    node_r: float,
    pos: list[QtCore.QPointF],
    scene_dict: dict,
    glyph_r: list[float],
    ls: _LetterStyle,
) -> None:
    """Base-pair symbols between paired letters -- ALWAYS via
    `draw_pair_symbol` (table-driven off `PAIR_SYMBOLS[symbol].draw`; see
    `pair_symbols.py`), gapped by the explicit `ls.pair_gap` (DECOUPLED from
    the backbone's `ls.bond_gap` -- item 3) floored by each glyph's measured
    box (same `_end_gap` the backbone uses), so a bonded pair's TYPE symbol
    never disappears because its two glyphs sit close together.
    """
    margin = max(1.5, node_r * 0.28)
    selected_pair = scene_dict.get("selected_pair")
    for pair in scene_dict.get("pairs", []):
        i, j = pair["i"], pair["j"]
        if i >= len(pos) or j >= len(pos):
            continue
        crossing = pair.get("kind") == "crossing"
        base_col = ls.crossing_col if crossing else ls.pair_col
        base_w = ls.crossing_w if crossing else ls.pair_w
        col, wid = _rung_color(i, j, selected_pair, base_col, base_w)
        line_style = QtCore.Qt.PenStyle.SolidLine if crossing else ls.pair_pen_style
        dist = math.hypot(pos[j].x() - pos[i].x(), pos[j].y() - pos[i].y())
        rung = Rung(
            pos[i],
            pos[j],
            _capped_gap(_end_gap(ls.pair_gap, glyph_r[i], margin), dist),
            _capped_gap(_end_gap(ls.pair_gap, glyph_r[j], margin), dist),
        )
        rung_style = RungStyle(col, wid, node_r, -5.0, line_style)
        draw_pair_symbol(scene, rung, pair.get("symbol", "unknown"), rung_style)


def _gapped_line(
    scene: QtWidgets.QGraphicsScene,
    p_a: QtCore.QPointF,
    p_b: QtCore.QPointF,
    gap_a: float,
    gap_b: float,
    pen: QtGui.QPen,
    z: float,
) -> tuple[QtCore.QPointF, QtCore.QPointF] | None:
    """Draw a line from ``p_a`` to ``p_b`` shortened by a gap at each end.

    Returns the shortened endpoints, or ``None`` when the endpoints are too
    close for anything to remain after the gaps (nothing drawn).
    """
    dx, dy = p_b.x() - p_a.x(), p_b.y() - p_a.y()
    length = math.hypot(dx, dy)
    if length <= gap_a + gap_b:
        return None
    ux, uy = dx / length, dy / length
    s = QtCore.QPointF(p_a.x() + ux * gap_a, p_a.y() + uy * gap_a)
    e = QtCore.QPointF(p_b.x() - ux * gap_b, p_b.y() - uy * gap_b)
    line = scene.addLine(QtCore.QLineF(s, e), pen)
    line.setZValue(z)
    return s, e


__all__ = ["build_letters"]
