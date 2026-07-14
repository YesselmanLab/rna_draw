"""`RnaGraphicsView` / `RnaScene`: the QGraphicsView over `EditorModel`.

Builds one `QGraphicsEllipseItem` per nucleotide (storing its index), a
backbone `QGraphicsPathItem`, pair `QGraphicsLineItem`s and routed PK-A
polylines from the model's portable scene dict. Engine space is y-up, so
scene coordinates are ``(x, -y)``; the view owns that flip.

Interaction (Rotate mode = direct-manipulation):
    * left-click a nucleotide -> `EditorModel.select` -> the helix slice gets
      a teal selection RING stroked outside each disk (`highlight.py`) --
      the fill/letter underneath stays untouched, so the user can still see
      what they are editing;
    * then DRAG that highlighted helix (grab any of its nucleotides) -> live
      `EditorModel.rotate_selection` about the junction pivot, re-checked
      in-process every move (overlaps get an outer red HALO, composing with
      any selection ring rather than overwriting it);
    * a click with no drag = just a selection (no rotation, no undo entry);
    * left-click empty space -> deselect;
    * wheel -> zoom; middle/right drag -> pan.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from PySide6 import QtCore, QtGui, QtWidgets

from rna_draw.gui.model import EditorModel, Selection

from .highlight import (
    OVERLAP_RED,
    SELECT_TEAL,
    add_highlight_region,
    add_overlap_halo,
    add_selection_region,
    add_selection_ring,
)
from .marquee import Marquee
from .options_panel import EditorOptions
from .pair_symbols import Rung, RungStyle, draw_pair_symbol, nearest_pair
from .theme import canvas_colors

# Palette (works acceptably on light or dark canvas).
BACKBONE = QtGui.QColor("#8a8f98")
PAIR = QtGui.QColor("#5b6068")
CROSSING = QtGui.QColor("#c0673a")
ROUTED = QtGui.QColor("#3a7bd5")
NT_EDGE = QtGui.QColor("#2b2f36")
LABEL = QtGui.QColor("#101418")
NUMBER = QtGui.QColor("#6b7280")

# `SELECT_TEAL` / `OVERLAP_RED` are re-exported from `highlight.py` (the one
# source of truth for both colors) purely so existing call sites that import
# them from `scene_view` keep working.

_NT_INDEX_KEY = 0

_PEN_STYLES = {
    "solid": QtCore.Qt.PenStyle.SolidLine,
    "dash": QtCore.Qt.PenStyle.DashLine,
    "dot": QtCore.Qt.PenStyle.DotLine,
}


def _color(value: str, fallback: QtGui.QColor) -> QtGui.QColor:
    """Parse a ``#rrggbb`` string to a QColor, falling back on anything invalid."""
    c = QtGui.QColor(value)
    return c if c.isValid() else fallback


#: The shortest connector any two glyphs are ever left with, however tight
#: the spacing or however big the font -- see `_capped_gap`.
_MIN_RUNG_STUB = 1.5


def _capped_gap(gap: float, distance: float) -> float:
    """`gap`, capped so BOTH ends together can never fully consume `distance`.

    Bigger letters (item 1's default-is-the-max change) mean bigger measured
    glyphs, and a glyph-sized gap at EACH end of a short connector (a tight
    backbone step, or two directly bonded residues) can exceed the distance
    between them -- `draw_pair_symbol`/`_gapped_line` then draw NOTHING
    (silently dropping the backbone segment or the pair's type symbol).
    Capping each end at half the distance, minus a small stub, guarantees a
    sliver always remains to draw: a hairline touching the glyph reads far
    better than a bond simply vanishing.
    """
    return min(gap, max(0.0, distance / 2.0 - _MIN_RUNG_STUB / 2.0))


def _rung_color(
    i: int, j: int, selected_pair: list | tuple | None, base_col: QtGui.QColor, base_w: float
) -> tuple[QtGui.QColor, float]:
    """``(color, width)`` for pair ``(i, j)``'s rung -- teal + thicker when SELECTED.

    Shared by both render branches (spheres + letters) so the selected-pair
    emphasis is defined in exactly one place.
    """
    if selected_pair is not None and {i, j} == set(selected_pair):
        return SELECT_TEAL, base_w * 1.6
    return base_col, base_w


@dataclass
class _DiskStyle:
    """Resolved SPHERES-style bits `_build_disks` needs (bundles `build`'s locals)."""

    default_fill: str
    edge_col: QtGui.QColor
    edge_w: float
    label_col: QtGui.QColor
    letter_scale: float
    show_spheres: bool
    show_letters: bool
    draw_r: float
    node_r: float


class RnaScene(QtWidgets.QGraphicsScene):
    """Renders a model's scene dict; caches nt screen positions for hit tests."""

    def __init__(self) -> None:
        super().__init__()
        self._nt_positions: list[QtCore.QPointF] = []
        self._node_r: float = 10.0
        # Every drawn pair's raw (unshortened) endpoints, cached on every
        # `build` regardless of render style -- the rung hit-test index for
        # `RnaGraphicsView`'s pair-click selection (Stylize only).
        self._pair_segments: list[tuple[int, int, QtCore.QPointF, QtCore.QPointF]] = []

    def nt_positions(self) -> list[QtCore.QPointF]:
        """Per-nucleotide center in scene coords, index-aligned."""
        return self._nt_positions

    def node_r(self) -> float:
        """Disk radius in scene units."""
        return self._node_r

    def pair_segments(self) -> list[tuple[int, int, QtCore.QPointF, QtCore.QPointF]]:
        """Every drawn pair's raw ``(i, j, p_i, p_j)`` centers (the rung hit-test index)."""
        return self._pair_segments

    def build(
        self,
        scene: dict,
        selection: tuple[int, int] | None,
        show_overlaps: bool = True,
    ) -> None:
        """Rebuild all items from a portable scene dict.

        Args:
            scene: `EditorModel.scene()` output (engine space).
            selection: The selected helix slice ``(start, end)`` or ``None``.
            show_overlaps: When False, overlapping nucleotides are NOT tinted
                red (they keep their normal fill). The overlap set is still
                carried in the scene dict and reported honestly elsewhere --
                this flag is purely about the visual red tint. Defaults True
                so any non-desktop caller renders exactly as before.
        """
        self.clear()
        self._nt_positions = []
        nts = scene["nucleotides"]
        self._node_r = float(scene.get("node_r", 10.0))
        overlaps = set(scene.get("overlaps", [])) if show_overlaps else set()
        sel_lo, sel_hi = selection if selection is not None else (None, None)
        # The highlighted set (any granularity): an explicit index set from the
        # scene dict (a motif ring is non-contiguous), falling back to the
        # contiguous helix range so a plain scene dict renders as before.
        selected_set = set(scene.get("selected", []))
        if not selected_set and sel_lo is not None:
            selected_set = set(range(sel_lo, sel_hi + 1))

        # Resolved visual style (colors/widths/letters). Falls back to the
        # module constants so a scene dict without a `style` block (e.g. the
        # Jupyter payload) renders exactly as before.
        style = scene.get("style") or {}
        backbone_col = _color(style.get("backbone_color", ""), BACKBONE)
        backbone_w = float(style.get("backbone_width", 2.0))
        backbone_pen = QtGui.QPen(backbone_col, backbone_w)
        pair_col = _color(style.get("pair_color", ""), PAIR)
        pair_w = float(style.get("pair_width", 1.6))
        crossing_col = _color(style.get("crossing_color", ""), CROSSING)
        crossing_w = float(style.get("crossing_width", 1.6))
        routed_col = _color(style.get("routed_color", ""), ROUTED)
        routed_w = float(style.get("routed_width", 1.6))
        routed_style = _PEN_STYLES.get(
            style.get("routed_style", "dash"), QtCore.Qt.PenStyle.DashLine
        )
        edge_col = _color(style.get("nt_edge_color", ""), NT_EDGE)
        edge_w = float(style.get("nt_edge_width", 1.0))
        default_fill = style.get("default_fill", "#9aa0a6")
        label_col = _color(style.get("letter_color", ""), LABEL)
        show_letters = bool(style.get("show_letters", True))
        letter_scale = float(style.get("letter_scale", 1.0))
        # Live display scale on the drawn disk radius (NOT the layout node_r the
        # hit-test / handle / halos key off) and whether to draw disks at all.
        show_spheres = bool(style.get("show_spheres", True))
        sphere_scale = float(style.get("sphere_scale", 1.0))

        pos = [QtCore.QPointF(float(n["x"]), -float(n["y"])) for n in nts]
        self._nt_positions = pos
        # Every drawn pair's RAW (unshortened) endpoints, cached regardless of
        # render style -- the rung hit-test index (`RnaGraphicsView._nearest_pair`).
        self._pair_segments = [
            (p["i"], p["j"], pos[p["i"]], pos[p["j"]])
            for p in scene.get("pairs", [])
            if p["i"] < len(pos) and p["j"] < len(pos)
        ]
        # Overall render style ("spheres" = classic disks; "letters" = the
        # RFview-style colored-letters mode). A plain string so more styles can
        # be added later without touching the hit-test / interaction paths
        # (which key off the cached nt CENTERS below, not the drawn items).
        render_style = str(style.get("render_style", "spheres"))

        # Backbone + base pairs for the SPHERES style (the letters style draws
        # its own gapped backbone + typed pair symbols in `_build_letters`).
        if render_style != "letters":
            # Backbone path (consecutive nts).
            if len(pos) >= 2:
                path = QtGui.QPainterPath(pos[0])
                for p in pos[1:]:
                    path.lineTo(p)
                bb = self.addPath(path, backbone_pen)
                bb.setZValue(-10)

            self._build_pair_rungs(pos, scene, style)

        # Routed PK-A polylines.
        for routed in scene.get("routed_lines", []):
            pts = routed.get("points", [])
            if len(pts) < 2:
                continue
            rpath = QtGui.QPainterPath(QtCore.QPointF(pts[0][0], -pts[0][1]))
            for px, py in pts[1:]:
                rpath.lineTo(QtCore.QPointF(px, -py))
            ritem = self.addPath(rpath, QtGui.QPen(routed_col, routed_w, routed_style))
            ritem.setZValue(-4)

        r = self._node_r
        centers = {i: p for i, p in enumerate(pos)}

        if render_style == "letters":
            # RFview-style: colored letters, a gapped backbone, and typed pair
            # symbols. No disks. Draws its own backbone + pairs (skipped above).
            # Returns each glyph's measured half-extent -- there is no disk in
            # this style, so the highlight/selection regions below must hug the
            # GLYPHS, not the larger (and invisible) layout disk.
            glyph_r = self._build_letters(
                nts,
                pos,
                centers,
                scene,
                selected_set,
                overlaps,
                default_fill,
                letter_scale,
                backbone_col,
                backbone_w,
                pair_col,
                pair_w,
                crossing_col,
                crossing_w,
            )
        else:
            # Nucleotide disks + letters. The DRAWN disk radius is the layout
            # radius scaled by the live sphere display scale; when "Show spheres"
            # is off the disk items are skipped entirely (letters, numbers,
            # backbone and pairs still render). Click-select keys off cached nt
            # centers, not disk items, so interaction is unaffected by the drawn
            # size or visibility.
            disk_style = _DiskStyle(
                default_fill=default_fill,
                edge_col=edge_col,
                edge_w=edge_w,
                label_col=label_col,
                letter_scale=letter_scale,
                show_spheres=show_spheres,
                show_letters=show_letters,
                draw_r=r * sphere_scale,
                node_r=r,
            )
            self._build_disks(nts, pos, selected_set, overlaps, disk_style)
            glyph_r = None

        # Persistent highlights: ONE merged, outlined REGION per highlight group
        # (drawn BELOW the disks/letters, so residues/rungs sit on top of it).
        # A highlight marks a region -- a motif, a domain, a helix -- so it must
        # read as a single shape wrapping the group. Drawing a separate
        # translucent disk per residue (what this used to do) made a group look
        # like a lumpy chain of beads with no edge. In LETTERS mode the extent
        # is the group's own measured glyph radius (there is no disk); in
        # SPHERES mode it is the layout `node_r` as before.
        for hl in scene.get("highlights", []):
            col = _color(hl.get("color", "#ffff00"), QtGui.QColor("#ffff00"))
            idxs = [i for i in hl.get("indices", []) if 0 <= i < len(pos)]
            extent = max((glyph_r[i] for i in idxs), default=r) if glyph_r is not None else r
            add_highlight_region(self, centers, idxs, extent, col)

        # Residue-position numbers (VARNA-style). Optional and non-interactive:
        # small text just outside the disks; they carry no nt index so the
        # hit-test (which uses `_nt_positions`) is untouched.
        number_col = _color(style.get("number_color", ""), NUMBER)
        for num in scene.get("numbers", []):
            nx, ny = float(num["x"]), -float(num["y"])
            ntext = QtWidgets.QGraphicsSimpleTextItem(str(num.get("text", "")))
            ntext.setBrush(QtGui.QBrush(number_col))
            nfont = ntext.font()
            nfont.setPointSizeF(max(3.0, r * 0.7))
            ntext.setFont(nfont)
            nbr = ntext.boundingRect()
            ntext.setPos(nx - nbr.width() / 2, ny - nbr.height() / 2)
            ntext.setZValue(2)
            self.addItem(ntext)

    # -- nucleotide disks (SPHERES style) ------------------------------------

    def _build_disks(
        self,
        nts: list[dict],
        pos: list[QtCore.QPointF],
        selected_set: set[int],
        overlaps: set[int],
        style: _DiskStyle,
    ) -> None:
        """Draw disks + labels for the SPHERES style, ringed/haloed as needed.

        Fill and pen are ALWAYS the nucleotide's own resolved values --
        selection and overlap are separate marks (`add_selection_ring` /
        `add_overlap_halo`) that compose instead of overwriting them. Rings
        and halos draw even when `show_spheres` is off: a hidden disk must
        still be selectable-and-visible.
        """
        for n in nts:
            idx = n["id"]
            center = pos[idx]
            if style.show_spheres:
                self._add_disk(n, idx, center, style)
            if idx in overlaps:
                add_overlap_halo(self, center, style.draw_r)
            if idx in selected_set:
                add_selection_ring(self, center, style.draw_r)
            self._add_label(n, center, style)

    def _add_disk(self, n: dict, idx: int, center: QtCore.QPointF, style: _DiskStyle) -> None:
        """Add one nucleotide disk; fill/pen are its own, untouched by selection."""
        radius = style.draw_r
        fill = QtGui.QColor(n.get("fill", style.default_fill))
        item = QtWidgets.QGraphicsEllipseItem(
            center.x() - radius, center.y() - radius, 2 * radius, 2 * radius
        )
        item.setPen(QtGui.QPen(style.edge_col, style.edge_w))
        item.setBrush(QtGui.QBrush(fill))
        item.setData(_NT_INDEX_KEY, idx)
        item.setZValue(0)
        self.addItem(item)

    def _add_label(self, n: dict, center: QtCore.QPointF, style: _DiskStyle) -> None:
        """Add nucleotide ``n``'s letter label, if present and letters are shown."""
        label = n.get("label", "")
        if not (label and style.show_letters):
            return
        text = QtWidgets.QGraphicsSimpleTextItem(str(label))
        text.setBrush(QtGui.QBrush(style.label_col))
        font = text.font()
        # `letter_scale == 1.0` (the default AND the max -- the "Letter size"
        # slider only goes DOWN from here) renders at what used to be the 200%
        # setting, per the user's ask that today's biggest letters become the
        # new default.
        font.setPointSizeF(max(4.0, style.node_r * 1.8 * style.letter_scale))
        text.setFont(font)
        br = text.boundingRect()
        text.setPos(center.x() - br.width() / 2, center.y() - br.height() / 2)
        text.setZValue(1)
        self.addItem(text)

    # -- base-pair rungs (SPHERES style; letters draws its own in `_build_letters`) --

    def _build_pair_rungs(self, pos: list[QtCore.QPointF], scene: dict, style: dict) -> None:
        """Draw every base-pair rung for the SPHERES style.

        ``symbol == "large"`` keeps today's EXACT full-length plain-line code
        path (byte-identical look, so no existing test/appearance regresses);
        any other symbol delegates to `draw_pair_symbol`, gapped by the drawn
        disk radius (0 when disks are hidden). The selected pair's rung is
        tinted + thickened via `_rung_color` (shared with `_build_letters`).
        """
        pair_col = _color(style.get("pair_color", ""), PAIR)
        pair_w = float(style.get("pair_width", 1.6))
        crossing_col = _color(style.get("crossing_color", ""), CROSSING)
        crossing_w = float(style.get("crossing_width", 1.6))
        show_spheres = bool(style.get("show_spheres", True))
        draw_r = self._node_r * float(style.get("sphere_scale", 1.0))
        gap = draw_r if show_spheres else 0.0
        selected_pair = scene.get("selected_pair")
        for pair in scene.get("pairs", []):
            i, j = pair["i"], pair["j"]
            if i >= len(pos) or j >= len(pos):
                continue
            crossing = pair.get("kind") == "crossing"
            base_col = crossing_col if crossing else pair_col
            base_w = crossing_w if crossing else pair_w
            col, wid = _rung_color(i, j, selected_pair, base_col, base_w)
            symbol = pair.get("symbol", "large")
            if symbol == "large":
                line = self.addLine(QtCore.QLineF(pos[i], pos[j]), QtGui.QPen(col, wid))
                line.setZValue(-5)
                continue
            rung = Rung(pos[i], pos[j], gap, gap)
            draw_pair_symbol(self, rung, symbol, RungStyle(col, wid, self._node_r, -5.0))

    # -- "Letters" render style (RFview-like) -------------------------------

    def _build_letters(
        self,
        nts: list[dict],
        pos: list[QtCore.QPointF],
        centers: dict[int, QtCore.QPointF],
        scene: dict,
        selected_set: set[int],
        overlaps: set[int],
        default_fill: str,
        letter_scale: float,
        backbone_col: QtGui.QColor,
        backbone_w: float,
        pair_col: QtGui.QColor,
        pair_w: float,
        crossing_col: QtGui.QColor,
        crossing_w: float,
    ) -> list[float]:
        """Render the scene as RFview-style COLORED LETTERS (no disks).

        Each nucleotide is its letter, colored by its OWN resolved ``fill``
        (never overridden by selection/overlap -- same invariant as the
        disks); a blank-sequence position becomes a small dot. Overlap is
        drawn as a per-glyph halo (opaque glyphs, so per-glyph still reads
        fine); selection is ONE merged teal REGION over the whole selected set
        (see `highlight.add_selection_region`) -- a per-glyph ring collided
        into an unreadable tangle once the letters doubled in size, since
        adjacent glyphs sit only ~2*node_r apart. The backbone is a thin line
        drawn only BETWEEN the letters (shortened at both ends so it stops
        clear of each glyph), and each base pair is a TYPE symbol keyed off
        its ``bond`` (=, -, wobble, LW placeholder). Letters sit on top
        (zvalue 1); backbone/pairs/selection are drawn below.

        Returns:
            `glyph_r`: each nt's measured half-extent (index-aligned with
            `pos`), so the caller can size the highlight regions off the
            GLYPHS rather than the invisible layout disk.
        """
        r = self._node_r
        # 1) Letters first so each glyph's radius can be measured for the gaps.
        #    `glyph_r[i]` is a half-extent of nt i's drawn glyph (or dot).
        glyph_r = [r * 0.5] * len(pos)
        # `letter_scale == 1.0` is the new default AND the max (today's old
        # 200% look) -- see `_add_label`'s matching coefficient doubling.
        font_pt = max(4.0, r * 1.9 * letter_scale)
        for n in nts:
            idx = n["id"]
            center = pos[idx]
            col = QtGui.QColor(n.get("fill", default_fill))
            label = n.get("label", "")
            if label and str(label).strip():
                text = QtWidgets.QGraphicsSimpleTextItem(str(label))
                text.setBrush(QtGui.QBrush(col))
                font = text.font()
                font.setPointSizeF(font_pt)
                font.setBold(True)
                text.setFont(font)
                br = text.boundingRect()
                text.setPos(center.x() - br.width() / 2, center.y() - br.height() / 2)
                text.setZValue(1)
                self.addItem(text)
                glyph_r[idx] = 0.5 * math.hypot(br.width(), br.height())
            else:
                # No letter (blank sequence): a small dot marks the position.
                dot_r = r * 0.28
                dot = QtWidgets.QGraphicsEllipseItem(
                    center.x() - dot_r, center.y() - dot_r, 2 * dot_r, 2 * dot_r
                )
                dot.setBrush(QtGui.QBrush(col))
                dot.setPen(QtGui.QPen(QtCore.Qt.PenStyle.NoPen))
                dot.setZValue(1)
                self.addItem(dot)
                glyph_r[idx] = dot_r * 1.4

        # 1b) Overlap halo, still PER-GLYPH (opaque glyphs read fine with one
        #     each): the mark uses the LARGER of the measured glyph radius and
        #     a floor tied to the node radius (a very narrow glyph, e.g. "I",
        #     still gets a visible mark).
        for idx in overlaps:
            if 0 <= idx < len(pos):
                add_overlap_halo(self, pos[idx], max(glyph_r[idx], r * 0.6))

        # 1c) Selection: ONE merged region over the whole selected set, not a
        #     ring per glyph -- adjacent glyphs are only ~2*node_r apart, and a
        #     per-glyph ring collides into an unreadable tangle. Sized off the
        #     LARGEST selected glyph's footprint so the band clears every
        #     member, not just the average one.
        if selected_set:
            sel_extent = max(max(glyph_r[i], r * 0.6) for i in selected_set if 0 <= i < len(pos))
            add_selection_region(self, centers, sorted(selected_set), sel_extent)

        # Extra breathing room so a connector never touches the glyph box.
        margin = max(1.5, r * 0.28)

        # 2) Gapped backbone: a thin line between CONSECUTIVE letters, stopping
        #    short of each glyph at both ends ("line only between letters").
        #    Each end's gap is capped (`_capped_gap`) so a big glyph can never
        #    fully swallow a short backbone step -- a sliver always survives.
        bb_pen = QtGui.QPen(backbone_col, backbone_w)
        for a in range(len(pos) - 1):
            dist = math.hypot(pos[a + 1].x() - pos[a].x(), pos[a + 1].y() - pos[a].y())
            self._gapped_line(
                pos[a],
                pos[a + 1],
                _capped_gap(glyph_r[a] + margin, dist),
                _capped_gap(glyph_r[a + 1] + margin, dist),
                bb_pen,
                -10.0,
            )

        # 3) Base-pair symbols between paired letters -- ALWAYS via
        #    `draw_pair_symbol` (table-driven off `PAIR_SYMBOLS[symbol].draw`;
        #    see `pair_symbols.py`), gapped to clear each glyph's measured box
        #    (capped the same way, so a bonded pair's TYPE symbol never just
        #    disappears because its two glyphs sit close together).
        selected_pair = scene.get("selected_pair")
        for pair in scene.get("pairs", []):
            i, j = pair["i"], pair["j"]
            if i >= len(pos) or j >= len(pos):
                continue
            crossing = pair.get("kind") == "crossing"
            base_col = crossing_col if crossing else pair_col
            base_w = crossing_w if crossing else pair_w
            col, wid = _rung_color(i, j, selected_pair, base_col, base_w)
            dist = math.hypot(pos[j].x() - pos[i].x(), pos[j].y() - pos[i].y())
            rung = Rung(
                pos[i],
                pos[j],
                _capped_gap(glyph_r[i] + margin, dist),
                _capped_gap(glyph_r[j] + margin, dist),
            )
            draw_pair_symbol(
                self, rung, pair.get("symbol", "unknown"), RungStyle(col, wid, r, -5.0)
            )

        return glyph_r

    def _gapped_line(
        self,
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
        line = self.addLine(QtCore.QLineF(s, e), pen)
        line.setZValue(z)
        return s, e


class RnaGraphicsView(QtWidgets.QGraphicsView):
    """Interactive view: click-to-select, then drag-the-helix-to-rotate.

    Signals:
        selectionChanged: emits ``(start, end)`` tuple or ``None``.
        overlapChanged: emits ``(flagged: bool, count: int)`` after a commit.
        pairSelected: emits the selected ``(i, j)`` base pair, or ``None`` --
            lets `MainWindow` retarget the LW popover without reaching into
            the model.
    """

    selectionChanged = QtCore.Signal(object)
    overlapChanged = QtCore.Signal(bool, int)
    pairSelected = QtCore.Signal(object)

    #: Multiplicative zoom per wheel notch / +/- button press.
    _ZOOM_STEP = 1.15
    #: Cumulative zoom is clamped to this range so repeated presses / wheel
    #: notches can't drive the view toward 0 or an unbounded scale.
    _MIN_ZOOM = 0.05
    _MAX_ZOOM = 50.0
    #: Scene-unit margin left around the selection by `zoom_to_selection`.
    _ZOOM_FIT_PAD = 30

    def __init__(self, parent=None) -> None:
        self._scene = RnaScene()
        super().__init__(self._scene, parent)
        self._model: EditorModel | None = None
        self._options = EditorOptions()
        # Engine-space pivot of the current helix selection. Used purely for the
        # drag-to-rotate angle math (there is no on-canvas handle); None when no
        # rotatable helix is selected.
        self._pivot: tuple[float, float] | None = None
        self._rotating = False
        self._last_angle = 0.0
        # Undo coalescing: a whole rotate/residue drag must record exactly ONE
        # undo entry. These flags mark whether `push_undo` has already fired for
        # the in-progress gesture, so only the FIRST mutating move pushes (the
        # snapshot is thus the pre-drag pose) and per-frame moves do not.
        self._rotate_pushed = False
        self._residue_pushed = False
        # Residue free-form drag (Select mode, residue granularity): the nt
        # being dragged, or None when no residue drag is in progress.
        self._drag_residue: int | None = None
        self._panning = False
        self._pan_start = QtCore.QPoint()
        # Box/marquee selection (drag on empty space): item lifecycle lives
        # in `Marquee` (marquee.py); `_sel_rect` below shims `marquee.item`.
        self._marquee = Marquee(self._scene)
        # Themed canvas base + dot-grid colors (pushed in by `set_theme`).
        self._canvas_color = QtGui.QColor(canvas_colors("dark")[0])
        self._grid_color = QtGui.QColor(canvas_colors("dark")[1])
        # A user-picked canvas background (from the style panel) overrides the
        # theme canvas color; None means "use the theme".
        self._user_bg: QtGui.QColor | None = None
        self.setRenderHint(QtGui.QPainter.RenderHint.Antialiasing, True)
        self.setDragMode(QtWidgets.QGraphicsView.DragMode.NoDrag)
        self.setTransformationAnchor(QtWidgets.QGraphicsView.ViewportAnchor.AnchorUnderMouse)
        self.setMouseTracking(True)

    # -- model wiring -------------------------------------------------------

    def set_options(self, options: EditorOptions) -> None:
        """Adopt the editor behavior options and re-render at the new setting.

        Pure visual: overlap tinting is re-evaluated from the flags, but the
        geometry and the never-silent overlap COMPUTATION are untouched.

        DISARMS any in-flight gesture first. A mode switch arrives through here,
        and `mouseMoveEvent` only tests `_rotating` / `_drag_residue is not None`
        -- it re-checks neither the mode nor the flags. So an armed gesture that
        outlived a switch could keep dragging under a mode that forbids it. Not
        reachable today (every left-press re-enters `_select_at`, which clears
        `_drag_residue`, and the canvas holds the mouse grab), but it becomes
        reachable the moment a mode gets a keyboard shortcut.
        """
        self._rotating = False
        self._drag_residue = None
        self._options = options
        self._rebuild()

    def _show_overlaps(self) -> bool:
        """Whether the red overlap tint is allowed to draw right now.

        Gated by the "Highlight overlaps" master switch AND, when
        "Highlight only after drag" is on, suppressed during an active drag.
        This is VISUAL ONLY -- the model always computes overlaps and the
        status bar always reports them (never-silent).
        """
        if not self._options.highlight_overlaps:
            return False
        if self._rotating and self._options.highlight_only_after_drag:
            return False
        return True

    def set_model(self, model: EditorModel) -> None:
        """Attach a model and render its initial scene."""
        self._model = model
        self._clear_pivot()
        self._apply_background(model.scene().get("style", {}))
        self._rebuild()
        self.fit()
        self._emit_overlap()

    def restyle(self) -> None:
        """Re-render from the model after a visual-only style change.

        Rebuilds every item with the model's freshly restyled scene dict but
        keeps the current zoom/pan and selection (no `fit`). Also applies the
        canvas background from the scene's style block.
        """
        if self._model is None:
            return
        self._apply_background(self._model.scene().get("style", {}))
        self._rebuild()

    def set_theme(self, name: str) -> None:
        """Adopt the active theme's canvas base + dot-grid colors and repaint."""
        canvas, grid = canvas_colors(name)
        self._canvas_color = QtGui.QColor(canvas)
        self._grid_color = QtGui.QColor(grid)
        if self.viewport() is not None:
            self.viewport().update()

    def _apply_background(self, style: dict) -> None:
        """Record any explicit user canvas color; the theme paints the default.

        A default white (`#ffffff`) background means "no override" -- the
        canvas then follows the active theme (near-black in dark). Anything
        else is a deliberate user choice and is honored as the canvas base.
        """
        bg = QtGui.QColor(style.get("background", "#ffffff"))
        self._user_bg = bg if (bg.isValid() and bg.name().lower() != "#ffffff") else None
        if self.viewport() is not None:
            self.viewport().update()

    def drawBackground(self, painter: QtGui.QPainter, rect: QtCore.QRectF) -> None:
        """Paint the themed canvas + a subtle dot-grid behind the scene.

        Base fill is the user's canvas color if set, else the theme canvas
        color; small dots on an ~18-unit lattice give the mockup's texture.
        Purely decorative -- nucleotide/pair items are drawn on top unchanged.
        """
        base = self._user_bg or self._canvas_color
        painter.fillRect(rect, base)
        spacing = 18.0
        r = 0.9
        painter.setPen(QtCore.Qt.PenStyle.NoPen)
        painter.setBrush(QtGui.QBrush(self._grid_color))
        left = spacing * math.floor(rect.left() / spacing)
        top = spacing * math.floor(rect.top() / spacing)
        y = top
        while y <= rect.bottom():
            x = left
            while x <= rect.right():
                painter.drawEllipse(QtCore.QPointF(x, y), r, r)
                x += spacing
            y += spacing

    def _rebuild(self) -> None:
        if self._model is None:
            return
        self._scene.build(self._model.scene(), self._model.selection, self._show_overlaps())

    def fit(self) -> None:
        """Fit the whole structure in the viewport."""
        rect = self._scene.itemsBoundingRect()
        if rect.isNull():
            return
        self.fitInView(rect.adjusted(-20, -20, 20, 20), QtCore.Qt.AspectRatioMode.KeepAspectRatio)

    # -- selection ----------------------------------------------------------

    def _clear_pivot(self) -> None:
        """Forget the current selection's rotation pivot (no rotatable helix)."""
        self._pivot = None

    def _select_at(self, idx: int) -> None:
        """Resolve a click at ``idx`` at the active granularity (all modes).

        A helix stores its junction pivot for a subsequent drag-to-rotate
        (armed separately by `_arm_rotate`, gated on `allow_rotate`); a
        residue arms a free-form drag ONLY when `allow_residue_drag` is set
        and `select_for_style_only` is not (a Stylize/Build click always just
        selects); a motif is highlight-only.
        """
        self._drag_residue = None
        if self._model is None:
            return
        sel = self._model.select_at(idx, self._options.granularity)
        if sel is None:
            self._clear_pivot()
            self._rebuild()
            self.selectionChanged.emit(None)
            return
        if sel.kind == "helix":
            self._pivot = sel.pivot
        else:
            self._clear_pivot()
            if self._may_drag_residue(sel):
                self._drag_residue = sel.indices[0]
                self._residue_pushed = False
        self._rebuild()
        self.selectionChanged.emit((sel.indices[0], sel.indices[-1]) if sel.indices else None)

    def _may_drag_residue(self, sel: Selection) -> bool:
        """Whether `sel` (a resolved click) may arm a residue free-drag."""
        return (
            sel.kind == "residue"
            and bool(sel.indices)
            and self._options.allow_residue_drag
            and not self._options.select_for_style_only
        )

    def _select_unified(self, idx: int, additive: bool) -> None:
        """Stylize's click-then-widen selection (gated by `unified_select`).

        Clears any armed pivot/residue-drag first (a Stylize click never arms
        a geometry gesture), then delegates to `EditorModel.click_select`
        (replace/widen/Shift-toggle; see `gui.model.scope.ScopeMixin`).
        """
        self._clear_pivot()
        self._drag_residue = None
        if self._model is None:
            return
        sel = self._model.click_select(idx, additive)
        self._rebuild()
        indices = sel.indices if sel is not None else []
        self.selectionChanged.emit((indices[0], indices[-1]) if indices else None)

    def _select_pair_at(self, i: int, j: int) -> None:
        """Select base pair ``(i, j)`` (Stylize's pair-click gesture).

        A pair click is a SELECT, never a geometry gesture: clears any armed
        pivot/residue-drag so it can never interact with a rotate/drag path,
        then delegates to `EditorModel.select_pair` (kind "pair", not
        rotatable -- see that method's docstring).
        """
        self._clear_pivot()
        self._drag_residue = None
        if self._model is None:
            return
        self._model.select_pair(i, j)
        self._rebuild()
        self.selectionChanged.emit((min(i, j), max(i, j)))
        self.pairSelected.emit((min(i, j), max(i, j)))

    def _nearest_pair(self, spos: QtCore.QPointF) -> tuple[int, int] | None:
        """The base pair whose rung is nearest ``spos``, within a click threshold."""
        threshold = self._scene.node_r() * 0.9
        return nearest_pair(self._scene.pair_segments(), spos, threshold)

    @property
    def _sel_rect(self) -> QtWidgets.QGraphicsRectItem | None:
        """Read-only: the live marquee rect item, or ``None`` (delegates to `Marquee`)."""
        return self._marquee.item

    def _box_begin(self, view_pt: QtCore.QPoint, additive: bool = False) -> None:
        """Start a visible marquee at `view_pt` (viewport coords; see `Marquee`)."""
        self._marquee.begin(self.mapToScene(view_pt), additive)

    def _box_update(self, view_pt: QtCore.QPoint) -> None:
        """Grow the marquee to the current pointer position (viewport coords)."""
        self._marquee.update(self.mapToScene(view_pt))

    def _box_finish(self) -> None:
        """Commit the marquee: select enclosed nts, then remove the box item."""
        additive = self._marquee.additive
        rect = self._marquee.finish()
        if rect is not None:
            self._finish_box(rect, additive)

    def _finish_box(self, scene_rect: QtCore.QRectF, additive: bool = False) -> None:
        """Select every nucleotide whose center lies inside ``scene_rect``.

        The rubber-band tool's commit step, factored out so it can be driven
        directly (a real mouse drag cannot run headlessly). Hit-tests the
        cached nt centers against the SCENE-space rectangle and sets the
        model's selection to that index set (adding to the current selection
        when ``additive``). Highlight-only: no rotate handle is armed. An
        EMPTY enclosure deselects outright, rather than leaving a stale
        ``sel_kind == "range"`` a styling card would misread as "selected".

        Args:
            scene_rect: The selection rectangle in scene coordinates.
            additive: When True, union with the current selection.
        """
        if self._model is None:
            return
        positions = self._scene.nt_positions()
        hit = {i for i, p in enumerate(positions) if scene_rect.contains(p)}
        if additive:
            hit |= set(self._model.sel_indices)
        self._clear_pivot()
        self._drag_residue = None
        if hit:
            self._model.select_indices(hit)
        else:
            self._model.deselect()
        self._rebuild()
        self.selectionChanged.emit((min(hit), max(hit)) if hit else None)

    # -- mouse interaction --------------------------------------------------

    def mousePressEvent(self, event) -> None:
        button = event.button()
        if button in (QtCore.Qt.MouseButton.MiddleButton, QtCore.Qt.MouseButton.RightButton):
            self._panning = True
            self._pan_start = event.position().toPoint()
            self.setCursor(QtCore.Qt.CursorShape.ClosedHandCursor)
            event.accept()
            return
        if button == QtCore.Qt.MouseButton.LeftButton and self._model is not None:
            spos = self.mapToScene(event.position().toPoint())
            # 1) click a nucleotide? (a click ON a base still selects the base)
            idx = self._nearest_nt(spos)
            if idx is not None:
                if self._options.unified_select:
                    shift = bool(event.modifiers() & QtCore.Qt.KeyboardModifier.ShiftModifier)
                    self._select_unified(idx, shift)
                else:
                    self._select_at(idx)
                    self._arm_rotate(spos)
                event.accept()
                return
            # 2) click a base-pair RUNG (Stylize only)?
            if self._options.allow_pair_select:
                pair = self._nearest_pair(spos)
                if pair is not None:
                    self._select_pair_at(*pair)
                    event.accept()
                    return
            # 3) empty space: box/marquee when allowed; else deselect
            if self._options.allow_box_select:
                additive = bool(event.modifiers() & QtCore.Qt.KeyboardModifier.ShiftModifier)
                self._box_begin(event.position().toPoint(), additive)
                event.accept()
                return
            self._model.deselect()
            self._clear_pivot()
            self._drag_residue = None
            self._rebuild()
            self.selectionChanged.emit(None)
            event.accept()
            return
        super().mousePressEvent(event)

    def _arm_rotate(self, spos: QtCore.QPointF) -> None:
        """Arm a drag-to-rotate gesture on the just-selected helix, if allowed.

        Grabbing any nt of a helix both selects it (`_select_at`, already
        called) AND, when `allow_rotate` is set and a pivot resolved, arms a
        direct drag-to-rotate about its junction -- the grab point is just
        the starting angle reference. An unpaired nt resolves to no helix
        (pivot ``None``), so it only ever selects.
        """
        if (
            self._options.allow_rotate
            and self._model is not None
            and self._model.selection is not None
            and self._pivot is not None
        ):
            self._rotating = True
            self._rotate_pushed = False
            self._last_angle = self._angle_from_pivot(spos)
            self.setCursor(QtCore.Qt.CursorShape.ClosedHandCursor)

    def mouseMoveEvent(self, event) -> None:
        if self._panning:
            delta = event.position().toPoint() - self._pan_start
            self._pan_start = event.position().toPoint()
            hbar = self.horizontalScrollBar()
            vbar = self.verticalScrollBar()
            hbar.setValue(hbar.value() - delta.x())
            vbar.setValue(vbar.value() - delta.y())
            event.accept()
            return
        if self._sel_rect is not None and event.buttons() & QtCore.Qt.MouseButton.LeftButton:
            self._box_update(event.position().toPoint())
            event.accept()
            return
        if (
            self._drag_residue is not None
            and self._model is not None
            and event.buttons() & QtCore.Qt.MouseButton.LeftButton
        ):
            spos = self.mapToScene(event.position().toPoint())
            # Coalesce the whole residue drag into ONE undo entry: push the
            # pre-drag pose on the first mutating move only.
            if not self._residue_pushed:
                self._model.push_undo()
                self._residue_pushed = True
            # scene -> engine: engine y is up, scene y is down.
            result = self._model.move_residue(self._drag_residue, spos.x(), -spos.y())
            self._rebuild()
            self.overlapChanged.emit(result.flagged, len(result.overlaps))
            event.accept()
            return
        if self._rotating and self._model is not None and self._pivot is not None:
            spos = self.mapToScene(event.position().toPoint())
            # Coalesce the whole rotate drag into ONE undo entry: push the
            # pre-rotate pose on the first mutating move only.
            if not self._rotate_pushed:
                self._model.push_undo()
                self._rotate_pushed = True
            cur = self._angle_from_pivot(spos)
            # scene y is flipped vs engine y, so an engine-CCW rotation is a
            # scene-CW one: negate the scene-space delta to keep the helix
            # following the cursor.
            delta_scene = cur - self._last_angle
            self._last_angle = cur
            result = self._model.rotate_selection(-delta_scene)
            self._rebuild()
            self.overlapChanged.emit(result.flagged, len(result.overlaps))
            event.accept()
            return
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self, event) -> None:
        if self._panning:
            self._panning = False
            self.setCursor(QtCore.Qt.CursorShape.ArrowCursor)
            event.accept()
            return
        if self._sel_rect is not None:
            self._box_finish()
            event.accept()
            return
        if self._rotating:
            self._rotating = False
            self.setCursor(QtCore.Qt.CursorShape.ArrowCursor)
            # The drag has settled: rebuild so "highlight only after drag" can
            # now reveal any red tint that was suppressed mid-drag.
            self._rebuild()
            event.accept()
            return
        if self._drag_residue is not None and event.button() == QtCore.Qt.MouseButton.LeftButton:
            # Residue drag settled; keep it selected for a subsequent drag, but
            # arm a fresh undo entry for that next drag.
            self._residue_pushed = False
            self._rebuild()
            event.accept()
            return
        super().mouseReleaseEvent(event)

    def wheelEvent(self, event) -> None:
        """Zoom by the scroll's MAGNITUDE, not a fixed step per event.

        A mouse wheel sends one discrete notch (|angleDelta| == 120), but a
        trackpad sends a STREAM of small deltas. Applying a full `_ZOOM_STEP`
        to each of those made trackpad zoom wildly over-sensitive. Raising the
        step to the power of (delta / 120) makes one mouse notch behave exactly
        as before while a small trackpad flick zooms proportionally.
        """
        delta = event.angleDelta().y()
        if not delta:
            event.accept()
            return
        step = self._ZOOM_STEP ** (delta / 120.0)
        factor = self._clamped_factor(step)
        self.scale(factor, factor)
        event.accept()

    def zoom_in(self) -> None:
        """Zoom in one step, anchored at the viewport center (for +/- buttons)."""
        self._zoom_at_center(self._ZOOM_STEP)

    def zoom_out(self) -> None:
        """Zoom out one step, anchored at the viewport center (for +/- buttons)."""
        self._zoom_at_center(1.0 / self._ZOOM_STEP)

    def _zoom_at_center(self, factor: float) -> None:
        """Scale the view about its center, restoring the mouse-anchor after.

        The wheel uses ``AnchorUnderMouse`` (zoom toward the cursor); button
        and shortcut zooms have no meaningful cursor position, so they zoom
        about the viewport center instead.
        """
        factor = self._clamped_factor(factor)
        prev = self.transformationAnchor()
        self.setTransformationAnchor(QtWidgets.QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self.scale(factor, factor)
        self.setTransformationAnchor(prev)

    def _clamped_factor(self, factor: float) -> float:
        """Shrink ``factor`` so the resulting uniform scale stays in the zoom range.

        Keeps repeated +/- presses and wheel notches from driving the view
        toward 0 or an unbounded scale. Returns 1.0 (no-op) at a degenerate
        zero scale.
        """
        current = self.transform().m11()
        if current <= 0:
            return 1.0
        target = current * factor
        if target < self._MIN_ZOOM:
            return self._MIN_ZOOM / current
        if target > self._MAX_ZOOM:
            return self._MAX_ZOOM / current
        return factor

    def zoom_to_selection(self) -> bool:
        """Fit the current selection's bounding rect into the viewport.

        Returns True if it zoomed (something is selected with cached
        positions), False otherwise -- so the caller can hint the user to
        select something first rather than silently doing nothing.
        """
        rect = self.selection_scene_rect()
        if rect is None or rect.isNull():
            return False
        pad = self._ZOOM_FIT_PAD
        self.fitInView(
            rect.adjusted(-pad, -pad, pad, pad), QtCore.Qt.AspectRatioMode.KeepAspectRatio
        )
        return True

    # -- helpers ------------------------------------------------------------

    def _angle_from_pivot(self, spos: QtCore.QPointF) -> float:
        """Scene-space angle of ``spos`` about the selection pivot (engine->scene)."""
        cx, cy = self._pivot[0], -self._pivot[1]  # engine y-up -> scene y-down
        return math.atan2(spos.y() - cy, spos.x() - cx)

    def _nearest_nt(self, spos: QtCore.QPointF) -> int | None:
        positions = self._scene.nt_positions()
        if not positions:
            return None
        threshold = self._scene.node_r() * 1.6
        best_i, best_d = None, threshold
        for i, p in enumerate(positions):
            d = math.hypot(spos.x() - p.x(), spos.y() - p.y())
            if d <= best_d:
                best_d, best_i = d, i
        return best_i

    def _emit_overlap(self) -> None:
        if self._model is not None:
            self.overlapChanged.emit(self._model.flagged, len(self._model.scene()["overlaps"]))

    def selection_scene_rect(self) -> QtCore.QRectF | None:
        """Bounding rect of the current selection's disks in SCENE coordinates.

        Unions the cached scene-space centers of every selected nucleotide,
        padded by the disk radius. Returns ``None`` when nothing is selected
        or no positions are cached yet. Shared by ``selection_view_rect`` (a
        floating panel's anchor) and ``zoom_to_selection``.
        """
        if self._model is None:
            return None
        indices = self._model.sel_indices
        if not indices:
            return None
        positions = self._scene.nt_positions()
        pts = [positions[i] for i in indices if 0 <= i < len(positions)]
        if not pts:
            return None
        r = self._scene.node_r()
        xs = [p.x() for p in pts]
        ys = [p.y() for p in pts]
        return QtCore.QRectF(
            min(xs) - r, min(ys) - r, (max(xs) - min(xs)) + 2 * r, (max(ys) - min(ys)) + 2 * r
        )

    def selection_view_rect(self) -> QtCore.QRect | None:
        """Bounding rect of the current selection's disks in VIEWPORT pixels.

        Maps ``selection_scene_rect`` into the viewport's pixel coordinates --
        the anchor a floating panel positions against. Returns ``None`` when
        nothing is selected or no positions are cached yet.
        """
        scene_rect = self.selection_scene_rect()
        if scene_rect is None:
            return None
        return self.mapFromScene(scene_rect).boundingRect()


__all__ = ["OVERLAP_RED", "SELECT_TEAL", "RnaGraphicsView", "RnaScene"]
