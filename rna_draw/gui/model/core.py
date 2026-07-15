"""`EditorModel`: the frontend-agnostic RNA-helix editing controller.

This holds the authoritative geometry (`_x`, `_y`, the structure tree) and
performs the only two rigid edits the editors expose -- rotate and translate
a selected helix about its junction pivot. It imports NO GUI toolkit, so the
editing logic is unit-testable headlessly (see `tests/test_desktop_mvp.py`);
the Qt view in `rna_draw.gui.desktop` is a thin shell over this same logic.

Never-silent contract: every committed move
is re-checked in-process by the REAL native overlap kernel
(`rna_draw.overlap_native.check_overlaps_native`, the exact twin of the frozen
arbiter) at the layout's own SCALED `node_r` -- the same radius the pipeline
gated at, NOT a fresh default. Overlaps are flagged (never presented as
clean); offending nucleotide indices come from the definitional checker's
witnesses so a view can tint them red. Coordinates are ENGINE space (y-up); a
view flips y for screen.
"""

from __future__ import annotations

import math

from rna_draw.layout.structure_tree import Loop
from rna_draw.scene import build_scene

# Absolute import: the EXTERNAL `rna_draw.style` module, not the local one below.
from rna_draw.style import StylePreset, default_preset

from .arrange import LayoutOpsMixin
from .basepair import PairStyleContext
from .constants import _TARGET_NODE_R, DEMO_SEQ, DEMO_SS, MAX_HELIX_ROTATION
from .history import HistoryMixin
from .io import DocumentIOMixin
from .pairs import PairStyleMixin, decorate_pairs
from .reactivity import ReactivityMixin
from .scope import ScopeMixin
from .selection import Selection, SelectionMixin
from .style import DEFAULT_VIEW, RENDER_TYPES, StyleMixin, resolved_view, view_style
from .transform import Result, TransformMixin


class EditorModel(
    StyleMixin,
    HistoryMixin,
    SelectionMixin,
    TransformMixin,
    LayoutOpsMixin,
    DocumentIOMixin,
    ReactivityMixin,
    PairStyleMixin,
    ScopeMixin,
):
    """Authoritative click-to-select, rotate/translate RNA-helix editor.

    Pure logic, no Qt import. Holds engine-space coordinates plus the
    topological structure tree and mutates them via exactly-rigid moves,
    re-checking every commit with the native kernel.
    """

    def __init__(self) -> None:
        self._x: list[float] = []
        self._y: list[float] = []
        # The "as laid out" baseline `reset_selection` splices back in for
        # exactly the selected indices; see `transform._set_baseline`.
        self._base_x: list[float] = []
        self._base_y: list[float] = []
        self._node_r: float = _TARGET_NODE_R
        self._pair_map: list[int] = []
        self._ss: str | None = None
        self._seq: str | None = None
        self._colors = None
        # The authoritative styling for scene rendering (palette, connector
        # colors, letters, geometry defaults). Mutated by `set_style`.
        self._preset: StylePreset = default_preset()
        self._crossing_pairs: list = []
        self._crossing_lines: list = []
        self._tree = None
        self._engine_name: str = ""
        # Current selection state.
        self._sel_start: int | None = None
        self._sel_end: int | None = None
        self._pivot: tuple[float, float] | None = None
        # Parent loop of the current selection, redistributed on rotation so
        # the loop stays a clean circle (VARNA hinge; see rna_draw.gui.hinge).
        self._sel_loop: Loop | None = None
        # Granular selection: the highlighted nucleotide set and its kind
        # ("residue" | "helix" | "motif"), independent of the rotatable helix
        # slice above. Drives the teal highlight in the scene.
        self._sel_indices: set[int] = set()
        self._sel_kind: str | None = None
        # Rotation clamp reference (set when a HELIX is selected): the helix
        # base direction at selection, and the allowed cumulative deviation
        # band [lo, hi] (radians) -- the tighter of +/-MAX_HELIX_ROTATION and
        # the neighbouring-anchor limits. See `_clamp_rotation`.
        self._sel_ref_angle: float | None = None
        self._sel_dev_lo: float = 0.0
        self._sel_dev_hi: float = 0.0
        # Cached checker verdict for the current geometry.
        self._flagged: bool = False
        self._overlaps: list[int] = []
        # Human-readable note from the last `from_document`/`_adopt_document`
        # load whose stored coords failed the live never-silent gate (empty
        # when the load was clean); a view surfaces it non-blockingly.
        self._load_note: str = ""
        # Residue-numbering (VARNA-style "10, 20, 30 ..." labels). Off by
        # default; the desktop toggle turns it on. Purely visual -- the
        # numbers are derived from geometry in `scene()`, never stored.
        self._show_numbers: bool = False
        self._number_interval: int = 10
        # Per-region VISUAL styling (no geometry, no overlap risk): explicit
        # per-nucleotide color overrides (highest fill precedence, layered on
        # top of the colorer output) and persistent highlight halos. Both
        # round-trip through the Document's `extra` band.
        self._color_overrides: dict[int, str] = {}
        self._highlights: list[dict] = []
        # Per-pair LW symbol overrides (manual annotations; see basepair.py's
        # "honest limit"), keyed by normalized (min, max) index tuple, and the
        # currently-selected base pair (Stylize's pair click; see selection.py).
        self._pair_symbols: dict[tuple[int, int], str] = {}
        self._sel_pair: tuple[int, int] | None = None
        # Stylize's unified click-then-widen selection (`ScopeMixin`): the
        # residue the CURRENT selection was resolved FROM, driving the
        # breadcrumb (`scope_path`) and the widen ladder (`click_select`).
        # ``None`` for a hand-picked (Shift-click/box) set, which has no
        # single scope path. Reset alongside every other selection field in
        # `selection._clear_selection` -- never captured by undo.
        self._sel_anchor: int | None = None
        # Undo/redo history: each entry is a full editable-state snapshot from
        # `_capture_state`. `push_undo` is called by the frontend ONCE per user
        # gesture (a whole drag = one entry). Bounded so a long session cannot
        # grow the history without limit; the oldest entry is dropped past cap.
        self._undo: list[dict] = []
        self._redo: list[dict] = []
        self._undo_cap: int = 100
        # Loaded DMS/SHAPE reactivity overlay (`ReactivityMixin`): dense,
        # one value per residue (`None` = no data), or `None` when nothing is
        # loaded. Deliberately NOT captured by undo/redo (see reactivity.py's
        # docstring) and NOT persisted yet (Non-goal, reactivity stage-2 plan).
        self._reactivity: list[float | None] | None = None
        self._reactivity_source: str = ""

    # -- read-only accessors ------------------------------------------------

    @property
    def engine_name(self) -> str:
        """Name of the engine that produced the current geometry."""
        return self._engine_name

    @property
    def flagged(self) -> bool:
        """Whether the current committed geometry has overlaps."""
        return self._flagged

    @property
    def load_note(self) -> str:
        """Never-silent note from the last document load (``""`` if clean)."""
        return self._load_note

    def _centroid(self) -> tuple[float, float]:
        """Fallback pivot: the whole-structure centroid."""
        n = len(self._x)
        if n == 0:
            return 0.0, 0.0
        return sum(self._x) / n, sum(self._y) / n

    # -- residue numbering (visual, no geometry change) ---------------------

    def set_numbering(self, show: bool, interval: int = 10) -> None:
        """Toggle VARNA-style residue-position numbers and set their interval.

        Pure visual: the numbers are recomputed from the current geometry in
        `scene()` (never stored), so this can never move a coordinate or
        introduce an overlap.
        """
        self._show_numbers = bool(show)
        self._number_interval = max(1, int(interval))

    def _numbers(self, start: int = 1) -> list[dict]:
        """Position labels for residue 1, every Nth residue, and the last.

        Placed OUTSIDE the drawing, in the direction of greatest clearance to
        neighbouring disks so a number never sits on top of a sphere: each label
        scans candidate directions and takes the one whose position is farthest
        from any nearby disk centre, biased outward (away from the structure
        centroid) to break ties. Indices are 0-based; the shown text counts
        from `start` (VARNA convention is `start == 1`, the default -- a
        non-1 `start` renumbers a domain/slice of a larger RNA correctly,
        see `DEFAULT_VIEW["number_start"]`). Coordinates are ENGINE space
        (y-up); the view flips y.
        """
        n = len(self._x)
        if n == 0:
            return []
        cx, cy = self._centroid()
        step = max(1, self._number_interval)
        indices = sorted({0, n - 1} | {i for i in range(n) if (i + start) % step == 0})
        r = self._node_r
        offset = r * 2.2  # push the label clear of its own + neighbouring disks
        window = offset + r * 2.0  # only disks this close can collide with a label
        out: list[dict] = []
        for i in indices:
            xi, yi = self._x[i], self._y[i]
            near = [
                j
                for j in range(n)
                if j != i and abs(self._x[j] - xi) < window and abs(self._y[j] - yi) < window
            ]
            ox, oy = xi - cx, yi - cy
            od = math.hypot(ox, oy) or 1.0
            ox, oy = ox / od, oy / od  # preferred outward direction
            best_pos, best_score = (xi + ox * offset, yi + oy * offset), -1.0
            for k in range(16):
                a = 2.0 * math.pi * k / 16.0
                dx, dy = math.cos(a), math.sin(a)
                px, py = xi + dx * offset, yi + dy * offset
                clear = min(
                    (math.hypot(px - self._x[j], py - self._y[j]) for j in near),
                    default=window,
                )
                # clearance dominates; the small outward term only breaks ties.
                score = clear + r * 0.5 * (dx * ox + dy * oy)
                if score > best_score:
                    best_score, best_pos = score, (px, py)
            out.append({"index": i, "x": best_pos[0], "y": best_pos[1], "text": str(i + start)})
        return out

    # -- scene --------------------------------------------------------------

    def scene(self) -> dict:
        """Serialize the current geometry + verdict to a portable scene dict."""
        scene = build_scene(
            self._x,
            self._y,
            self._pair_map,
            self._node_r,
            seq=self._seq,
            colors=self._colors,
            crossing_pairs=self._crossing_pairs,
            routed_lines=self._crossing_lines,
            flagged=self._flagged,
            overlaps=self._overlaps,
            pivot=self._pivot,
        )
        data = scene.to_dict()
        # Tag each drawn base pair with a `bond` type (gc/au/gu/other) and its
        # resolved display `symbol` (Large/Circle/AUTO composition symbol/a
        # manual LW pick) -- see `pairs.decorate_pairs` + `basepair.py`'s
        # "honest limit". Crossing (PK) pairs keep kind="crossing" but also
        # carry both.
        view = resolved_view(self._preset)
        ctx = PairStyleContext(
            pair_style=str(view.get("pair_style", "auto")),
            lw_default=str(view.get("pair_lw_default", "ww_cis")),
            render_style=str(view.get("render_style", "spheres")),
        )
        decorate_pairs(data["pairs"], self._seq, self._pair_symbols, ctx)
        # Per-nt color overrides win over the scheme/style fill (HIGHEST
        # precedence), layered on top of the colorer output in `build_scene`.
        if self._color_overrides:
            for nt in data["nucleotides"]:
                override = self._color_overrides.get(nt["id"])
                if override is not None:
                    nt["fill"] = override
        # Carry resolved visual styling so the view restyles without re-layout.
        data["style"] = view_style(self._preset)
        # The highlighted nucleotide set (any granularity) + its kind, so the
        # view can teal-tint non-contiguous selections (a motif ring) too.
        data["selected"] = sorted(self._sel_indices)
        data["selection_kind"] = self._sel_kind
        # The selected base PAIR (Stylize's pair click), so a view can tint
        # just that rung teal (distinct from the nucleotide "selected" set,
        # which already contains both its endpoints).
        data["selected_pair"] = list(self._sel_pair) if self._sel_pair is not None else None
        # Residue-position numbers (optional; absent for the Jupyter payload).
        if self._show_numbers:
            data["numbers"] = self._numbers(int(view.get("number_start", 1)))
        # Persistent highlight halos (optional; absent when none defined so the
        # Jupyter payload and unstyled scenes are unchanged).
        if self._highlights:
            data["highlights"] = [
                {"indices": list(h["indices"]), "color": h["color"]} for h in self._highlights
            ]
        return data


__all__ = [
    "EditorModel",
    "Result",
    "Selection",
    "MAX_HELIX_ROTATION",
    "DEMO_SS",
    "DEMO_SEQ",
    "RENDER_TYPES",
    "DEFAULT_VIEW",
    "view_style",
]
