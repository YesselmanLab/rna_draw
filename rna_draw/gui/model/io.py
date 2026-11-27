"""Construction, `Document` (de)serialization, and re-layout.

`DocumentIOMixin` owns the `EditorModel` boundary with `rna_draw.document`:
building a fresh layout from a dot-bracket (`from_ss`), capturing/restoring a
`Document` snapshot (`to_document`/`from_document`/`_adopt_document`), and
re-running the guaranteed layout at a new geometry (`relayout`). Every path
that adopts stored or freshly-computed coordinates re-validates them with the
live never-silent gate -- an overlapping load is adopted flagged, never
presented as silently clean.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, cast

from rna_draw.document import Document
from rna_draw.document_render import SourceInputs, document_from_layout, resolve_preset
from rna_draw.layout import LayoutResult, layout_guaranteed
from rna_draw.layout.base import empty_report
from rna_draw.overlap import check_overlaps

# Absolute import: the EXTERNAL `rna_draw.style` module, not the local one below.
from rna_draw.style import StylePreset
from rna_draw.validate import never_silent_gate

from .basepair import pair_key
from .constants import _TARGET_NODE_R
from .structure_tree import build_structure_tree
from .style import resolved_view
from .transform import Result

if TYPE_CHECKING:
    # `ModelState` (structural Protocol, see `_typing.py`) lets mypy resolve
    # `self`/`cls` on mixin methods below without a real inheritance edge to
    # the concrete `EditorModel` (the mypy "mixin classes" pattern). The two
    # classmethods below also need the real `EditorModel` for their public
    # return-type contract (§D) -- `core` imports this module, not the
    # reverse, so both imports stay TYPE_CHECKING-only (no runtime cycle).
    from ._typing import ModelState
    from .core import EditorModel

#: The editor's layout options (`rna_draw.layout.layout_guaranteed`
#: keywords): a straight exterior, so the opt-in "Compact layout" toggle
#: (`arrange.LayoutOpsMixin.compact_layout`) is the only curl and turning it
#: off restraightens the drawing.
GUI_LAYOUT_OPTIONS: dict[str, str] = {"exterior": "line"}


def _load_overlap_note(report, dirty) -> str:
    """Human-readable never-silent note for an overlapping loaded layout."""
    parts = []
    if not report.passed:
        parts.append(f"{report.num_overlaps} disk/backbone/pair overlap(s)")
    if dirty:
        parts.append(f"{len(dirty)} routed line(s) crossing the layout")
    detail = "; ".join(parts) if parts else "overlaps"
    return f"loaded layout is NOT clean ({detail}) -- shown flagged, not silently clean"


class DocumentIOMixin:
    """`EditorModel` mixin: construction, `Document` (de)serialization, relayout."""

    # Bare class-level annotations (no runtime effect): without them mypy
    # infers a narrower type for THIS class from the assignments below
    # (`build_structure_tree(...)` / `self._reactivity = None`), which then
    # conflicts with the wider type `EditorModel.__init__` declares for the
    # same attribute.
    _tree: Any
    _reactivity: list[float | None] | None

    @classmethod
    def from_ss(
        cls: type[ModelState],
        ss: str,
        seq: str | None = None,
        layout_options: dict[str, str] | None = None,
    ) -> "EditorModel":
        """Build a model by running the guaranteed layout on a dot-bracket.

        Args:
            ss: Dot-bracket secondary structure.
            seq: Optional sequence for per-nt labels; must match ``len(ss)``.
            layout_options: `layout_guaranteed` option keywords (`exterior`,
                `diagram`, `orientation`) overriding `GUI_LAYOUT_OPTIONS`.

        Returns:
            A ready-to-edit `EditorModel`.
        """
        options = {**GUI_LAYOUT_OPTIONS, **(layout_options or {})}
        result = layout_guaranteed(ss, node_r=_TARGET_NODE_R, **options)

        colors = None
        if seq is not None:
            try:
                from rna_draw.colorer import Colorer

                colors = Colorer().get_rgb_colors(seq, ss, default_color=None)
            except Exception:
                colors = None

        model = cls()
        model._x = [float(v) for v in result.x]
        model._y = [float(v) for v in result.y]
        model._node_r = float(result.node_r)
        model._pair_map = [int(v) for v in result.pair_map]
        model._ss = ss
        model._seq = seq
        model._colors = colors
        model._crossing_pairs = list(result.crossing_pairs or [])
        model._crossing_lines = list(result.crossing_lines or [])
        model._tree = build_structure_tree(model._pair_map)
        model._engine_name = result.engine_name
        # Show letters out of the box only when a sequence is present (matches
        # the pre-panel behaviour); the panel toggle overrides this.
        model._preset.layout_defaults.render_in_letters = seq is not None
        model._recompute_colors()
        # Honest initial verdict from the real checker.
        model._flagged = bool(result.flagged) or len(model._overlap_indices()) > 0
        model._overlaps = model._overlap_indices() if model._flagged else []
        model._set_baseline()
        return cast("EditorModel", model)

    def to_document(self: ModelState, name: str | None = None) -> Document:
        """Capture the CURRENT editor state as a `Document`.

        The derived layout band is built from the model's LIVE, possibly
        hand-edited coordinates (`_x`/`_y`, engine space, UNSHIFTED) -- NOT by
        re-running layout -- so an arranged drawing is persisted exactly as the
        user left it. The source band records the structure the layout was
        built from (`_ss`/`_seq`) plus the live style preset (inlined, so it
        round-trips without a registry lookup). The advisory checker verdict is
        an honest snapshot of the current flag; the live never-silent gate is
        re-run on load, so it is never trusted as authoritative.

        Args:
            name: Optional label stored in ``Document.extra["name"]`` (used by
                the editor's version-history list); ``None`` omits it.

        Returns:
            A `Document` whose `derived.layout` mirrors the live coordinates.
        """
        n = len(self._x)
        ss = self._ss if self._ss is not None else "." * n
        seq = self._seq if self._seq is not None else ""
        view = resolved_view(self._preset)
        source = SourceInputs(
            ss=ss,
            seq=seq,
            render_type=view.get("render_type", "none"),
            style_preset=self._preset.to_dict(),
        )
        report = (
            check_overlaps(self._x, self._y, self._pair_map, self._scaled_params())
            if n >= 2
            else empty_report()
        )
        result = LayoutResult(
            x=list(self._x),
            y=list(self._y),
            engine_name=self._engine_name,
            report=report,
            flagged=self._flagged,
            node_r=self._node_r,
            pair_map=list(self._pair_map),
            crossing_pairs=list(self._crossing_pairs),
            crossing_lines=list(self._crossing_lines),
        )
        doc = document_from_layout(source, result)
        if name is not None:
            doc.extra["name"] = name
        # Persist per-region visual styling in the Document's extra band so
        # save/load + version snapshots keep recolored regions and highlights.
        if self._color_overrides:
            doc.extra["color_overrides"] = {
                str(k): v for k, v in sorted(self._color_overrides.items())
            }
        if self._highlights:
            doc.extra["highlights"] = [
                {"indices": list(h["indices"]), "color": h["color"]} for h in self._highlights
            ]
        if self._pair_symbols:
            doc.extra["pair_symbols"] = {
                pair_key(i, j): key for (i, j), key in sorted(self._pair_symbols.items())
            }
        return doc

    @classmethod
    def from_document(cls: type[ModelState], doc: Document) -> "EditorModel":
        """Build a model from a `Document`, re-running the never-silent gate.

        The stored coordinates/style are adopted verbatim, but the live
        `validate.never_silent_gate` ALWAYS re-validates them (the file's
        advisory checker block is not trusted): a clean layout is drawn as-is;
        an overlapping stored layout is adopted flagged (its `load_note` set),
        never presented as silently clean.

        Args:
            doc: The document to restore.

        Returns:
            A ready-to-edit `EditorModel`.
        """
        model = cls()
        model._adopt_document(doc)
        return cast("EditorModel", model)

    def _adopt_document(self: ModelState, doc: Document) -> str:
        """Restore `doc`'s coords/seq/style into this model (never-silent).

        Returns the load note (empty when the stored layout is clean).
        """
        structure = doc.source.structure
        self._preset = resolve_preset(doc.source.style_preset)
        self._ss = structure.ss or None
        self._seq = structure.seq or None
        self._clear_selection()
        self._restore_region_styling(doc)
        self._restore_pair_symbols(doc)
        # B2 (reactivity plan): this mutates the EXISTING model in place with
        # a new structure/length -- a `clear_reactivity()` hung off a GUI
        # handler would never run on this path (and undo/redo across an
        # adopt does the same). Stale reactivity must not ride onto a
        # different structure, so it is dropped HERE, not by the caller.
        # (Fields reset directly, not via `clear_reactivity()`: `self._x` is
        # still the OLD structure's coords at this point, so an immediate
        # `_recompute_colors()` would see a mismatched seq/coord length; the
        # branches below already call `_recompute_colors()` once coords are
        # updated. `_overlay_data`'s own length check is the second,
        # independent net either way.)
        self._reactivity = None
        self._reactivity_source = ""
        layout = doc.derived.layout
        if layout is None:
            # Source-only document: no stored coords, lay out fresh (gated by
            # the guaranteed pipeline exactly as `from_ss` does).
            fresh = type(self).from_ss(structure.ss, seq=self._seq)
            self._x, self._y = fresh._x, fresh._y
            self._node_r = fresh._node_r
            self._pair_map = fresh._pair_map
            self._crossing_pairs = fresh._crossing_pairs
            self._crossing_lines = fresh._crossing_lines
            self._tree = fresh._tree
            self._engine_name = fresh._engine_name
            self._flagged = fresh._flagged
            self._overlaps = list(fresh._overlaps)
            self._recompute_colors()
            self._prune_pair_symbols()
            self._load_note = ""
            self._set_baseline()
            return ""

        xs = [float(px) for px, _ in layout.coords]
        ys = [float(py) for _, py in layout.coords]
        self._x, self._y = xs, ys
        self._node_r = float(layout.node_r)
        self._pair_map = [int(v) for v in layout.pair_map]
        self._crossing_pairs = list(layout.crossing_pairs)
        self._crossing_lines = list(layout.crossing_lines)
        self._engine_name = layout.engine_name
        self._tree = build_structure_tree(self._pair_map)
        self._recompute_colors()
        self._prune_pair_symbols()
        # NEVER-SILENT: re-validate the stored coords live at the model's own
        # gate radius; the file's advisory `checker` block is ignored.
        clean, report, dirty = never_silent_gate(
            xs, ys, self._pair_map, self._crossing_lines, self._node_r, _TARGET_NODE_R
        )
        self._flagged = not clean
        self._overlaps = self._overlap_indices() if not clean else []
        self._load_note = "" if clean else _load_overlap_note(report, dirty)
        self._set_baseline()
        return self._load_note

    def relayout(
        self: ModelState,
        preset: StylePreset | None = None,
        layout_options: dict[str, str] | None = None,
    ) -> Result:
        """Re-run the guaranteed layout at the preset's geometry, never-silent.

        GEOMETRY knobs (node_r) change the checker's gate radius, so a fresh
        `layout_guaranteed` is run and its verdict adopted -- overlaps are
        never hidden by a visual-only path. Selection is cleared (coordinates
        are wholly replaced). Styling (palette/letters/connectors) carries
        over. Requires an `ss` (present for any `from_ss` model).

        Args:
            preset: Style preset to adopt first; `None` keeps the current one.
            layout_options: `layout_guaranteed` option keywords overriding
                `GUI_LAYOUT_OPTIONS` for this layout only.

        Returns:
            A `Result` mirroring the fresh layout's checker verdict.
        """
        if preset is not None:
            self._preset = preset
        if self._ss is None:
            return Result(self._flagged, list(self._overlaps))
        options = {**GUI_LAYOUT_OPTIONS, **(layout_options or {})}
        node_r = float(self._preset.layout_defaults.node_r)
        result = layout_guaranteed(self._ss, node_r=node_r, **options)
        self._x = [float(v) for v in result.x]
        self._y = [float(v) for v in result.y]
        self._node_r = float(result.node_r)
        self._pair_map = [int(v) for v in result.pair_map]
        self._crossing_pairs = list(result.crossing_pairs or [])
        self._crossing_lines = list(result.crossing_lines or [])
        self._tree = build_structure_tree(self._pair_map)
        self._engine_name = result.engine_name
        self._clear_selection()
        self._recompute_colors()
        self._prune_pair_symbols()
        self._flagged = bool(result.flagged) or len(self._overlap_indices()) > 0
        self._overlaps = self._overlap_indices() if self._flagged else []
        self._set_baseline()
        return Result(self._flagged, list(self._overlaps))
