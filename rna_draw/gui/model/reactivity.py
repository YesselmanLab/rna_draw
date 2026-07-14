"""`ReactivityMixin`: load/clear a DMS/SHAPE overlay on the live model.

Bridges `rna_draw.reactivity` (the sniffing loader) into the editor: loading
is all-or-nothing (a bad file raises and mutates NOTHING), and the loaded
values are display-only (`_overlay_data` feeds `StyleMixin._recompute_colors`
via the shared colorer, exactly like a `render_type` scheme -- no coordinate
is ever read or written here).

Reactivity is deliberately left OUT of undo/redo (`HistoryMixin._capture_state`
never touches `_reactivity`): capturing it there would mean an unrelated
geometry undo could silently drop data the user just loaded, which is the
opposite of what this feature is for. The trade-off is covered by a second,
independent guarantee (B2): `_overlay_data` refuses to draw whenever the
loaded values' length no longer matches the live structure, so a stale load
surviving an undo/redo or a document adopt can never land on the wrong
residues -- it simply stops rendering until reloaded.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from rna_draw.data import Data
from rna_draw.reactivity import ColumnSpec, align_to_structure, load_reactivity

from .style import resolved_view

if TYPE_CHECKING:
    from ._typing import ModelState


class ReactivityMixin:
    """`EditorModel` mixin: load/clear/summarize a reactivity overlay."""

    # Bare class-level annotations (no runtime effect): without them mypy
    # infers a narrower type for THIS class from the assignments below,
    # which then conflicts with the wider type `EditorModel.__init__`
    # declares for the same attribute (the mixin-typing pattern `io.py`
    # already uses for `_tree`).
    _reactivity: list[float | None] | None
    _reactivity_source: str

    def load_reactivity_file(self: ModelState, path: str, columns: ColumnSpec | None = None) -> str:
        """Load, align, and adopt a reactivity file onto the live structure.

        All-or-nothing: on a raise, nothing about the model is mutated (the
        parse and the alignment both run against the CURRENT structure
        before anything is assigned).

        Args:
            path: Path to the reactivity file.
            columns: Optional column-role/base override for an ambiguous file.

        Returns:
            A note string (the alignment's non-fatal warnings, joined);
            `""` when the load was clean.

        Raises:
            ReactivityError: the file cannot be parsed or does not fit the
                current structure (wrong length, ambiguous/wrong base, a
                sequence disagreement, or all values missing).
        """
        parsed = load_reactivity(path, columns=columns)
        alignment = align_to_structure(parsed, len(self._x), seq=self._seq)
        self._reactivity = alignment.values
        self._reactivity_source = path
        self._recompute_colors()
        return "; ".join(alignment.warnings)

    def clear_reactivity(self: ModelState) -> None:
        """Drop any loaded reactivity overlay and revert to the scheme fill."""
        self._reactivity = None
        self._reactivity_source = ""
        self._recompute_colors()

    @property
    def reactivity_summary(self: ModelState) -> dict | None:
        """`{source, covered, total, vmin, vmax}` for the loaded reactivity.

        Reflects whether data is LOADED and still valid for this structure
        -- independent of the "Overlay" display toggle, so the panel can
        show "60/71 residues covered" before the user switches the overlay
        on. `None` when nothing is loaded, or (B2) the loaded reactivity no
        longer matches the live structure's length.
        """
        values = self._valid_reactivity()
        if values is None:
            return None
        defined = [v for v in values if v is not None]
        return {
            "source": self._reactivity_source,
            "covered": len(defined),
            "total": len(values),
            "vmin": min(defined) if defined else None,
            "vmax": max(defined) if defined else None,
        }

    def _valid_reactivity(self: ModelState) -> list[float | None] | None:
        """`_reactivity`, or `None` if absent or its length no longer matches.

        The B2 invalidation guarantee: a stale load surviving a document
        adopt or an undo/redo is length-gated here so it can never be drawn
        against the wrong residues -- it simply stops being "loaded" until
        the user reloads it for the new structure.
        """
        if self._reactivity is None or len(self._reactivity) != len(self._x):
            return None
        return self._reactivity

    def _overlay_data(self: ModelState) -> Data | None:
        """Build the overlay `Data` from the current view band, or `None`.

        `None` when overlay display is off, or `_valid_reactivity` is
        `None` (nothing loaded / stale for this structure, B2).
        """
        values = self._valid_reactivity()
        if values is None:
            return None
        view = resolved_view(self._preset)
        if not view.get("data_overlay", False):
            return None
        return Data.from_values(
            values,
            palette=view.get("data_palette"),
            vmin=view.get("data_vmin"),
            vmax=view.get("data_vmax"),
            ignore_restype=view.get("data_ignore_restype") or None,
        )


__all__ = ["ReactivityMixin"]
