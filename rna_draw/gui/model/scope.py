"""Stylize's unified click-then-widen selection: `Scope` + `ScopeMixin`.

Stylize deletes the "Click selects: Residue | Helix | Motif" combo (Arrange
keeps `select_at`/`granularity` untouched -- see `selection.py`). Instead a
plain click selects a RESIDUE and REPLACES the current selection; clicking
the SAME thing again WIDENS the scope (residue -> its helix, or its loop if
unpaired -> all -> deselect); a Shift-click ADDS/REMOVES a hand-picked set
(kind ``"range"``, reusing `SelectionMixin.select_indices` -- no new kind).
`ScopeMixin` is a 9th `EditorModel` mixin (same mixin/mypy pattern as
`SelectionMixin`), built entirely on EXISTING selection primitives
(`_select_residue`, `_helix_indices`, `select_pair`, `select_indices`) -- it
adds no new geometry and only one new bit of state, `_sel_anchor` (see
`core.py`).

Mirrors `.claude/mockups/stylize_redesign.html`'s `clickNt`/`addToSel`/
`crumbs` JS -- that file is the interaction truth this module implements.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

from rna_draw.layout.structure_tree import Loop

from .selection import Selection

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState


@dataclass(frozen=True)
class Scope:
    """One breadcrumb chip: a scope the current selection could jump to.

    Args:
        key: ``"residue"`` | ``"pair"`` | ``"helix"`` | ``"loop"`` | ``"all"``.
        label: Display text (e.g. ``"Residue 20"``, ``"Junction"``).
        active: Whether this chip IS the current selection's scope.
    """

    key: str
    label: str
    active: bool


def _loop_label(loop: Loop) -> str:
    """Classify `loop`'s shape into the breadcrumb's loop-scope label.

    ``closing_pair is None`` is the exterior loop; otherwise the label comes
    from how many child branches hang off it (0/1/2+), matching the spec's
    Hairpin / Interior loop / Junction naming.
    """
    if loop.closing_pair is None:
        return "Exterior"
    if len(loop.children) == 0:
        return "Hairpin"
    if len(loop.children) == 1:
        return "Interior loop"
    return "Junction"


class ScopeMixin:
    """`EditorModel` mixin: Stylize's click-then-widen selection + breadcrumb."""

    # Bare class-level annotations (no runtime effect) so mypy infers the
    # correct Optional-typed attribute for THIS class from every assignment
    # below -- the same trick `SelectionMixin` uses (see selection.py):
    # without them mypy would infer a narrower non-Optional type from the
    # first plain assignment it sees here (e.g. `self._sel_kind = "helix"`),
    # which then conflicts with the wider Optional type `EditorModel.__init__`
    # declares for the same attribute.
    _sel_anchor: int | None
    _sel_kind: str | None
    _sel_loop: Loop | None

    @property
    def sel_anchor(self: ModelState) -> int | None:
        """The residue the CURRENT selection was resolved from, or ``None``.

        ``None`` for a hand-picked (Shift-click / box) set -- it has no
        single anchor, so `scope_path` returns ``[]`` for it.
        """
        return self._sel_anchor

    def click_select(self: ModelState, index: int, additive: bool = False) -> Selection | None:
        """Resolve one Stylize click: replace, widen, or (Shift) toggle.

        Args:
            index: The clicked nucleotide index.
            additive: Shift-click -- toggle `index` into/out of a hand-picked
                set instead of replacing/widening (see `_toggle_index`).

        Returns:
            The new `Selection`, or ``None`` when the click clears it.
        """
        if self._tree is None or not (0 <= index < len(self._pair_map)):
            self.deselect()
            return None
        if additive:
            return self._toggle_index(index)
        kind = self._sel_kind
        if kind is not None and kind != "range" and index in self._sel_indices:
            return self._widen_from(index, kind)
        return self._select_scope_residue(index)

    def select_scope(self: ModelState, key: str) -> Selection | None:
        """Jump the current anchor to breadcrumb scope `key` (a chip click)."""
        if self._sel_anchor is None:
            return None
        return self._apply_scope(self._sel_anchor, key)

    def scope_path(self: ModelState) -> list[Scope]:
        """The breadcrumb for the current selection, built from its anchor.

        Only offers scopes that ACTUALLY EXIST at the anchor -- a `Pair`/
        `Helix` chip only when it is paired, a loop chip only when it is
        not (a residue is never both) -- see the mockup's `crumbs()`. Empty
        for a hand-picked set (`_sel_anchor is None`).
        """
        a = self._sel_anchor
        if a is None or not (0 <= a < len(self._pair_map)):
            return []
        kind = self._sel_kind
        path = [Scope("residue", f"Residue {a + 1}", kind == "residue")]
        if self._pair_map[a] != -1:
            path.append(Scope("pair", "Pair", kind == "pair"))
            path.append(Scope("helix", "Helix", kind == "helix"))
        else:
            path.append(Scope("loop", _loop_label(self._loop_for(a)), kind == "loop"))
        path.append(Scope("all", "All", kind == "all"))
        return path

    # -- widen ladder ---------------------------------------------------

    def _widen_from(self: ModelState, index: int, kind: str) -> Selection | None:
        """Widen the scope containing `index` one step (the mockup's ladder).

        ``residue``/``pair`` -> the whole helix if paired, else the loop;
        ``helix``/``loop`` -> ``all``; ``all`` -> deselect (the cycle ends).
        """
        if kind in ("residue", "pair"):
            if self._pair_map[index] != -1:
                return self._select_scope_helix(index)
            return self._select_scope_loop(index)
        if kind in ("helix", "loop"):
            return self._select_scope_all(index)
        self.deselect()
        return None

    def _apply_scope(self: ModelState, anchor: int, key: str) -> Selection | None:
        """Select `key`'s scope at `anchor` (a breadcrumb chip jump)."""
        if key == "residue":
            return self._select_scope_residue(anchor)
        if key == "pair":
            partner = self._pair_map[anchor]
            return None if partner == -1 else self._select_scope_pair(anchor, partner)
        if key == "helix":
            return None if self._pair_map[anchor] == -1 else self._select_scope_helix(anchor)
        if key == "loop":
            return self._select_scope_loop(anchor)
        if key == "all":
            return self._select_scope_all(anchor)
        return None

    # -- multi-select (Shift-click) --------------------------------------

    def _toggle_index(self: ModelState, index: int) -> Selection | None:
        """Shift-click: toggle `index` into/out of a hand-picked set.

        Nothing selected -> a plain residue select; the result shrinking to
        one member collapses back to a residue select (so the breadcrumb +
        full residue verbs return); emptying it deselects.
        """
        current = set(self._sel_indices)
        if not current:
            return self._select_scope_residue(index)
        if index in current:
            current.discard(index)
        else:
            current.add(index)
        if not current:
            self.deselect()
            return None
        if len(current) == 1:
            return self._select_scope_residue(next(iter(current)))
        return self.select_indices(current)

    # -- scope resolvers (each sets `_sel_anchor`) -----------------------

    def _select_scope_residue(self: ModelState, index: int) -> Selection:
        sel = self._select_residue(index)
        self._sel_anchor = index
        return sel

    def _select_scope_pair(self: ModelState, i: int, j: int) -> Selection | None:
        return self.select_pair(i, j)  # sets `_sel_anchor` itself; see selection.py

    def _select_scope_helix(self: ModelState, index: int) -> Selection:
        """The WHOLE physical helix `index` pairs into -- highlight-only.

        Sets no `_pivot`/`_sel_start`/`_sel_end`, so `EditorModel.selection`
        stays ``None`` and `can_flip()` stays False: a Stylize helix scope
        can never arm Arrange's rotate (see `test_stylize_helix_scope_arms_no_rotation`).
        """
        indices = self._helix_indices(index)
        self._clear_selection()
        self._sel_indices = set(indices)
        self._sel_kind = "helix"
        self._sel_anchor = index
        return Selection("helix", sorted(indices))

    def _select_scope_loop(self: ModelState, index: int) -> Selection:
        loop = self._loop_for(index)
        members = self._loop_member_set(loop)
        self._clear_selection()
        self._sel_loop = loop
        self._sel_indices = set(members)
        self._sel_kind = "loop"
        self._sel_anchor = index
        return Selection("loop", sorted(members))

    def _select_scope_all(self: ModelState, index: int) -> Selection:
        self._clear_selection()
        self._sel_indices = set(range(len(self._pair_map)))
        self._sel_kind = "all"
        self._sel_anchor = index
        return Selection("all", sorted(self._sel_indices))


__all__ = ["Scope", "ScopeMixin"]
