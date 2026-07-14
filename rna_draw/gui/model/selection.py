"""Click-to-select resolution: helix/residue/motif granularity + rotation clamp.

`Selection` is the resolved-click return value; `SelectionMixin` owns the
`EditorModel` methods that mutate selection state and arm the rotation clamp
band that `transform.TransformMixin._clamp_rotation` reads.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

from rna_draw.layout.structure_tree import Loop, loop_center

from .constants import _NEIGHBOR_MARGIN, MAX_HELIX_ROTATION, _normalize_pi

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState


@dataclass
class Selection:
    """A resolved click selection at a chosen granularity.

    Args:
        kind: Arrange/Build's granularity path is ``"residue"`` (a single
            nucleotide), ``"helix"`` (the enclosing stem slice, the only
            rotatable selection), or ``"motif"`` (the enclosing loop /
            structural element); box/marquee select is ``"range"``. Stylize's
            unified click-then-widen path (`scope.ScopeMixin`) adds
            ``"pair"`` (a clicked rung), ``"helix"``/``"loop"`` (a widened
            scope -- NOT rotatable, unlike Arrange's ``"helix"``, since it
            never sets `pivot`/`start`/`end`), and ``"all"``.
        indices: The selected nucleotide indices (sorted).
        pivot: Rotation pivot in engine space; set only for a ``"helix"``
            selection (``None`` otherwise -- residues and motifs do not rotate).
        start: First index of the contiguous helix slice (``"helix"`` only).
        end: Last index of the contiguous helix slice (``"helix"`` only).
    """

    kind: str
    indices: list[int]
    pivot: tuple[float, float] | None = None
    start: int | None = None
    end: int | None = None


class SelectionMixin:
    """`EditorModel` mixin: click-to-select resolution + rotation-clamp arming."""

    # Bare class-level annotations (no runtime effect) so mypy infers the
    # correct Optional-typed attribute for THIS class from every assignment
    # below -- without them mypy infers a narrower non-Optional type from the
    # first plain assignment it sees, which then conflicts with the wider
    # Optional type `EditorModel.__init__` declares for the same attribute.
    _pivot: tuple[float, float] | None
    _sel_kind: str | None
    _sel_ref_angle: float | None
    _sel_pair: tuple[int, int] | None
    _sel_anchor: int | None

    @property
    def selection(self: ModelState) -> tuple[int, int] | None:
        """The selected helix slice ``(start, end)`` or ``None``."""
        if self._sel_start is None or self._sel_end is None:
            return None
        return self._sel_start, self._sel_end

    @property
    def pivot(self: ModelState) -> tuple[float, float] | None:
        """The current rotation pivot in engine space, or ``None``."""
        return self._pivot

    @property
    def sel_indices(self: ModelState) -> list[int]:
        """The currently highlighted nucleotide indices (sorted)."""
        return sorted(self._sel_indices)

    @property
    def sel_kind(self: ModelState) -> str | None:
        """The current selection kind (``"residue"``/``"helix"``/``"motif"``) or ``None``."""
        return self._sel_kind

    @property
    def sel_pair(self: ModelState) -> tuple[int, int] | None:
        """The currently selected base pair ``(min, max)``, or ``None``."""
        return self._sel_pair

    def select_pair(self: ModelState, i: int, j: int) -> Selection | None:
        """Select base pair ``(i, j)``: both partners highlight, nothing rotates.

        A NEW `sel_kind` ("pair"), not a new concept: it reuses the existing
        highlighted-set machinery (`_sel_indices`) so both partners highlight
        for free. `_sel_start`/`_sel_end`/`_pivot` stay ``None`` so a pair
        selection can never arm a rotate or drag handle. Sets `_sel_anchor`
        to the lower index -- a rung click is the ONLY way to reach kind
        ``"pair"``, and Stylize's breadcrumb (`scope.ScopeMixin`) needs an
        anchor to offer the ``Helix`` widen step afterward.

        Args:
            i: One index of the pair.
            j: The other index of the pair.

        Returns:
            A `Selection` of kind ``"pair"``, or ``None`` (selection cleared)
            when ``(i, j)`` is not an actual pair in the current structure.
        """
        lo, hi = (i, j) if i < j else (j, i)
        if not (0 <= lo < len(self._pair_map)) or self._pair_map[lo] != hi:
            self._clear_selection()
            return None
        self._clear_selection()
        self._sel_indices = {lo, hi}
        self._sel_kind = "pair"
        self._sel_pair = (lo, hi)
        self._sel_anchor = lo
        return Selection("pair", sorted(self._sel_indices))

    def select(self: ModelState, index: int) -> tuple[int, int, tuple[float, float]] | None:
        """Select the innermost helix containing ``index`` and set its pivot.

        Back-compat entry point (helix granularity); `select_at` is the
        general form.

        Args:
            index: Clicked nucleotide index.

        Returns:
            ``(start, end, (cx, cy))`` -- the contiguous helix slice and its
            parent-loop-center pivot -- or ``None`` if ``index`` is an
            exterior/unpaired nucleotide inside no helix (selection cleared).
        """
        if self._tree is None or not (0 <= index < len(self._pair_map)):
            self._clear_selection()
            return None
        sel = self._select_helix(index)
        if sel is None:
            return None
        return sel.start, sel.end, sel.pivot

    def select_at(self: ModelState, index: int, granularity: str = "helix") -> Selection | None:
        """Resolve a click to a selection at the requested granularity.

        Args:
            index: Clicked nucleotide index.
            granularity: ``"residue"`` (just this nucleotide), ``"helix"``
                (the enclosing stem slice), or ``"motif"`` (the enclosing
                loop's members, or the helix when clicked on a stem).

        Returns:
            A `Selection`, or ``None`` when nothing resolves (e.g. a helix
            request on an exterior/unpaired nucleotide); selection cleared.
        """
        if self._tree is None or not (0 <= index < len(self._pair_map)):
            self._clear_selection()
            return None
        if granularity == "residue":
            return self._select_residue(index)
        if granularity == "motif":
            return self._select_motif(index)
        return self._select_helix(index)

    def select_indices(self: ModelState, indices) -> Selection:
        """Select an arbitrary SET of nucleotide indices (box/marquee select).

        The generic set selection used by the view's rubber-band tool: the
        given indices become the highlighted set (kind ``"range"``), replacing
        any prior selection. Out-of-range indices are dropped. No pivot/handle
        is armed (a range is highlight-only, like a motif); the scene tints the
        set teal via the ``selected`` list. This is the clean selected-set API
        a per-region styling pass consumes (see `sel_indices`/`sel_kind`).

        Args:
            indices: Any iterable of nucleotide indices.

        Returns:
            A `Selection` of kind ``"range"`` over the valid indices.
        """
        n = len(self._pair_map)
        valid = {int(i) for i in indices if 0 <= int(i) < n}
        self._clear_selection()
        self._sel_indices = valid
        self._sel_kind = "range"
        return Selection("range", sorted(valid))

    def _select_helix(self: ModelState, index: int) -> Selection | None:
        """Select the innermost enclosing helix slice and arm its rotation clamp."""
        stack = self._tree.enclosing_pairs.get(index, [])
        if not stack:
            self._clear_selection()
            return None
        start, end = stack[-1]
        parent_pair = stack[-2] if len(stack) >= 2 else None
        parent_loop = self._tree.loop_by_closing_pair.get(parent_pair)
        if parent_loop is not None and parent_loop.members:
            try:
                pivot = loop_center(parent_loop.members, self._x, self._y)
            except ValueError:
                pivot = self._centroid()
        else:
            pivot = self._centroid()
        self._clear_selection()
        self._sel_start, self._sel_end, self._pivot = start, end, pivot
        self._sel_loop = parent_loop
        self._sel_indices = set(range(start, end + 1))
        self._sel_kind = "helix"
        self._arm_rotation_clamp(start, end, pivot, parent_loop)
        return Selection("helix", sorted(self._sel_indices), pivot, start, end)

    def _select_residue(self: ModelState, index: int) -> Selection:
        """Select a single nucleotide (free-form draggable, no rotation)."""
        self._clear_selection()
        self._sel_indices = {index}
        self._sel_kind = "residue"
        return Selection("residue", [index])

    def _helix_indices(self: ModelState, index: int) -> set[int]:
        """Every index of the WHOLE physical helix that ``index`` pairs into.

        Walks outward from ``index``'s base pair while consecutive pairs stack
        (``pair_map[a-1] == b+1``) to the helix's outermost rung, then inward
        counting the stacked run -- so the result is BOTH strands of the entire
        contiguous stacked-pair helix (not just the one base pair, and not the
        branch-with-enclosed-loops the rotatable helix slice covers).
        """
        partner = self._pair_map[index]
        a, b = (index, partner) if index < partner else (partner, index)
        # Climb to the outermost stacked rung.
        while a - 1 >= 0 and b + 1 < len(self._pair_map) and self._pair_map[a - 1] == b + 1:
            a, b = a - 1, b + 1
        # Descend the stacked run, collecting both strands.
        indices: set[int] = set()
        while a < b and self._pair_map[a] == b:
            indices.add(a)
            indices.add(b)
            a, b = a + 1, b - 1
        return indices

    def _select_motif(self: ModelState, index: int) -> Selection:
        """Select the structural element under the click.

        On a stem (paired nucleotide) this is the WHOLE HELIX -- both strands
        of the maximal contiguous stacked-pair run through ``index`` (see
        `_helix_indices`), highlighted but NOT rotatable. On a loop (unpaired
        nucleotide) it is the enclosing loop's members plus the base pairs of
        any child stems, so the whole junction ring highlights.
        """
        if self._pair_map[index] != -1:
            helix = self._helix_indices(index)
            self._clear_selection()
            self._sel_indices = set(helix)
            self._sel_kind = "motif"
            return Selection("motif", sorted(helix))
        loop = self._loop_for(index)
        members = self._loop_member_set(loop)
        self._clear_selection()
        self._sel_loop = loop
        self._sel_indices = set(members)
        self._sel_kind = "motif"
        return Selection("motif", sorted(members))

    def _loop_for(self: ModelState, index: int) -> Loop:
        """The `Loop` directly enclosing ``index`` (the exterior loop if none)."""
        stack = self._tree.enclosing_pairs.get(index, [])
        closing = stack[-1] if stack else None
        return self._tree.loop_by_closing_pair.get(closing) or self._tree.exterior

    def _loop_member_set(self: ModelState, loop: Loop) -> set[int]:
        """``loop``'s own members plus each child branch's FAR endpoint.

        `Loop.members` already carries each child's NEAR endpoint
        (`child.start`; see `structure_tree.Loop`'s docstring), so this rounds
        the ring out with `child.end` -- both ends of every stem hanging off
        the loop highlight together. Shared by `_select_motif` (an unpaired
        click) and `scope.ScopeMixin`'s loop-widen step; the mockup builds
        this exact set (`LOOP[l]` there is precomputed, but the shape is the
        same "loop members + child far endpoints" ring).
        """
        members = set(loop.members)
        for child in loop.children:
            members.add(child.end)
        return members

    def _arm_rotation_clamp(
        self: ModelState, start: int, end: int, pivot: tuple[float, float], loop: Loop | None
    ) -> None:
        """Record the helix's reference direction + allowed deviation band.

        The reference is the direction from ``pivot`` to the helix base
        midpoint at selection. The band is ``[-MAX, +MAX]`` tightened by each
        neighbouring anchor on the parent loop (sibling stems and the loop's
        closing pair), so the helix cannot rotate past a sibling.
        """
        cx, cy = pivot
        mx, my = (self._x[start] + self._x[end]) / 2.0, (self._y[start] + self._y[end]) / 2.0
        ref = math.atan2(my - cy, mx - cx)
        lo, hi = -MAX_HELIX_ROTATION, MAX_HELIX_ROTATION
        if loop is not None:
            anchors: set[int] = set()
            if loop.closing_pair is not None:
                anchors.update(loop.closing_pair)
            for child in loop.children:
                anchors.add(child.start)
                anchors.add(child.end)
            anchors.discard(start)
            anchors.discard(end)
            for a in anchors:
                if not (0 <= a < len(self._x)):
                    continue
                dev = _normalize_pi(math.atan2(self._y[a] - cy, self._x[a] - cx) - ref)
                if dev > 0.0:
                    hi = min(hi, max(0.0, dev - _NEIGHBOR_MARGIN))
                elif dev < 0.0:
                    lo = max(lo, min(0.0, dev + _NEIGHBOR_MARGIN))
        self._sel_ref_angle = ref
        self._sel_dev_lo, self._sel_dev_hi = lo, hi

    def deselect(self: ModelState) -> None:
        """Clear the current selection and pivot."""
        self._clear_selection()

    def _clear_selection(self: ModelState) -> None:
        self._sel_start = self._sel_end = None
        self._pivot = None
        self._sel_loop = None
        self._sel_indices = set()
        self._sel_kind = None
        self._sel_pair = None
        self._sel_anchor = None
        self._sel_ref_angle = None
        self._sel_dev_lo = self._sel_dev_hi = 0.0
