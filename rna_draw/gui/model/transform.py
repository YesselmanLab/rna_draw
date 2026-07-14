"""Rigid moves (rotate/translate/move-residue/flip/nudge/reset) and the
never-silent contract.

`_commit`/`_scaled_params`/`_overlap_indices` are the SINGLE home of the
never-silent contract for committed moves: every commit re-checks in-process
via the REAL native overlap kernel (`rna_draw.overlap_native.check_overlaps_native`)
at the layout's own SCALED `node_r`. `history.HistoryMixin._restore_state`
keeps its OWN separate re-check for restored states -- do not consolidate.
The whole-DRAWING rigid ops (`flip_drawing`, `orient_layout`) live in the
sibling `arrange.LayoutOpsMixin` instead of here -- see that module.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

from rna_draw.gui.hinge import redistribute_loop
from rna_draw.layout.base import params_at_node_r
from rna_draw.layout.postpass import rotate_range, translate_range, witness_nucleotides
from rna_draw.overlap import OverlapParams, check_overlaps
from rna_draw.overlap_native import check_overlaps_native

from .constants import _TARGET_NODE_R, NUDGE_FRACTION, _normalize_pi
from .geometry import reflect_indices, translate_indices

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState


@dataclass
class Result:
    """Outcome of a committed rigid move.

    Args:
        flagged: True iff the native checker found >=1 overlap in the
            committed geometry (never presented as clean when True).
        overlaps: Offending nucleotide indices (for red tinting), empty
            when `flagged` is False.
    """

    flagged: bool
    overlaps: list[int]


class TransformMixin:
    """`EditorModel` mixin: rigid moves + the never-silent commit/re-check."""

    def _scaled_params(self: ModelState) -> OverlapParams:
        """Checker params at the layout's actual ``node_r`` (the gate radius)."""
        return params_at_node_r(OverlapParams(node_r=_TARGET_NODE_R), self._node_r)

    def _overlap_indices(self: ModelState) -> list[int]:
        """Offending nucleotide indices from the definitional checker's witnesses."""
        if len(self._x) < 2:
            return []
        report = check_overlaps(self._x, self._y, self._pair_map, self._scaled_params())
        idx: set[int] = set()
        for w in report.witnesses:
            ka, kb = witness_nucleotides(w, self._pair_map)
            idx.add(ka)
            idx.add(kb)
        return sorted(idx)

    def rotate_selection(self: ModelState, angle: float, redistribute: bool = True) -> Result:
        """Rotate the selected helix about its pivot, redistribute, re-check, commit.

        The helix's rigid slice is rotated about the parent-loop center
        exactly as before; then, unless ``redistribute`` is False, the
        parent loop's unpaired members are re-spaced evenly on the loop
        circle so the loop stays a clean, compact ring instead of distorting
        (the VARNA hinge; see `rna_draw.gui.hinge.redistribute_loop`). Only
        the dragged helix moves -- sibling helices and the loop's closing
        pair are untouched. When the parent loop has no unpaired members
        (e.g. a stacked-pair continuation), redistribution is a no-op and
        this is a pure rigid rotation.

        Args:
            angle: Rotation angle in radians (counter-clockwise positive).
            redistribute: When True (default), re-space the parent loop's
                unpaired members after rotating. Pass False for a pure
                rigid-slice rotation (the pre-hinge behaviour).

        Returns:
            A `Result` reflecting the native checker's verdict on the
            committed geometry.
        """
        if self._sel_start is None or self._pivot is None:
            return Result(self._flagged, list(self._overlaps))
        angle = self._clamp_rotation(angle)
        cx, cy = self._pivot
        nx, ny = rotate_range(self._x, self._y, self._sel_start, self._sel_end, cx, cy, angle)
        if redistribute and self._sel_loop is not None:
            nx, ny = redistribute_loop(self._sel_loop, nx, ny, (cx, cy))
        return self._commit(nx, ny)

    def translate_selection(self: ModelState, dx: float, dy: float) -> Result:
        """Rigidly translate the selected helix, re-check, commit.

        Args:
            dx: Translation along engine x.
            dy: Translation along engine y.

        Returns:
            A `Result` reflecting the native checker's verdict.
        """
        if self._sel_start is None:
            return Result(self._flagged, list(self._overlaps))
        nx, ny = translate_range(self._x, self._y, self._sel_start, self._sel_end, dx, dy)
        return self._commit(nx, ny)

    def _clamp_rotation(self: ModelState, angle: float) -> float:
        """Clamp a requested rotation so the helix stays in its allowed band.

        Reads the helix base's CURRENT deviation from the reference direction
        (armed in `_arm_rotation_clamp`) and returns the largest rotation that
        keeps the cumulative deviation within ``[lo, hi]``. A request beyond
        the bound is clamped to stop AT the limit (the helix never flips or
        jumps); a request within the band is returned unchanged.
        """
        if self._sel_ref_angle is None or self._sel_start is None or self._pivot is None:
            return angle
        cx, cy = self._pivot
        mx = (self._x[self._sel_start] + self._x[self._sel_end]) / 2.0
        my = (self._y[self._sel_start] + self._y[self._sel_end]) / 2.0
        cur_dev = _normalize_pi(math.atan2(my - cy, mx - cx) - self._sel_ref_angle)
        target = min(self._sel_dev_hi, max(self._sel_dev_lo, cur_dev + angle))
        return target - cur_dev

    def move_residue(self: ModelState, index: int, x: float, y: float) -> Result:
        """Free-form move a SINGLE nucleotide to ``(x, y)``, re-check, commit.

        The residue-granularity edit: only nucleotide ``index`` moves (to the
        given engine-space position); every other coordinate is untouched. The
        never-silent native re-check runs on the committed geometry exactly as
        for the rigid helix moves, so an overlap the drag creates is flagged.

        Args:
            index: Nucleotide index to move.
            x: New engine-space x-coordinate.
            y: New engine-space y-coordinate.

        Returns:
            A `Result` reflecting the native checker's verdict.
        """
        if not (0 <= index < len(self._x)):
            return Result(self._flagged, list(self._overlaps))
        nx, ny = list(self._x), list(self._y)
        nx[index], ny[index] = float(x), float(y)
        return self._commit(nx, ny)

    def _set_baseline(self: ModelState) -> None:
        """Snapshot the current coords as the "as laid out" baseline.

        `reset_selection` splices this back in for exactly the selected
        indices. Called at every point geometry is authored wholesale
        (`from_ss`/`relayout`/`_adopt_document`) -- see `io.py`.
        """
        self._base_x = list(self._x)
        self._base_y = list(self._y)

    def nudge_step(self: ModelState) -> float:
        """Fine-move distance, in engine units, for one `nudge_selection` call."""
        return self._node_r * NUDGE_FRACTION

    def can_flip(self: ModelState) -> bool:
        """True iff mirroring the current selection cannot be forced to cross.

        A reflection of an INTERIOR helix slice necessarily drags its two
        flanking backbone bonds across the mirror axis (a real crossing --
        see `flip_selection`'s docstring); this is True only for a HELIX
        selection (a pivot is armed) whose slice touches a chain end
        (`start == 0` or `end == n - 1`, just one flanking bond, provably
        clean). Elsewhere the panel should disable Flip and offer
        `flip_drawing` instead.
        """
        if (
            self._sel_kind != "helix"
            or self._pivot is None
            or self._sel_start is None
            or self._sel_end is None
        ):
            return False
        return self._sel_start == 0 or self._sel_end == len(self._x) - 1

    def flip_selection(self: ModelState) -> Result:
        """Mirror the selected helix slice across its junction axis.

        The axis is the line through the pivot (`_pivot`, the parent-loop
        center) and the slice's base-pair midpoint. HONEST: for a
        doubly-attached (interior) helix this reflection is topologically
        forced to cross the two flanking backbone bonds at the junction, so
        the commit is FLAGGED -- this is never silently reported clean, by
        design. Callers should gate the control on `can_flip()` and offer
        `flip_drawing` instead when it is False. A no-op (returning the
        current verdict unchanged) without an armed helix selection, or when
        the pivot coincides with the midpoint (a degenerate axis).
        """
        if self._sel_start is None or self._sel_end is None or self._pivot is None:
            return Result(self._flagged, list(self._overlaps))
        cx, cy = self._pivot
        mx = (self._x[self._sel_start] + self._x[self._sel_end]) / 2.0
        my = (self._y[self._sel_start] + self._y[self._sel_end]) / 2.0
        if mx == cx and my == cy:
            return Result(self._flagged, list(self._overlaps))
        indices = range(self._sel_start, self._sel_end + 1)
        nx, ny = reflect_indices(self._x, self._y, indices, cx, cy, mx - cx, my - cy)
        return self._commit(nx, ny)

    def nudge_selection(self: ModelState, dx: float, dy: float) -> Result:
        """Rigidly translate every selected index by `(dx, dy)` (engine space, y-up).

        Args:
            dx: Translation along engine x.
            dy: Translation along engine y.

        Returns:
            A `Result` reflecting the native checker's verdict. A no-op
            (current verdict unchanged) with nothing selected.
        """
        if not self._sel_indices:
            return Result(self._flagged, list(self._overlaps))
        nx, ny = translate_indices(self._x, self._y, self._sel_indices, dx, dy)
        return self._commit(nx, ny)

    def can_reset(self: ModelState) -> bool:
        """True iff a baseline exists, matches the live length, and something's selected."""
        return bool(self._base_x) and len(self._base_x) == len(self._x) and bool(self._sel_indices)

    def reset_selection(self: ModelState) -> Result:
        """Restore the BASELINE coordinates for exactly the selected indices.

        Nothing else moves -- an Arrange op must never move geometry the
        user did not select, so the parent loop's redistributed spacing (if
        any) is deliberately left as-is. Re-arms the rotation clamp when a
        helix is selected, so a subsequent drag measures its band from the
        restored pose. A no-op (current verdict unchanged) when
        `can_reset()` is False.
        """
        if not self.can_reset():
            return Result(self._flagged, list(self._overlaps))
        nx, ny = list(self._x), list(self._y)
        for i in self._sel_indices:
            nx[i] = self._base_x[i]
            ny[i] = self._base_y[i]
        result = self._commit(nx, ny)
        if (
            self._sel_kind == "helix"
            and self._sel_start is not None
            and self._sel_end is not None
            and self._pivot is not None
        ):
            self._arm_rotation_clamp(self._sel_start, self._sel_end, self._pivot, self._sel_loop)
        return result

    def _commit(self: ModelState, nx: list[float], ny: list[float]) -> Result:
        """Commit new coordinates after the never-silent native re-check.

        The authoritative verdict always comes from
        `check_overlaps_native` at the scaled gate radius -- a committed
        layout is never reported clean without that check.
        """
        count = check_overlaps_native(nx, ny, self._pair_map, self._scaled_params())
        self._x, self._y = nx, ny
        self._flagged = count > 0
        self._overlaps = self._overlap_indices() if self._flagged else []
        return Result(self._flagged, list(self._overlaps))
