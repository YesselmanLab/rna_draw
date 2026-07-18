"""Whole-drawing ops: flip, layout-template orientation, spacing scale, compact.

`LayoutOpsMixin` holds the `EditorModel` ops that move the ENTIRE drawing at
once. `flip_drawing`/`orient_layout` are exact isometries, so neither can
ever CREATE an overlap; `scale_spacing` and `compact_layout` are NOT
isometries and CAN (`scale_spacing` scaling down with `node_r` fixed;
`compact_layout` fanning domains apart onto an arc -- see that method's
docstring). All four still route through `transform.TransformMixin._commit`,
the model's single never-silent re-check gate, per the module's contract.

HONEST CAVEAT (read before wiring a "Layout template" control):
`rna_draw.layout.base.LayoutEngine` is `layout(secstruct) -> (x, y)` --
there is no orientation/template/start-angle parameter anywhere in the
engines. "Layout template" in the Arrange panel is therefore a rigid
POST-LAYOUT ROTATION of the finished drawing onto its principal axis, not a
re-layout; see `orient_layout`.
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from rna_draw.layout.arc_compact import curl_exterior_onto_arc, top_level_domains
from rna_draw.layout.postpass import rotate_range

from .constants import LAYOUT_TEMPLATES
from .geometry import principal_angle, reflect_indices
from .transform import Result

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState

#: Target principal-axis angle (radians) for the two fixed templates;
#: "radial" is handled separately since its target is the BASELINE's angle.
_TEMPLATE_TARGET: dict[str, float] = {"horizontal": 0.0, "vertical": math.pi / 2.0}

#: `compact_layout`'s no-op floor: below this many top-level domains OR this
#: many nucleotides, curling the exterior onto an arc has essentially
#: nothing to compact (see that method's docstring).
_COMPACT_MIN_DOMAINS = 2
_COMPACT_MIN_NT = 60


class LayoutOpsMixin:
    """`EditorModel` mixin: whole-drawing flip + layout-template orientation."""

    def flip_drawing(self: ModelState) -> Result:
        """Mirror EVERY coordinate across the vertical line through the centroid.

        An exact isometry (reflection across a fixed line): the checker's
        verdict is unchanged by construction (0 overlaps stays 0), though the
        commit still re-checks, per the never-silent contract. This is the
        everyday "mirror my figure" action and is always available, unlike
        `TransformMixin.flip_selection`.
        """
        if not self._x:
            return Result(self._flagged, list(self._overlaps))
        cx, cy = self._centroid()
        nx, ny = reflect_indices(self._x, self._y, range(len(self._x)), cx, cy, 0.0, 1.0)
        return self._commit(nx, ny)

    def scale_spacing(self: ModelState, factor: float) -> Result:
        """Uniformly scale the layout about its centroid, re-check, commit.

        Multiplies every coordinate's distance from the centroid by
        `factor`, changing the space between residues while preserving the
        arrangement (a similarity transform). `node_r` is FIXED, so scaling
        DOWN can bring disks into contact -- `_commit`'s native re-check
        flags that (never silent); scaling UP only increases clearance.

        Args:
            factor: Distance multiplier; must be strictly positive.

        Returns:
            A `Result` reflecting the native checker's verdict. A no-op
            (current verdict unchanged) for a non-positive `factor` or an
            empty layout.
        """
        if factor <= 0 or not self._x:
            return Result(self._flagged, list(self._overlaps))
        cx, cy = self._centroid()
        nx = [cx + (x - cx) * factor for x in self._x]
        ny = [cy + (y - cy) * factor for y in self._y]
        return self._commit(nx, ny)

    def orient_layout(self: ModelState, template: str) -> Result:
        """Rigidly rotate the WHOLE drawing so its principal axis lands on `template`.

        HONEST CAVEAT: the layout engines have no orientation mode -- this
        RE-ORIENTS the finished drawing; it does not re-lay it out.
        `"horizontal"` targets 0 rad (the x-axis), `"vertical"` targets
        pi/2 (the y-axis), and `"radial"` targets the BASELINE's ("as laid
        out") principal angle -- a no-op on a fresh layout. A whole-drawing
        rotation is an isometry (it can never create an overlap), but the
        commit still re-checks. A no-op (current verdict unchanged) when the
        live cloud is isotropic (`principal_angle` returns `None`) or, for
        `"radial"`, when no matching baseline exists.

        Args:
            template: One of `constants.LAYOUT_TEMPLATES`.

        Returns:
            A `Result` reflecting the (by-construction unchanged) verdict.

        Raises:
            ValueError: `template` is not a known layout template.
        """
        if template not in LAYOUT_TEMPLATES:
            raise ValueError(f"unknown layout template: {template!r}")
        current = principal_angle(self._x, self._y)
        target = self._template_angle(template)
        if current is None or target is None:
            return Result(self._flagged, list(self._overlaps))
        cx, cy = self._centroid()
        nx, ny = rotate_range(self._x, self._y, 0, len(self._x) - 1, cx, cy, target - current)
        return self._commit(nx, ny)

    def compact_layout(self: ModelState) -> Result:
        """Curl the exterior loop onto a circular arc (OPT-IN; see UI toggle).

        A wide multi-domain structure lays out as a long horizontal strip
        (see `rna_draw.layout.arc_compact`'s module docstring); this bends
        that strip onto a circular arc via `curl_exterior_onto_arc`, making
        the drawing roughly square instead. The curl is a rigid-per-domain
        transform, NOT an isometry of the whole drawing (domains fan apart
        from each other), so `_commit`'s native re-check can flag NEW
        overlaps it introduces -- that is by design, never silent: the user
        opted in, so a flagged-but-compact result is honest and acceptable,
        exactly like `scale_spacing` scaling down. A no-op (current verdict
        unchanged) when there are fewer than `_COMPACT_MIN_DOMAINS`
        top-level domains or fewer than `_COMPACT_MIN_NT` nucleotides --
        too small to have a strip worth compacting.

        Returns:
            A `Result` reflecting the native checker's verdict on the
            committed geometry.
        """
        if len(self._x) < _COMPACT_MIN_NT:
            return Result(self._flagged, list(self._overlaps))
        if len(top_level_domains(self._pair_map)) < _COMPACT_MIN_DOMAINS:
            return Result(self._flagged, list(self._overlaps))
        nx, ny = curl_exterior_onto_arc(self._x, self._y, self._pair_map)
        return self._commit(nx, ny)

    def _template_angle(self: ModelState, template: str) -> float | None:
        """The target principal angle for `template`, or `None` if unavailable."""
        if template == "radial":
            if not self._base_x or len(self._base_x) != len(self._x):
                return None
            return principal_angle(self._base_x, self._base_y)
        return _TEMPLATE_TARGET[template]


__all__ = ["LayoutOpsMixin"]
