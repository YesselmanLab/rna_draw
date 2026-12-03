"""SVG figures drawn by the C++ engine, shown inline by Jupyter."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from rna_draw import _layout_core

# `numbers=` values the engine reads: pick the interval from the length, or none.
_BY_LENGTH = -1
_NO_NUMBERS = 0


@dataclass(frozen=True)
class Figure:
    """One drawn structure. A notebook cell that ends in a `Figure` shows it."""

    svg: str
    # True when the layout still has overlaps or fell back to a simpler drawing.
    flagged: bool
    engine_name: str
    num_overlaps: int

    def _repr_svg_(self) -> str:
        return self.svg

    def save(self, path: str | Path) -> Path:
        """Write the figure to `path` as SVG and return the path."""
        path = Path(path)
        path.write_text(self.svg, encoding="utf-8")
        return path


def figure(
    structure: str,
    sequence: str = "",
    *,
    color: str = "base",
    style: str = "disks",
    data: Sequence[float | None] | None = None,
    numbers: int | bool = True,
    number_start: int = 1,
    dark: bool = False,
    background: str = "",
    exterior: str = "auto",
    diagram: str = "standard",
    orientation: str = "auto",
) -> Figure:
    """Lay out and draw a secondary structure.

    Args:
        structure: Dot-bracket structure. `[]{}<>` are pseudoknots and `+` or
            `&` separates strands.
        sequence: One letter per nucleotide, with the same strand separators
            as `structure` or none.
        color: `"base"`, `"paired"`, `"element"`, `"position"`, `"data"`,
            `"strand"` or `"plain"`. Passing `data` selects `"data"`.
        style: `"disks"`, `"rings"`, `"letters"` or `"trace"`.
        data: One value per nucleotide, e.g. reactivity; `None` or NaN marks a
            missing value.
        numbers: `True` numbers positions at an interval chosen from the
            length, `False` draws none, an integer sets the interval.
        number_start: The number shown on the first nucleotide.
        dark: Colors for a dark page.
        background: Fill behind the drawing as `"#rrggbb"`; empty is transparent.
        exterior: Exterior loop shape: `"auto"`, `"line"`, `"arc"` or `"circle"`.
        diagram: `"standard"`, `"circle_plot"` or `"arc_plot"`.
        orientation: `"auto"`, `"wide"` or `"tall"`.

    Returns:
        The figure; check `flagged` to learn whether the layout is clean. Nucleotides in an
        overlap are drawn with a red halo.

    Raises:
        ValueError: The structure, sequence, data or an option cannot be drawn.
    """
    values = [math.nan if value is None else float(value) for value in data or []]
    if numbers is True:
        number_every = _BY_LENGTH
    elif numbers is False:
        number_every = _NO_NUMBERS
    else:
        number_every = int(numbers)
    svg, flagged, engine_name, num_overlaps = _layout_core.render_figure(
        structure,
        sequence,
        color="data" if values and color == "base" else color,
        style=style,
        values=values,
        dark=dark,
        background=background,
        number_every=number_every,
        number_start=number_start,
        exterior=exterior,
        diagram=diagram,
        orientation=orientation,
    )
    return Figure(svg, flagged, engine_name, num_overlaps)
