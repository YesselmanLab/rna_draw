"""SVG figures drawn by the C++ engine and the interactive editor, both shown inline by Jupyter."""

from __future__ import annotations

import itertools
import math
import re
from collections.abc import Sequence
from dataclasses import dataclass
from html import escape
from pathlib import Path
from urllib.parse import quote, urlencode

from rna_draw import _layout_core

# `numbers=` values the engine reads: pick the interval from the length, or none.
_BY_LENGTH = -1
_FIGURE_IDS = itertools.count(1)
_NO_NUMBERS = 0

# Grid tiles: space around each drawing, the height of a name under it, and the name's size.
_TILE_GAP = 16
_NAME_HEIGHT = 22
_NAME_SIZE = 13
_SIZE = re.compile(r'width="(\d+)" height="(\d+)"')

EDITOR_URL = "https://yesselmanlab.github.io/rna_draw/"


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
    dock_pseudoknots: bool = False,
    helix_width: float = 1.0,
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
        dock_pseudoknots: Move one run of each pseudoknot stem next to its partner and draw
            the stem as a helix, stretching the linkers either side. Otherwise nothing moves
            and a dashed line joins the two runs.
        helix_width: Distance across a pair as a multiple of the default; above 1 leaves
            room between the strands.

    Returns:
        The figure; check `flagged` to learn whether the layout is clean. Nucleotides in an
        overlap are drawn with a red ring.

    Raises:
        ValueError: The structure, sequence, data or an option cannot be drawn.
    """
    if not (math.isfinite(helix_width) and helix_width > 0):
        raise ValueError(f"helix_width must be a positive number, not {helix_width}")
    given = [] if data is None else data
    values = [math.nan if value is None else float(value) for value in given]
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
        background=escape(background),
        number_every=number_every,
        number_start=number_start,
        exterior=exterior,
        diagram=diagram,
        orientation=orientation,
        dock_pseudoknots=dock_pseudoknots,
        helix_width=helix_width,
    )
    # Several figures can share one page (a notebook, a grid): each gets mask names of its own.
    mask = f"cut{next(_FIGURE_IDS)}_"
    svg = svg.replace('id="cut', f'id="{mask}').replace("url(#cut", f"url(#{mask}")
    return Figure(svg, flagged, engine_name, num_overlaps)


def grid(
    structures: Sequence[str | Figure],
    sequences: Sequence[str] = (),
    *,
    names: Sequence[str] = (),
    columns: int = 4,
    width: int = 960,
    **options,
) -> Figure:
    """Draw several structures in one figure, in rows of `columns`.

    Every tile is drawn at the same scale, so a larger structure takes a larger tile.

    Args:
        structures: Dot-bracket structures, or figures already drawn by `figure`.
        sequences: One sequence per structure, or none.
        names: One name per structure, written under its tile, or none.
        columns: Tiles in a row.
        width: The most the grid may be wide, in pixels; a wider grid is scaled down.
        **options: Passed to `figure` for every structure, e.g. `color` or `dark`.

    Returns:
        One figure. `flagged` is true if any tile is, and `num_overlaps` is the total.

    Raises:
        ValueError: `sequences` or `names` do not match `structures` in number, `columns` is
            below 1, or a structure cannot be drawn.
    """
    for label, given in (("sequences", sequences), ("names", names)):
        if given and len(given) != len(structures):
            raise ValueError(f"{len(given)} {label} for {len(structures)} structures")
    if columns < 1:
        raise ValueError("columns must be at least 1")
    tiles = [
        item
        if isinstance(item, Figure)
        else figure(item, sequences[i] if sequences else "", **options)
        for i, item in enumerate(structures)
    ]
    sizes = [tuple(map(int, _SIZE.search(tile.svg).groups())) for tile in tiles]
    rows = [
        range(start, min(start + columns, len(tiles))) for start in range(0, len(tiles), columns)
    ]
    column_widths = [
        max(sizes[i][0] for i in range(c, len(tiles), columns)) + _TILE_GAP
        for c in range(min(columns, len(tiles)))
    ]
    name_height = _NAME_HEIGHT if names else 0
    ink = "#e8ecea" if options.get("dark") else "#1a1f1d"
    parts, top = [], 0
    for row in rows:
        row_height = max(sizes[i][1] for i in row) + _TILE_GAP
        left = 0
        for i in row:
            tile_width, tile_height = sizes[i]
            x = left + (column_widths[i % columns] - tile_width) // 2
            y = top + (row_height - tile_height) // 2
            parts.append(tiles[i].svg.replace("<svg ", f'<svg x="{x}" y="{y}" ', 1))
            if names:
                middle = left + column_widths[i % columns] / 2
                parts.append(
                    f'<text x="{middle:g}" y="{top + row_height + _NAME_SIZE}" fill="{ink}" '
                    f'font-size="{_NAME_SIZE}" text-anchor="middle" '
                    f'font-family="ui-sans-serif, system-ui, Helvetica, Arial, sans-serif">'
                    f"{escape(names[i])}</text>\n"
                )
            left += column_widths[i % columns]
        top += row_height + name_height
    full_width = sum(column_widths)
    shown = min(1.0, width / full_width) if full_width else 1.0
    background = escape(options.get("background", ""))
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {full_width} {top}" '
        f'width="{round(full_width * shown)}" height="{round(top * shown)}">\n'
        + (
            f'<rect width="{full_width}" height="{top}" fill="{background}"/>\n'
            if background
            else ""
        )
        + "".join(parts)
        + "</svg>\n"
    )
    return Figure(
        svg,
        any(tile.flagged for tile in tiles),
        "grid",
        sum(tile.num_overlaps for tile in tiles),
    )


@dataclass(frozen=True)
class Editor:
    """The interactive editor on one structure, shown by a notebook cell that ends in it."""

    url: str
    height: int

    def _repr_html_(self) -> str:
        return (
            f'<iframe src="{self.url}" width="100%" height="{self.height}" '
            'style="border: 1px solid #8884; border-radius: 6px" allow="clipboard-write"></iframe>'
        )


def editor(
    structure: str,
    sequence: str = "",
    *,
    name: str = "",
    dark: bool = False,
    height: int = 640,
    url: str = EDITOR_URL,
) -> Editor:
    """Open a structure in the interactive editor inside a notebook.

    The editor is the web application, which runs in the browser: the structure travels after
    the `#` of the address, which a browser never sends to the server.

    Args:
        structure: Dot-bracket structure, as for `figure`.
        sequence: One letter per nucleotide, or empty.
        name: Title shown above the drawing.
        dark: Open the editor in its dark colors. The default is light, like a notebook page;
            the button at the top right of the editor switches between the two.
        height: Height of the editor in pixels.
        url: Where the editor is served. The default needs an internet connection; pass the
            address of a local copy (`web/dist` behind any file server) to work without one.

    Returns:
        The editor; `url` also opens it in a browser tab.
    """
    given = {"structure": structure, "sequence": sequence, "name": name}
    given["theme"] = "dark" if dark else "light"
    link = urlencode({key: value for key, value in given.items() if value}, quote_via=quote)
    return Editor(f"{url}#{link}", height)
