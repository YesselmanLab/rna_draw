"""`Data`: per-residue coloring values + palette/clamp settings for `Colorer`.

Two entry points into the same object: the legacy `data_str`/`data_file`
constructor args (a bare `;`-separated string or a one-value-per-line file,
back-compat with the original CLI behavior) and `Data.from_values` (the
reactivity-loader entry point -- `rna_draw.reactivity.align_to_structure`'s
dense, structure-length `Alignment.values`). Both share the same missing-token
parser (`rna_draw.reactivity.model.parse_value`, G4) so `NA`/`-999`/blank
holes in a bare file no longer explode, and the same palette-name resolution
so `-data_palette Reds` (a plain string) works instead of crashing.
"""

from __future__ import annotations

import matplotlib

from rna_draw.reactivity.model import parse_value

_DEFAULT_PALETTE = "Reds"


def _resolve_palette(palette):
    """Resolve a colormap NAME to a callable, or pass a callable through.

    Args:
        palette: A matplotlib colormap name, an existing callable
            (`document_render` passes one), or `None` (defaults to "Reds").

    Returns:
        A callable colormap (``palette(x) -> rgba``).

    Raises:
        ValueError: `palette` is a string that names no known colormap.
    """
    if palette is None:
        palette = _DEFAULT_PALETTE
    if callable(palette):
        return palette
    try:
        return matplotlib.colormaps[palette]
    except KeyError:
        valid = ", ".join(sorted(matplotlib.colormaps))
        raise ValueError(f"unknown data palette {palette!r}; valid palettes: {valid}") from None


class Data:
    """Per-residue coloring values, resolved against a palette + vmin/vmax.

    The constructor's POSITIONAL argument order is load-bearing --
    `draw.py` and `document_render.py` call it positionally; do not reorder.
    """

    def __init__(
        self,
        data_str=None,
        data_file=None,
        palette=None,
        vmin=None,
        vmax=None,
        ignore_restype=None,
    ):
        """Build `Data` from a legacy bare `;`-string or one-value-per-line file.

        Args:
            data_str: `;`-separated values (e.g. `"0.1;NA;0.3"`).
            data_file: Path to a one-value-per-line file, as an alternative
                to `data_str`.
            palette: Colormap name or callable; `None` defaults to "Reds".
            vmin: Clamp floor; `None` uses the non-missing values' own min.
            vmax: Clamp ceiling; `None` uses the non-missing values' own max.
            ignore_restype: Restype letters (e.g. `"GU"`) to skip coloring.

        Raises:
            ValueError: neither `data_str` nor `data_file` given, a value is
                unparseable, every value is missing, or `palette` names no
                known colormap.
        """
        self.vals = self._parse_vals(data_str, data_file)
        self._set_range(vmin, vmax)
        self.ignore_restype = list(ignore_restype) if ignore_restype is not None else []
        self.palette = _resolve_palette(palette)

    @classmethod
    def from_values(
        cls, vals, *, palette=None, vmin=None, vmax=None, ignore_restype=None
    ) -> "Data":
        """Build `Data` directly from a dense, structure-length value list.

        The reactivity-loader entry point: `vals` is normally
        `Alignment.values` (one entry per residue, `None` for missing) from
        `rna_draw.reactivity.align_to_structure`.

        Args:
            vals: One value (or `None`) per residue, in sequence order.
            palette: Colormap name or callable; `None` defaults to "Reds".
            vmin: Clamp floor; `None` uses the non-missing values' own min.
            vmax: Clamp ceiling; `None` uses the non-missing values' own max.
            ignore_restype: Restype letters (e.g. `"GU"`) to skip coloring.

        Returns:
            A ready-to-use `Data`.

        Raises:
            ValueError: every value is missing (nothing to color).
        """
        data = cls.__new__(cls)
        data.vals = list(vals)
        data._set_range(vmin, vmax)
        data.ignore_restype = list(ignore_restype) if ignore_restype is not None else []
        data.palette = _resolve_palette(palette)
        return data

    def _set_range(self, vmin, vmax) -> None:
        """Set `self.min`/`self.max` from non-missing values, then apply clamps."""
        defined = [v for v in self.vals if v is not None]
        if not defined:
            raise ValueError("no reactivity values to color by (all missing)")
        self.min = float(vmin) if vmin is not None else min(defined)
        self.max = float(vmax) if vmax is not None else max(defined)

    def _parse_vals(self, data_str, data_file):
        if data_str is None and data_file is None:
            raise ValueError("must supply a str or file")
        if data_str:
            return [parse_value(x) for x in data_str.split(";")]
        with open(data_file) as f:
            lines = f.readlines()
        return [parse_value(line.rstrip()) for line in lines]
