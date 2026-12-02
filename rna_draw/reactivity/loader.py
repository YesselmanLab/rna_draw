"""Read a reactivity file into a `ReactivityData` (no structure yet).

The reading itself is the C++ engine's (`reactivity_io.hpp`), the same reader
the web editor uses, so a file loads identically in both. Indices stay in the
file's OWN numbering (see `ReactivityData`'s docstring for why base conversion
is deferred to `align.align_to_structure`, which knows the structure length).
"""

from __future__ import annotations

import math
from pathlib import Path

from rna_draw import _layout_core

from .model import ColumnSpec, ReactivityData, ReactivityParseError


def load_reactivity(path: str | Path, *, columns: ColumnSpec | None = None) -> ReactivityData:
    """Read `path` and parse it as a reactivity file.

    Args:
        path: File to read (UTF-8, invalid bytes replaced).
        columns: Optional column-role/base override for an ambiguous file.

    Returns:
        A `ReactivityData` (indices in the file's own numbering).

    Raises:
        ReactivityParseError: the file cannot be understood.
    """
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return parse_reactivity(text, columns=columns, source=str(path))


def parse_reactivity(
    text: str, *, columns: ColumnSpec | None = None, source: str = "<string>"
) -> ReactivityData:
    """Sniff and parse reactivity data from raw text (no file I/O).

    Args:
        text: The file's full contents.
        columns: Optional column-role/base/delimiter/header override.
        source: Label used in error messages (a path, or `"<string>"`).

    Returns:
        A `ReactivityData` (indices in the file's own numbering).

    Raises:
        ReactivityParseError: the file cannot be understood.
    """
    spec = columns or ColumnSpec()
    try:
        table = _layout_core.parse_reactivity(text, _native_columns(spec), source)
    except ValueError as error:
        raise ReactivityParseError(str(error)) from None
    resolved = table.resolved
    return ReactivityData(
        values={
            index: None if math.isnan(value) else value for index, value in table.values.items()
        },
        errors=table.errors,
        letters=table.letters,
        resolved=ColumnSpec(
            index=resolved.index,
            value=resolved.value,
            error=resolved.error,
            seq=resolved.sequence,
            delimiter=spec.delimiter,
            has_header=resolved.has_header,
            base=resolved.base,
        ),
        source=source,
        implicit_index=table.is_in_line_order,
        warnings=table.warnings,
    )


def _native_columns(spec: ColumnSpec) -> _layout_core.ReactivityColumns:
    native = _layout_core.ReactivityColumns()
    native.index = spec.index
    native.value = spec.value
    native.error = spec.error
    native.sequence = spec.seq
    native.delimiter = spec.delimiter or ""
    native.has_header = spec.has_header
    native.base = spec.base
    return native


__all__ = ["load_reactivity", "parse_reactivity"]
