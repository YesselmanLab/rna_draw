"""Read/parse a reactivity file into a `ReactivityData` (no structure yet).

`load_reactivity`/`parse_reactivity` sniff delimiter, header, and column
roles (`sniff.py` for text classification, `roles.py` for role assignment)
and produce a `ReactivityData` whose indices are still in the file's OWN
numbering (see `ReactivityData`'s docstring for why base conversion is
deferred to `align.align_to_structure`, which knows the structure length).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .model import ColumnSpec, ReactivityData, ReactivityParseError, parse_value
from .roles import RoleMap, apply_column_overrides, infer_roles_headerless, resolve_named_roles
from .sniff import infer_base, is_counter_column, looks_like_header, sniff_delimiter, split_fields

_COMMENT_PREFIXES = ("#", "//", "@")
_SAMPLE_SIZE = 20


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
    numbered = _clean_lines(text)
    if not numbered:
        raise ReactivityParseError(f"{source}: no data lines to parse")

    delimiter = spec.delimiter or sniff_delimiter([raw for _, raw in numbered[:_SAMPLE_SIZE]])
    field_rows = [split_fields(raw, delimiter) for _, raw in numbered]

    has_header = spec.has_header
    if has_header is None:
        has_header = looks_like_header(field_rows[0])
    header_fields = field_rows[0] if has_header else None
    data_rows = numbered[1:] if has_header else numbered
    data_fields = field_rows[1:] if has_header else field_rows
    if not data_fields:
        raise ReactivityParseError(f"{source}: a header row but no data rows")
    expected = _validate_field_counts(source, data_rows, data_fields)

    if expected == 1 and not _has_column_override(spec):
        return _parse_implicit_index(data_rows, data_fields, spec, source)

    roles = _resolve_roles(spec, header_fields, data_fields)
    return _parse_explicit_index(data_rows, data_fields, roles, spec, source, header_fields)


# -- cleaning / splitting -----------------------------------------------------


def _clean_lines(text: str) -> list[tuple[int, str]]:
    """Original-line-numbered, comment/blank-stripped data lines."""
    out = []
    for line_no, raw in enumerate(text.splitlines(), start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith(_COMMENT_PREFIXES):
            continue
        out.append((line_no, raw.rstrip("\r\n")))
    return out


def _validate_field_counts(
    source: str, data_rows: list[tuple[int, str]], data_fields: list[list[str]]
) -> int:
    """Every data row must share the first row's field count."""
    expected = len(data_fields[0])
    for (line_no, raw), fields in zip(data_rows, data_fields):
        if len(fields) != expected:
            raise ReactivityParseError(
                f"{source}: line {line_no}: expected {expected} field(s), "
                f"got {len(fields)}: {raw!r}"
            )
    return expected


def _transpose(rows: list[list[str]]) -> list[list[str]]:
    return [list(col) for col in zip(*rows)]


def _has_column_override(spec: ColumnSpec) -> bool:
    return any(x is not None for x in (spec.index, spec.value, spec.error, spec.seq))


# -- implicit (legacy 1-column) path ------------------------------------------


def _parse_implicit_index(
    data_rows: list[tuple[int, str]],
    data_fields: list[list[str]],
    spec: ColumnSpec,
    source: str,
) -> ReactivityData:
    """Legacy bare-value file: `implicit_index=True`, values in line order."""
    texts = [fields[0] for fields in data_fields]
    values = {
        i: _parse_or_raise(text, source, line_no, raw)
        for i, (text, (line_no, raw)) in enumerate(zip(texts, data_rows))
    }
    warnings = []
    if is_counter_column(texts):
        warnings.append(
            "single column looks like a strictly-increasing index list, not "
            "reactivity values -- treating each line as a value in line order"
        )
    return ReactivityData(
        values=values,
        errors={},
        letters={},
        resolved=ColumnSpec(has_header=spec.has_header, delimiter=spec.delimiter),
        source=source,
        implicit_index=True,
        warnings=warnings,
    )


def _parse_or_raise(text: str, source: str, line_no: int, raw: str) -> float | None:
    try:
        return parse_value(text)
    except ValueError:
        raise ReactivityParseError(
            f"{source}: line {line_no}: cannot parse {text!r} as a number: {raw!r}"
        ) from None


# -- explicit-index path -------------------------------------------------------


def _resolve_roles(
    spec: ColumnSpec, header_fields: list[str] | None, data_fields: list[list[str]]
) -> RoleMap:
    if header_fields is not None:
        roles = resolve_named_roles(header_fields, _transpose(data_fields))
    elif _has_column_override(spec):
        roles = RoleMap()
    else:
        preview = [", ".join(f) for f in data_fields[:3]]
        roles = infer_roles_headerless(_transpose(data_fields), preview)
    roles = apply_column_overrides(roles, spec, header_fields)
    if roles.index is None:
        raise ReactivityParseError(
            "could not identify the residue-index column; pass ColumnSpec(index=...)"
        )
    if roles.value is None:
        raise ReactivityParseError(
            "could not identify the reactivity value column; pass ColumnSpec(value=...)"
        )
    return roles


@dataclass
class _Row:
    index: int
    value: float | None
    error: float | None
    letter: str | None


def _parse_index(text: str, source: str, line_no: int, raw: str) -> int:
    try:
        return int(text)
    except ValueError:
        raise ReactivityParseError(
            f"{source}: line {line_no}: index column value {text!r} is not an integer: {raw!r}"
        ) from None


def _parse_row(fields: list[str], roles: RoleMap, source: str, line_no: int, raw: str) -> _Row:
    # `_resolve_roles` already guarantees `index`/`value` are resolved before
    # any row is parsed; the asserts just satisfy mypy about that invariant.
    assert roles.index is not None
    assert roles.value is not None
    idx = _parse_index(fields[roles.index], source, line_no, raw)
    value = _parse_or_raise(fields[roles.value], source, line_no, raw)
    error = (
        _parse_or_raise(fields[roles.error], source, line_no, raw)
        if roles.error is not None
        else None
    )
    letter = fields[roles.seq].strip() if roles.seq is not None else None
    return _Row(index=idx, value=value, error=error, letter=letter)


def _check_duplicate_indices(records: list[_Row], source: str) -> None:
    """G3: duplicate indices always raise, listing the first 5 -- no dedupe."""
    seen: set[int] = set()
    dupes: list[int] = []
    for rec in records:
        if rec.index in seen and rec.index not in dupes:
            dupes.append(rec.index)
        seen.add(rec.index)
    if dupes:
        shown = ", ".join(str(d) for d in dupes[:5])
        raise ReactivityParseError(f"{source}: duplicate reactivity index/indices: {shown}")


def _parse_explicit_index(
    data_rows: list[tuple[int, str]],
    data_fields: list[list[str]],
    roles: RoleMap,
    spec: ColumnSpec,
    source: str,
    header_fields: list[str] | None,
) -> ReactivityData:
    records = [
        _parse_row(fields, roles, source, line_no, raw)
        for (line_no, raw), fields in zip(data_rows, data_fields)
    ]
    _check_duplicate_indices(records, source)
    values = {rec.index: rec.value for rec in records}
    errors = {rec.index: rec.error for rec in records if rec.error is not None}
    letters = {rec.index: rec.letter for rec in records if rec.letter is not None}
    resolved = ColumnSpec(
        index=roles.index,
        value=roles.value,
        error=roles.error,
        seq=roles.seq,
        delimiter=spec.delimiter,
        has_header=header_fields is not None,
        base=infer_base([rec.index for rec in records], spec.base),
    )
    return ReactivityData(
        values=values,
        errors=errors,
        letters=letters,
        resolved=resolved,
        source=source,
        implicit_index=False,
        warnings=[],
    )


__all__ = ["load_reactivity", "parse_reactivity"]
