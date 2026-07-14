"""Column-role assignment: turn detected text SHAPE into a `RoleMap`.

Three ways a `RoleMap` gets built, all funneled through this module:
header name matching (`resolve_named_roles`), shape-only inference for a
headerless file (`infer_roles_headerless`), and a user's explicit
`ColumnSpec` override (`apply_column_overrides`). `sniff.py` only detects
PROPERTIES of text (is this a counter column? a letter column?); deciding
which role a column plays from those properties is this module's job.
"""

from __future__ import annotations

from dataclasses import dataclass

from .model import ColumnSpec, ReactivityParseError
from .sniff import (
    is_counter_column,
    is_integer_column,
    is_letter_column,
    is_numeric_column,
    normalize_name,
    role_for_name,
)

_NO_INDEX_HINT = (
    "cannot tell which column is the residue index: the first column is not "
    "a counter (strictly increasing integers) -- pass ColumnSpec(index=..., "
    "value=...) to disambiguate. NOT assumed to be (value, error)."
)


@dataclass
class RoleMap:
    """Which 0-based column plays which role; `None` when undetermined."""

    index: int | None = None
    value: int | None = None
    error: int | None = None
    seq: int | None = None


def resolve_named_roles(header_fields: list[str], columns: list[list[str]]) -> RoleMap:
    """Assign a role to each header-named column; break seq/index ties by CONTENT.

    ShapeMapper's `Nucleotide` matches the same alias table as the real
    sequence-letter column (`Sequence`) -- both normalize to a "seq" name --
    but `Nucleotide` actually holds the residue NUMBER. Content, not name,
    decides: an all-integer seq-named column becomes the index; a
    letter-like one stays the sequence.
    """
    roles = RoleMap()
    value_tiers: dict[int, int] = {}
    seq_candidates: list[int] = []
    for col, name in enumerate(header_fields):
        found = role_for_name(normalize_name(name))
        if found is None:
            continue
        role, tier = found
        if role == "value":
            assert tier is not None
            value_tiers[col] = tier
        elif role == "seq":
            seq_candidates.append(col)
        elif role == "index" and roles.index is None:
            roles.index = col
        elif role == "error" and roles.error is None:
            roles.error = col
    _assign_value_role(roles, value_tiers, header_fields)
    _assign_seq_candidates(roles, seq_candidates, columns)
    return roles


def _assign_value_role(
    roles: RoleMap, value_tiers: dict[int, int], header_fields: list[str]
) -> None:
    if not value_tiers:
        return
    best = min(value_tiers.values())
    winners = [col for col, tier in value_tiers.items() if tier == best]
    if len(winners) > 1:
        names = ", ".join(repr(header_fields[c]) for c in winners)
        raise ReactivityParseError(
            f"columns {names} tie for the reactivity value role; "
            "pass ColumnSpec(value=...) to disambiguate"
        )
    roles.value = winners[0]


def _assign_seq_candidates(roles: RoleMap, candidates: list[int], columns: list[list[str]]) -> None:
    for col in candidates:
        if roles.index is None and is_integer_column(columns[col]):
            roles.index = col
        elif roles.seq is None:
            roles.seq = col


def infer_roles_headerless(columns: list[list[str]], preview: list[str]) -> RoleMap:
    """Role inference by column SHAPE alone (no header row present).

    Only called for >=2 columns; a single column is the legacy
    `implicit_index` line-order path handled directly by the loader.
    """
    if len(columns) == 2:
        return _infer_two_columns(columns)
    return _infer_three_plus_columns(columns, preview)


def _infer_two_columns(columns: list[list[str]]) -> RoleMap:
    """2 columns -> (index, value) IFF col0 is a counter; else refuse (B5).

    Never falls back to `(value, error)` -- that is the classic
    misalignment trap the plan explicitly forbids.
    """
    if not is_counter_column(columns[0]):
        raise ReactivityParseError(_NO_INDEX_HINT)
    return RoleMap(index=0, value=1)


def _infer_three_plus_columns(columns: list[list[str]], preview: list[str]) -> RoleMap:
    if not is_counter_column(columns[0]):
        raise ReactivityParseError(_NO_INDEX_HINT)
    roles = RoleMap(index=0)
    numeric_cols: list[int] = []
    for col in range(1, len(columns)):
        if roles.seq is None and is_letter_column(columns[col]):
            roles.seq = col
        elif is_numeric_column(columns[col]):
            numeric_cols.append(col)
        else:
            shown = "\n".join(preview)
            raise ReactivityParseError(
                f"column {col} is neither letter-like nor numeric; first lines:\n{shown}"
            )
    _assign_numeric_roles(roles, numeric_cols)
    return roles


def _assign_numeric_roles(roles: RoleMap, numeric_cols: list[int]) -> None:
    if len(numeric_cols) > 2:
        raise ReactivityParseError(
            f"{len(numeric_cols)} unnamed numeric columns remain after the index/"
            "sequence columns; pass ColumnSpec(value=...) to say which is reactivity"
        )
    if numeric_cols:
        roles.value = numeric_cols[0]
    if len(numeric_cols) > 1:
        roles.error = numeric_cols[1]


def apply_column_overrides(
    roles: RoleMap, spec: ColumnSpec, header_fields: list[str] | None
) -> RoleMap:
    """Overlay a user's explicit `ColumnSpec` on top of an auto-detected `RoleMap`."""

    def resolve(ref: int | str | None) -> int | None:
        if ref is None:
            return None
        if isinstance(ref, int):
            return ref
        if header_fields is None:
            raise ReactivityParseError(f"column name {ref!r} given but the file has no header row")
        if ref not in header_fields:
            raise ReactivityParseError(f"column name {ref!r} not found in header {header_fields}")
        return header_fields.index(ref)

    if spec.index is not None:
        roles.index = resolve(spec.index)
    if spec.value is not None:
        roles.value = resolve(spec.value)
    if spec.error is not None:
        roles.error = resolve(spec.error)
    if spec.seq is not None:
        roles.seq = resolve(spec.seq)
    return roles


__all__ = [
    "RoleMap",
    "resolve_named_roles",
    "infer_roles_headerless",
    "apply_column_overrides",
]
