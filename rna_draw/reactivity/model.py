"""Data model + error hierarchy for the reactivity (DMS/SHAPE) loader.

Non-negotiable scientific contract (see `rna_draw.reactivity` for the full
loader that enforces it):

- G1 -- explicit index or exact length: a value reaches residue *i* only via
  an explicit index column, or (legacy 1-column files) by line order WITH an
  exact length check against the structure.
- G2 -- no silent re-basing: 0- vs 1-based is inferred conservatively; when
  ambiguous we refuse rather than guess (see `ReactivityAlignmentError`).
- G3 -- refuse, don't guess: out-of-range indices, duplicate indices,
  all-missing data, an implicit-index length mismatch, or a sequence-column
  disagreement all raise. Nothing is truncated, padded, or reordered to force
  a fit.
- G4 -- missing is `None`: never `-999`, never `NaN` leaking into a colormap.

HONESTY: this loader can only cross-check a file's indices against a
structure's SEQUENCE when the file supplies its own per-row letter column
AND the caller supplies a structure sequence. A plain `.shape`, a bare CSV,
or any load with no sequence has NO cross-check at all -- an off-by-one file
that also happens to fit the structure's length will not be caught. Say so
to the user (GUI status line, CLI stderr); never claim more validation than
was actually performed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

# Missing-value tokens (case-insensitive, after `.strip()`). This is a
# closed set of TEXT markers a reactivity file uses to say "no data here" --
# distinct from the numeric sentinel rule below.
MISSING_TOKENS = frozenset(
    {"", "na", "n/a", "nan", "none", "null", ".", "-", "?", "-999", "-999.0"}
)

# Exact sentinel FLOAT values some pipelines write instead of a text token
# (e.g. a bare `-999` with extra decimal digits, `-999.00`). Deliberately a
# short, EXACT list, not a "very negative" heuristic: real background-
# subtracted reactivities can legitimately go negative and must be kept as
# real data, so only these specific sentinels (and NaN) count as missing.
_SENTINEL_MISSING_VALUES = (-999.0, -1e6)


class ReactivityError(ValueError):
    """Base error for the reactivity loader (a `ValueError` for CLI/back-compat)."""


class ReactivityParseError(ReactivityError):
    """The file's content cannot be understood (bad delimiter, dupes, ties, ...)."""


class ReactivityAlignmentError(ReactivityError):
    """The file parses fine but does not fit THIS structure (length/base/seq)."""


def is_missing_token(text: str) -> bool:
    """Whether `text` (after stripping) is one of the known missing markers."""
    return text.strip().lower() in MISSING_TOKENS


def parse_value(text: str) -> float | None:
    """Parse one data field to a float, or `None` when it marks missing data.

    Args:
        text: The raw field text.

    Returns:
        The parsed float, or `None` for a missing token / NaN / an exact
        `-999.0`/`-1e6` sentinel (G4).

    Raises:
        ValueError: `text` is neither a missing token nor a valid float.
    """
    if is_missing_token(text):
        return None
    value = float(text)
    if math.isnan(value) or value in _SENTINEL_MISSING_VALUES:
        return None
    return value


@dataclass(frozen=True)
class ColumnSpec:
    """User override for a genuinely ambiguous file.

    Columns are 0-based ints, or header names (only valid when the file has
    a header row). All fields default to `None`, meaning "let the sniffer
    decide"; setting any of `index`/`value`/`error`/`seq` only overrides
    THAT role, the rest are still auto-detected when a header is present.
    """

    index: int | str | None = None
    value: int | str | None = None
    error: int | str | None = None
    seq: int | str | None = None
    delimiter: str | None = None  # None = sniff; else "\t" "," ";" or "whitespace"
    has_header: bool | None = None  # None = sniff
    base: int | None = None  # 0 or 1; None = infer / defer to align_to_structure


@dataclass(frozen=True)
class ReactivityData:
    """Sparse, structure-agnostic reactivity, as read from one file.

    Deliberate deviation from a "always 0-based" internal representation
    (see the loader's module docstring, B1): resolving 0- vs 1-based
    generally requires knowing the STRUCTURE length, which this dataclass
    does not have. So `values`/`errors`/`letters` are keyed by the RAW index
    exactly as read from the file's index column for an explicit-index file
    (base conversion happens once in `align_to_structure`, which knows the
    length); for an `implicit_index` (legacy 1-column) file, keys are
    already 0-based line-order positions (there is no index column to
    convert).

    Args:
        values: raw-index (or 0-based line order) -> value, `None` if missing.
        errors: raw-index -> stderr; empty when the file has no error column.
        letters: raw-index -> single-letter sequence code; empty when the
            file has no sequence column (see the module honesty note).
        resolved: what the sniffer decided -- provenance for the UI/CLI.
        source: path or `"<string>"`.
        implicit_index: True only for legacy 1-column files (line order).
        warnings: non-fatal notes (partial coverage, etc).
    """

    values: dict[int, float | None]
    errors: dict[int, float]
    letters: dict[int, str]
    resolved: ColumnSpec
    source: str
    implicit_index: bool
    warnings: list[str] = field(default_factory=list)

    def defined_count(self) -> int:
        """Number of non-missing values."""
        return sum(1 for v in self.values.values() if v is not None)

    def span(self) -> tuple[int, int]:
        """`(min, max)` of the raw index keys."""
        if not self.values:
            raise ReactivityParseError(f"{self.source}: no indices to span")
        keys = self.values.keys()
        return min(keys), max(keys)


@dataclass(frozen=True)
class Alignment:
    """A `ReactivityData` resolved against one structure's length."""

    values: list[float | None]  # dense, len == structure length; None = no data
    warnings: list[str]
