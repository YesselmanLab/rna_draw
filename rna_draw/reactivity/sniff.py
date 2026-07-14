"""Delimiter / header / column-content detection. No file I/O here.

Pure text classification: "what shape is this data" (delimiter, header
row, counter/letter/numeric column), never "which role does this column
play" (that assembly step -- name matching, ties, headerless shape
dispatch -- lives in `roles.py`, which imports the primitives below).
Every detector is its own small, named predicate (`_is_...`/`_looks_like_...`)
so a reader can name what each step decides without reading its body.
"""

from __future__ import annotations

import re

from .model import is_missing_token

_LETTER_CODES = frozenset("ACGUTN")
_NAME_STRIP = re.compile(r"[^a-z0-9]")

_DELIMITER_CANDIDATES = ("\t", ",", ";")
_CONSISTENCY_THRESHOLD = 0.9

# Column-name alias tables, matched EXACT-AFTER-NORMALIZATION (lowercase,
# non-alphanumerics stripped) -- never substring. Substring matching would
# make "err" hit "Std_err"/"Norm_stderr"/"HQ_stderr" all at once; exact
# matching on the whole normalized name avoids that entirely (B5).
INDEX_NAMES = frozenset(
    {
        "i",
        "n",
        "index",
        "position",
        "pos",
        "resnum",
        "res",
        "residue",
        "seqpos",
        "site",
        "ntnum",
        "basenum",
        "number",
    }
)
# "nucleotide"/"sequence" etc: ShapeMapper's `Nucleotide` column is the
# residue NUMBER, not a letter, even though the name says "nucleotide" --
# resolved by CONTENT in `roles._assign_seq_candidates`, never by name alone.
SEQ_NAMES = frozenset({"nucleotide", "base", "seq", "sequence", "nt", "residuetype"})
ERROR_NAMES = frozenset(
    {
        "stderr",
        "stderror",
        "std",
        "stdev",
        "error",
        "err",
        "normstderr",
        "hqstderr",
        "sem",
        "uncertainty",
    }
)
# Priority-ordered value-role tiers (tier 0 = highest priority). U2: the
# ShapeMapper2 RAW reactivity column (`Reactivity_profile` -> "reactivityprofile")
# outranks the normalized one -- a deliberate departure from the common default.
VALUE_TIERS: tuple[frozenset[str], ...] = (
    frozenset({"reactivity", "reactivityprofile"}),
    frozenset({"normprofile"}),
    frozenset({"hqprofile"}),
    frozenset({"shape", "dms"}),
    frozenset({"normalized", "normreactivity"}),
    frozenset({"value", "norm", "data", "profile"}),
    frozenset({"mutrate", "mutationrate", "subrate", "ratio"}),
)


def normalize_name(name: str) -> str:
    """Lowercase and strip non-alphanumerics, for exact alias matching."""
    return _NAME_STRIP.sub("", name.lower())


def role_for_name(name: str) -> tuple[str, int | None] | None:
    """`(role, value_tier)` for a normalized header name, or `None`."""
    if name in INDEX_NAMES:
        return ("index", None)
    if name in SEQ_NAMES:
        return ("seq", None)
    for tier, names in enumerate(VALUE_TIERS):
        if name in names:
            return ("value", tier)
    if name in ERROR_NAMES:
        return ("error", None)
    return None


def _looks_like_missing_numeric_or_letter(field: str) -> bool:
    """Whether `field` could be a DATA cell (not header text)."""
    if is_missing_token(field):
        return True
    if len(field.strip()) == 1 and field.strip().upper() in _LETTER_CODES:
        return True
    try:
        float(field)
    except ValueError:
        return False
    return True


def looks_like_header(fields: list[str]) -> bool:
    """Whether the first row of a table is a header row (step 3).

    A header iff a field is non-numeric/non-missing/non-single-letter (a
    `.map`'s bare base letter must not fake a header), OR any field
    normalizes to a known role name.
    """
    if any(role_for_name(normalize_name(f)) is not None for f in fields):
        return True
    return any(not _looks_like_missing_numeric_or_letter(f) for f in fields)


def sniff_delimiter(sample_lines: list[str]) -> str | None:
    """Pick a delimiter consistent across >=90% of `sample_lines`.

    Tries tab, comma, semicolon, then whitespace, in that priority order.
    Returns `None` when nothing yields >=2 fields anywhere -- a legacy
    1-column file.
    """
    for delim in _DELIMITER_CANDIDATES:
        if _is_consistent_delimiter(sample_lines, lambda ln, d=delim: ln.split(d)):
            return delim
    if _is_consistent_delimiter(sample_lines, lambda ln: re.split(r"\s+", ln.strip())):
        return "whitespace"
    return None


def _is_consistent_delimiter(sample_lines: list[str], splitter) -> bool:
    counts = [len(splitter(ln)) for ln in sample_lines]
    multi_field_counts = [c for c in counts if c >= 2]
    if not multi_field_counts:
        return False
    mode = max(set(multi_field_counts), key=multi_field_counts.count)
    matches = sum(1 for c in counts if c == mode)
    return matches / len(sample_lines) >= _CONSISTENCY_THRESHOLD


def split_fields(line: str, delimiter: str | None) -> list[str]:
    """Split one line into stripped fields per the resolved `delimiter`."""
    if delimiter is None:
        return [line.strip()]
    if delimiter == "whitespace":
        return [f for f in re.split(r"\s+", line.strip()) if f]
    return [f.strip() for f in line.split(delimiter)]


def is_counter_column(fields: list[str]) -> bool:
    """All-integer, no missing, STRICTLY increasing (any start/step).

    Deliberately drops the old "min is 0 or 1" clause (B5): that alone
    excludes a bare `(value, stderr)` column (never integer/increasing) and
    keeps a sparse/offset index subset (27, 31, 35, ...) legal.
    """
    try:
        ints = [int(f) for f in fields]
    except ValueError:
        return False
    return all(b > a for a, b in zip(ints, ints[1:]))


def is_integer_column(fields: list[str]) -> bool:
    """All fields parse as integers (no ordering requirement)."""
    try:
        [int(f) for f in fields]
    except ValueError:
        return False
    return True


def is_letter_column(fields: list[str]) -> bool:
    """Every field is a single nucleotide letter (`ACGUTN`, case-insensitive)."""
    return all(len(f.strip()) == 1 and f.strip().upper() in _LETTER_CODES for f in fields)


def is_numeric_column(fields: list[str]) -> bool:
    """Every field is a float, or a missing token."""
    for f in fields:
        if is_missing_token(f):
            continue
        try:
            float(f)
        except ValueError:
            return False
    return True


def infer_base(raw_indices: list[int], forced_base: int | None) -> int | None:
    """Resolve 0 vs 1-based ONLY when possible without the structure length.

    `min == 0` conclusively proves 0-based (a 1-based reading would require
    every index >= 1, so `min == 0` rules it out) with no need to know the
    structure length. Everything else -- including the old, dangerous
    "min == 1 -> assume 1-based" heuristic -- is deferred to
    `align_to_structure`, which knows the structure length N and resolves
    the base by FEASIBILITY EXCLUSION (B1), never by guessing.

    Args:
        raw_indices: every index as read from the file (pre-conversion).
        forced_base: `ColumnSpec.base`, trusted verbatim when given.

    Returns:
        The resolved base (0 or 1), or `None` when still ambiguous.
    """
    if forced_base is not None:
        return forced_base
    if min(raw_indices) == 0:
        return 0
    return None


__all__ = [
    "normalize_name",
    "role_for_name",
    "looks_like_header",
    "sniff_delimiter",
    "split_fields",
    "is_counter_column",
    "is_integer_column",
    "is_letter_column",
    "is_numeric_column",
    "infer_base",
]
