"""`align_to_structure`: the validation gate (G1-G4).

The ONLY place the structure length N (and, optionally, its sequence) is
known, so it is the ONLY place 0- vs 1-based ambiguity can be resolved (by
feasibility exclusion against N, B1) and the ONLY place the sequence
cross-check can run.

HONESTY: the sequence cross-check only runs when the `ReactivityData` has a
letter column AND `seq` is supplied here. A plain `.shape`, a bare CSV, or a
load with no sequence gets NO cross-check -- see the package docstring.
"""

from __future__ import annotations

from .model import Alignment, ReactivityAlignmentError, ReactivityData


def align_to_structure(data: ReactivityData, length: int, *, seq: str | None = None) -> Alignment:
    """Resolve `data` against a structure of `length` residues.

    Args:
        data: A parsed `ReactivityData`.
        length: The structure's residue count.
        seq: The structure's sequence, for the cross-check (optional).

    Returns:
        A dense `Alignment` (`len(values) == length`).

    Raises:
        ReactivityAlignmentError: the file does not fit this structure --
            wrong length, an unresolvable/wrong base, all values missing,
            or a sequence disagreement.
    """
    if data.implicit_index:
        return _align_implicit(data, length)
    return _align_explicit(data, length, seq)


# -- implicit path -------------------------------------------------------------


def _align_implicit(data: ReactivityData, length: int) -> Alignment:
    n = len(data.values)
    if n != length:
        raise ReactivityAlignmentError(f"file has {n} values, structure has {length} residues")
    values = [data.values[i] for i in range(n)]
    _check_all_missing(values)
    warnings = list(data.warnings) + _coverage_and_missing_warnings(values, n, length)
    return Alignment(values=values, warnings=warnings)


# -- explicit path ---------------------------------------------------------


def _align_explicit(data: ReactivityData, length: int, seq: str | None) -> Alignment:
    base = _resolve_base(data, length, seq)
    _check_sequence_agreement(data, base, seq)
    dense: list[float | None] = [None] * length
    for raw_idx, value in data.values.items():
        dense[raw_idx - base] = value
    _check_all_missing(dense)
    warnings = list(data.warnings)
    warnings.extend(_coverage_and_missing_warnings(dense, len(data.values), length))
    return Alignment(values=dense, warnings=warnings)


def _resolve_base(data: ReactivityData, length: int, seq: str | None) -> int:
    base = data.resolved.base
    raw_min, raw_max = data.span()
    if base is None:
        base = _base_by_feasibility(raw_min, raw_max, length, data, seq)
    _check_base_fits(base, raw_min, raw_max, length)
    return base


def _fits(base: int, raw_min: int, raw_max: int, length: int) -> bool:
    return raw_min - base >= 0 and raw_max - base < length


def _check_base_fits(base: int, raw_min: int, raw_max: int, length: int) -> None:
    if _fits(base, raw_min, raw_max, length):
        return
    other = 1 - base
    hint = ""
    if _fits(other, raw_min, raw_max, length):
        hint = f"; these indices fit a {other}-based reading -- re-load with base={other}"
    raise ReactivityAlignmentError(
        f"reactivity index {raw_max} (base={base}) is past the last residue; "
        f"structure length is {length}{hint}"
    )


def _base_by_feasibility(
    raw_min: int, raw_max: int, length: int, data: ReactivityData, seq: str | None
) -> int:
    """B1: resolve 0 vs 1-based by FEASIBILITY EXCLUSION against `length`."""
    zero_ok = _fits(0, raw_min, raw_max, length)
    one_ok = _fits(1, raw_min, raw_max, length)
    if zero_ok and not one_ok:
        return 0
    if one_ok and not zero_ok:
        return 1
    if not zero_ok and not one_ok:
        raise ReactivityAlignmentError(
            f"reactivity indices {raw_min}..{raw_max} do not fit structure "
            f"length {length} under either a 0-based or 1-based reading"
        )
    return _pick_base_by_sequence(data, seq, length)


def _letters_equal(file_letter: str, struct_letter: str) -> bool:
    """T <-> U equivalence; `N`/blank at either side never counts as a mismatch."""
    a, b = file_letter.strip().upper(), struct_letter.strip().upper()
    if a in ("", "N") or b in ("", "N"):
        return True
    canon = {"T": "U"}
    return canon.get(a, a) == canon.get(b, b)


def _sequence_matches(data: ReactivityData, base: int, seq: str) -> bool:
    """Whether EVERY letter in `data` agrees with `seq` under `base`."""
    for raw_idx, letter in data.letters.items():
        zero_based = raw_idx - base
        if not (0 <= zero_based < len(seq)):
            return False
        if not _letters_equal(letter, seq[zero_based]):
            return False
    return True


def _pick_base_by_sequence(data: ReactivityData, seq: str | None, length: int) -> int:
    """Both bases fit by length alone -- the sequence cross-check must decide (U1/B1)."""
    if not data.letters or not seq:
        raise ReactivityAlignmentError(
            "index base is ambiguous (both 0-based and 1-based readings fit "
            "this structure's length) and the file has no sequence column to "
            "cross-check; re-load stating the base explicitly (base=0 or base=1)"
        )
    match0 = _sequence_matches(data, 0, seq)
    match1 = _sequence_matches(data, 1, seq)
    if match0 and match1:
        raise ReactivityAlignmentError(
            "index base is ambiguous: the file's sequence column matches the "
            "structure under BOTH 0-based and 1-based readings; re-load "
            "stating the base explicitly (base=0 or base=1)"
        )
    if not match0 and not match1:
        raise ReactivityAlignmentError(
            "index base is ambiguous and the file's sequence column matches "
            "NEITHER a 0-based nor a 1-based reading; check the file and "
            "structure sequence"
        )
    return 0 if match0 else 1


def _sequence_mismatches(data: ReactivityData, base: int, seq: str) -> list[tuple[int, str, str]]:
    mismatches = []
    for raw_idx, letter in sorted(data.letters.items()):
        zero_based = raw_idx - base
        if not (0 <= zero_based < len(seq)):
            continue
        struct_letter = seq[zero_based]
        if not _letters_equal(letter, struct_letter):
            mismatches.append((raw_idx, letter, struct_letter))
    return mismatches


def _check_sequence_agreement(data: ReactivityData, base: int, seq: str | None) -> None:
    """The strongest off-by-one detector: file letters vs the structure's, at `base`."""
    if not data.letters or not seq:
        return
    mismatches = _sequence_mismatches(data, base, seq)
    if not mismatches:
        return
    other = 1 - base
    hint = ""
    if _sequence_matches(data, other, seq):
        hint = (
            f"; the letters match perfectly under a {other}-based reading "
            f"-- re-load with base={other}"
        )
    shown = "; ".join(
        f"file says {letter} at residue {raw_idx - base + 1}, structure has {struct_letter}"
        for raw_idx, letter, struct_letter in mismatches[:3]
    )
    raise ReactivityAlignmentError(f"sequence mismatch: {shown}{hint}")


def _check_all_missing(values: list[float | None]) -> None:
    if values and all(v is None for v in values):
        raise ReactivityAlignmentError(
            "all reactivity values are missing (-999/NA); nothing to color"
        )


def _coverage_and_missing_warnings(
    dense: list[float | None], covered: int, length: int
) -> list[str]:
    warnings = []
    if covered < length:
        warnings.append(f"reactivity covers {covered}/{length} residues; the rest are uncoloured")
    defined = sum(1 for v in dense if v is not None)
    if covered and (covered - defined) / covered >= 0.5:
        warnings.append(f"{covered - defined}/{covered} covered residues are missing (-999/NA)")
    return warnings


__all__ = ["align_to_structure"]
