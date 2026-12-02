"""`align_to_structure`: the validation gate (G1-G4).

The ONLY place the structure length N (and, optionally, its sequence) is
known, so it is the ONLY place 0- vs 1-based ambiguity can be resolved (by
feasibility exclusion against N, B1) and the ONLY place the sequence
cross-check can run. The fitting itself is the C++ engine's
(`reactivity_io.hpp`), shared with the web editor.

HONESTY: the sequence cross-check only runs when the `ReactivityData` has a
letter column AND `seq` is supplied here. A plain `.shape`, a bare CSV, or a
load with no sequence gets NO cross-check -- see the package docstring.
"""

from __future__ import annotations

import math

from rna_draw import _layout_core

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
    table = _layout_core.ReactivityTable()
    table.values = {
        index: math.nan if value is None else value for index, value in data.values.items()
    }
    table.letters = data.letters
    table.resolved.base = data.resolved.base
    table.is_in_line_order = data.implicit_index
    table.warnings = data.warnings
    try:
        values, warnings = _layout_core.align_reactivity(table, length, seq or "")
    except ValueError as error:
        raise ReactivityAlignmentError(str(error)) from None
    return Alignment(
        values=[None if math.isnan(value) else value for value in values], warnings=warnings
    )


__all__ = ["align_to_structure"]
