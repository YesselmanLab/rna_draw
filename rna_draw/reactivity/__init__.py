"""One liberal, sniffing DMS/SHAPE reactivity loader, shared by the CLI and
the desktop editor.

Non-negotiable scientific contract: a value reaches residue *i* only via an
explicit index column or (legacy 1-column files) exact-length line order;
0- vs 1-based is resolved by feasibility exclusion against the structure
length, never guessed; ambiguous, out-of-range, duplicate, all-missing, or
sequence-disagreeing data all RAISE rather than silently misalign. See
`rna_draw.reactivity.model`'s docstring for the full G1-G4 list.

HONESTY: the sequence cross-check (the strongest off-by-one detector) only
runs when the file supplies its own per-row letter column AND the caller
supplies a structure sequence. A plain `.shape`, a bare CSV, or a load with
no sequence gets NO cross-check -- an off-by-one file that happens to fit
the structure's length in isolation will not be caught.

The reading and fitting are the C++ engine's (`reactivity_io.hpp`), the same
code the web editor runs, so a file loads identically in both. No matplotlib,
no Qt: this package only ever produces per-residue coloring DATA, never
touches a coordinate.
"""

from __future__ import annotations

from .align import align_to_structure
from .loader import load_reactivity, parse_reactivity
from .model import (
    Alignment,
    ColumnSpec,
    ReactivityAlignmentError,
    ReactivityData,
    ReactivityError,
    ReactivityParseError,
)

__all__ = [
    "load_reactivity",
    "parse_reactivity",
    "align_to_structure",
    "ColumnSpec",
    "ReactivityData",
    "Alignment",
    "ReactivityError",
    "ReactivityParseError",
    "ReactivityAlignmentError",
]
