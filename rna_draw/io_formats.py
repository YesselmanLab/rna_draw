"""Reading RNA secondary-structure files: dot-bracket / FASTA, `.ct`, `.bpseq`.

The reading itself is the C++ engine's (`structure_io.hpp`), the same reader
the web editor uses, so a file opens identically in both.
"""

from __future__ import annotations

import os

from rna_draw import _layout_core


def parse_structure_file(path: str) -> tuple[str, str | None, str | None]:
    """Parse an RNA structure file into ``(ss, seq, name)``.

    The format is chosen from the file extension; a mislabeled table is still
    read when its text is one. The sequence comes back upper case with T
    written as U.

    Args:
        path: Path to the structure file.

    Returns:
        The dot-bracket structure (pseudoknots in ``[]{}<>``), the sequence
        and a name; the last two are ``None`` when the file has neither.
        Several strands are separated by ``+``, as `figure` takes them.

    Raises:
        ValueError: When no structure can be read from the file, or a bracket
            has no partner.
    """
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    structure, sequence, name = _layout_core.parse_structure_file(text, os.path.basename(path))
    return structure, sequence or None, name or None


# File-dialog filter fragment shared by the editor's Open action.
OPEN_FILTER = (
    "RNA documents (*.rnadoc.json *.rnadoc);;"
    "RNA structures (*.dbn *.dot *.ct *.bpseq *.fasta *.fa *.txt *.dat *.ss);;"
    "All files (*)"
)


__all__ = ["parse_structure_file", "OPEN_FILTER"]
