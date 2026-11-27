"""Golden parity: the C++ `structure_tree` port vs the frozen Python output.

`tests/resources/golden_port/structure_tree.json` (frozen from the Python
`structure_tree` module) is the arbiter. Every field must match EXACTLY -- loop creation order,
member order and child order feed the post-pass candidate order, so a
reordering here is a port bug, not a tolerance question.
"""

from __future__ import annotations

import pytest
from conftest import load_fixture

from rna_draw.overlap_native import _native_available

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)

STRUCTURES = {row["id"]: row["structure"] for row in load_fixture("structures.json")}
TREE_ROWS = [row for row in load_fixture("structure_tree.json") if row["skipped"] is None]


def _full_stacks(row: dict) -> list[list[list[int]]]:
    """Rebuild every nucleotide's enclosing-pair stack from the golden row.

    The fixture stores only the innermost pair per nucleotide; the rest of
    the stack is the chain of parent pairs, read off the golden `loops`.
    """
    parent: dict[tuple[int, int], list[int] | None] = {}
    for loop in row["loops"]:
        for child in loop["children"]:
            parent[tuple(child["closing_pair"])] = loop["closing_pair"]
    stacks = []
    for pair in row["enclosing_innermost"]:
        stack = []
        while pair is not None:
            stack.append(pair)
            pair = parent[tuple(pair)]
        stacks.append(stack[::-1])
    return stacks


@requires_native
@pytest.mark.parametrize("row", TREE_ROWS, ids=[row["id"] for row in TREE_ROWS])
def test_structure_tree_matches_golden(row: dict) -> None:
    from rna_draw import _layout_core

    structure = STRUCTURES[row["id"]]
    summary = _layout_core.structure_tree_summary(structure)
    assert summary["loops"] == row["loops"]
    assert summary["enclosing_pairs"] == _full_stacks(row)

    for query in row["lca"]:
        assert _layout_core.lca_loop_and_branches(structure, query["ka"], query["kb"]) == query

    for stem in row["collapse_stem"]:
        i, j = stem["start_pair"]
        depth, loop = _layout_core.collapse_stem(structure, i, j)
        assert (depth, loop["closing_pair"]) == (stem["depth"], stem["loop"])


@requires_native
def test_pseudoknot_is_refused() -> None:
    from rna_draw import _layout_core

    with pytest.raises(ValueError):
        _layout_core.structure_tree_summary("((..[[..))..]]")
