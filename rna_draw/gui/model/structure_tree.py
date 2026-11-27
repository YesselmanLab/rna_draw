"""Loop/branch structure tree of a drawing's pair map, for the GUI model.

A topological view only -- no coordinates are baked in. It answers which
contiguous slice of nucleotide indices a branch (stem + everything it
encloses) owns, and which loop encloses a nucleotide, for selection,
scoping and the hinge. It stays in Python (not the C++
`structure_tree_summary`) because a drawn pair map may keep crossing PK-B
connectors the C++ tree rejects.

For a well-nested pair map every base pair `(i, j)` owns the contiguous
index range `[i, j]`, so a rigid transform on that range never splits a
stem or a loop. `build_structure_tree` is its own pure recursive descent
(`render_rna.add_nodes_recursive` calls `sys.exit(0)` on malformed input).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field


@dataclass(frozen=True)
class Branch:
    """A stem, and everything nested inside it, hanging off a loop.

    Args:
        closing_pair: The `(i, j)` base pair that opens this branch.
        start: First nucleotide index owned by this branch (equals `i`).
        end: Last nucleotide index owned by this branch (equals `j`).
    """

    closing_pair: tuple[int, int]
    start: int
    end: int


@dataclass
class Loop:
    """A loop: the flat ring of nucleotides directly inside a closing pair.

    Args:
        closing_pair: The base pair that closes this loop, or `None` for
            the exterior loop (the 5'/3' ends and any top-level branches).
        members: Nucleotide indices lying directly on this loop's
            boundary, in structure order: the closing pair's own two
            indices (first and last, if any), every unpaired nucleotide
            directly in the loop, and the first index of each child
            branch (the branch's own closing partner is not duplicated
            here -- it belongs to the branch's rigid slice, not the
            loop's boundary).
        children: Branches hanging directly off this loop.
    """

    closing_pair: tuple[int, int] | None
    members: list[int] = field(default_factory=list)
    children: list[Branch] = field(default_factory=list)


@dataclass
class StructureTree:
    """The full loop/branch decomposition of one pseudoknot-free structure.

    Args:
        exterior: The top-level loop (nucleotides not inside any pair).
        loops: Every loop, exterior included, in the order they were
            closed by `build_structure_tree`'s descent.
        enclosing_pairs: `enclosing_pairs[k]` is the stack of base pairs
            whose range contains index `k`, ordered outermost-first. If
            `k` is itself a pair endpoint, that pair is the innermost
            (last) entry.
        loop_by_closing_pair: Maps a closing pair (or `None` for the
            exterior loop) to its `Loop`.
    """

    exterior: Loop
    loops: list[Loop]
    enclosing_pairs: dict[int, list[tuple[int, int]]]
    loop_by_closing_pair: dict[tuple[int, int] | None, Loop]


@dataclass
class _BuildState:
    """Accumulators threaded through `_descend`'s recursion.

    Grouped into one object so `_descend` stays within the standard's
    4-parameter guideline instead of passing three accumulators loose.

    Args:
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired.
        loops: Every completed `Loop` is appended here.
        loop_by_closing_pair: Closing-pair-to-`Loop` lookup being built.
        enclosing_pairs: Per-index nesting stacks being built.
    """

    pair_map: Sequence[int]
    loops: list[Loop]
    loop_by_closing_pair: dict[tuple[int, int] | None, Loop]
    enclosing_pairs: dict[int, list[tuple[int, int]]]


def _descend(
    state: _BuildState,
    span: tuple[int, int],
    closing_pair: tuple[int, int] | None,
    stack: list[tuple[int, int]],
) -> Loop:
    """Build one loop by scanning `span`, recursing into each branch.

    Args:
        state: Shared accumulators (see `_BuildState`).
        span: `(lo, hi)`, this loop's flat scan range (inclusive).
        closing_pair: This loop's own closing pair, or `None` for the
            exterior loop.
        stack: The enclosing-pair stack in effect for `span` (does NOT
            include `closing_pair` itself; callers pass the parent's
            stack, and a child branch's stack gets `closing_pair`
            appended when it recurses).

    Returns:
        The completed `Loop` for `span`.
    """
    lo, hi = span
    loop = Loop(closing_pair=closing_pair)
    if closing_pair is not None:
        loop.members.append(closing_pair[0])

    i = lo
    while i <= hi:
        j = state.pair_map[i]
        if j == -1:
            state.enclosing_pairs[i] = list(stack)
            loop.members.append(i)
            i += 1
            continue
        loop.members.append(i)
        loop.children.append(Branch(closing_pair=(i, j), start=i, end=j))
        child_stack = [*stack, (i, j)]
        state.enclosing_pairs[i] = child_stack
        state.enclosing_pairs[j] = child_stack
        _descend(state, (i + 1, j - 1), (i, j), child_stack)
        i = j + 1

    if closing_pair is not None:
        loop.members.append(closing_pair[1])
    state.loops.append(loop)
    state.loop_by_closing_pair[closing_pair] = loop
    return loop


def build_structure_tree(pair_map: Sequence[int]) -> StructureTree:
    """Build the loop/branch tree of a pseudoknot-free structure.

    Args:
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired (see `render_rna.get_pairmap_from_secstruct`).
            Must be well-nested (pseudoknot-free); see module docstring.

    Returns:
        The `StructureTree` describing every loop and branch.
    """
    state = _BuildState(pair_map=pair_map, loops=[], loop_by_closing_pair={}, enclosing_pairs={})
    exterior = _descend(state, (0, len(pair_map) - 1), None, [])
    return StructureTree(
        exterior=exterior,
        loops=state.loops,
        enclosing_pairs=state.enclosing_pairs,
        loop_by_closing_pair=state.loop_by_closing_pair,
    )


def loop_center(
    members: Sequence[int], x: Sequence[float], y: Sequence[float]
) -> tuple[float, float]:
    """Centroid of a set of nucleotides at their current coordinates.

    Computed on demand rather than stored on `Loop`, because coordinates
    mutate as the user edits the drawing.

    Args:
        members: Nucleotide indices to average (typically `Loop.members`,
            but any index sequence works -- e.g. a branch's own range).
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.

    Returns:
        `(cx, cy)`, the mean position of `members`.

    Raises:
        ValueError: If `members` is empty.
    """
    if not members:
        raise ValueError("cannot compute a center of zero members")
    cx = sum(x[m] for m in members) / len(members)
    cy = sum(y[m] for m in members) / len(members)
    return cx, cy


__all__ = ["Branch", "Loop", "StructureTree", "build_structure_tree", "loop_center"]
