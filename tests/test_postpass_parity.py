"""Golden parity: the C++ post-pass port vs the frozen Python output.

`tests/resources/golden_port/postpass.json` (frozen from the Python
`remove_overlaps`, unbounded time budget) is the arbiter. For every
pseudoknot-free, non-empty-loop fixture the C++ `remove_overlaps` must
accept the SAME moves in the SAME order (`trace` line for line), reach the
same overlap count, and land within `COORD_TOL` of Python's coordinates.

Also checks the witness ORDER the post-pass walks: the C++ checker sorts by
`OverlapKind`'s integer value, Python by its string value, so the post-pass
re-sorts (`postpass.hpp`'s `sorted_like_python`); `test_witness_order_*`
pins the finding against the recorded Python order.
"""

from __future__ import annotations

import pytest
from conftest import load_fixture

from rna_draw.overlap_native import _native_available
from rna_draw.render_rna import get_pairmap_from_secstruct

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)

COORD_TOL = 1e-9
LARGE_ID = "edge/large_3995"

# Python's `OverlapKind` is a `str` Enum, so witnesses sort by kind STRING.
PYTHON_KIND_RANK = {"capsule_capsule": 0, "disk_capsule": 1, "disk_disk": 2}

STRUCTURES = {row["id"]: row["structure"] for row in load_fixture("structures.json")}
POSTPASS_ROWS = [row for row in load_fixture("postpass.json") if row["skipped"] is None]


def _cpp_remove_overlaps(row: dict) -> dict:
    from rna_draw import _layout_core

    node_r, backbone_hw, pair_hw, tol = row["params"]
    pair_map = get_pairmap_from_secstruct(STRUCTURES[row["id"]])
    return _layout_core.remove_overlaps(
        row["x"], row["y"], pair_map, node_r, backbone_hw, pair_hw, tol
    )


def _max_abs_diff(a: list[float], b: list[float]) -> float:
    return max((abs(p - q) for p, q in zip(a, b, strict=True)), default=0.0)


@requires_native
@pytest.mark.parametrize("row", POSTPASS_ROWS, ids=[row["id"] for row in POSTPASS_ROWS])
def test_witness_order_matches_python_after_resort(row: dict) -> None:
    from rna_draw import _layout_core

    if len(row["x"]) < 2:
        pytest.skip("checker not run below 2 nucleotides")
    node_r, backbone_hw, pair_hw, tol = row["params"]
    pair_map = get_pairmap_from_secstruct(STRUCTURES[row["id"]])
    cpp_rows = _layout_core.check_overlaps_report(
        row["x"], row["y"], pair_map, node_r, backbone_hw, pair_hw, tol
    )
    cpp_keys = [list(r[:5]) for r in cpp_rows]
    resorted = sorted(cpp_keys, key=lambda k: (PYTHON_KIND_RANK[k[0]], k[1], k[2], k[3], k[4]))
    assert resorted == row["report_before"]["witnesses"]


@requires_native
@pytest.mark.parametrize("row", POSTPASS_ROWS, ids=[row["id"] for row in POSTPASS_ROWS])
def test_remove_overlaps_matches_golden(row: dict) -> None:
    cpp = _cpp_remove_overlaps(row)
    golden = row["result"]
    assert cpp["before"] == row["report_before"]["count"]
    assert cpp["moves"] == golden["moves_applied"]
    assert cpp["trace"] == golden["trace"]
    assert cpp["after"] == golden["report_after"]
    assert _max_abs_diff(cpp["x"], golden["x"]) <= COORD_TOL
    assert _max_abs_diff(cpp["y"], golden["y"]) <= COORD_TOL
