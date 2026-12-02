"""Golden parity: the C++ `layout_guaranteed` vs the frozen Python output.

`tests/resources/golden_port/pipeline.json` (frozen from the Python
`layout_guaranteed`, post-pass budget unbounded) is the arbiter. For
entries Python answered with `production`, `pseudoknot`, `fallback` or
`empty`, the C++ tier, radius, flag, overlap count and coordinates must
match (crossing pairs and routed lines are pinned by the pseudoknot
corpus's own parity test, `test_pseudoknot_parity.py`). C++ runs with
`exterior="line"` (Python had no exterior option; the WP5 options have
their own parity test, `test_layout_options_parity.py`).

Constructive rows: tier, radius, flag and overlap count come from
`pipeline.json`, coordinates from `constructive.json` (the same
`ConstructiveEngine().layout` output the Python constructive tier returned,
frozen with the compaction / area-min budgets unbounded). `pipeline.json`
was generated with Python's 8 s / 4 s wall-clock passes on a throttled
machine, which cut its ten constructive rows over 1,000 nt short
(`TIME_TRUNCATED_IDS`, WP6 results); its other four constructive rows equal
the unbounded output, which is asserted too.

The escalation alone is pinned too: `postpass.json`'s inputs are
`EscalatingClearanceEngine(PRODUCTION_CLEARANCE_LADDER)` coordinates.
"""

from __future__ import annotations

import pytest
from conftest import load_fixture

from rna_draw.layout import UNBOUNDED
from rna_draw.overlap_native import _native_available

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)

COORD_TOL = 1e-9
# libm drift over thousands of trig calls (electron-migration-plan.md Phase 1).
LARGE_ID = "edge/large_3995"
LARGE_COORD_TOL = 1e-6
PORTED_TIERS = {"production", "pseudoknot", "fallback", "empty"}
# pipeline.json constructive rows whose coordinates Python's wall-clock
# compaction / area-min budgets truncated (they differ from every
# deterministic run; see the WP6 results).
TIME_TRUNCATED_IDS = {
    "hard/bpRNA_RFAM_42877.dbn",
    "hard/bpRNA_RFAM_42928.dbn",
    "hard/bpRNA_RFAM_9487.dbn",
    "hard/bpRNA_RFAM_42905.dbn",
    "hard/bpRNA_RFAM_43089.dbn",
    "worst/bpRNA_RFAM_42854.dbn",
    "worst/bpRNA_CRW_55375.dbn",
    "worst/bpRNA_RFAM_42933.dbn",
    "worst/bpRNA_RFAM_42865.dbn",
    "edge/large_3995",
}

# Python skipped the post-pass above this many witnesses; the C++ default repairs them all.
PYTHON_POSTPASS_MAX_WITNESSES = 20

STRUCTURES = {row["id"]: row["structure"] for row in load_fixture("structures.json")}
PIPELINE_ROWS = load_fixture("pipeline.json")
PORTED_ROWS = [row for row in PIPELINE_ROWS if row["engine_name"] in PORTED_TIERS]
CONSTRUCTIVE_ROWS = [row for row in PIPELINE_ROWS if row["engine_name"] == "constructive"]
CONSTRUCTIVE_COORDS = {row["id"]: row for row in load_fixture("constructive.json")}
ESCALATION_ROWS = [row for row in load_fixture("postpass.json") if row["skipped"] is None]


def _cpp_layout(row: dict) -> dict:
    from rna_draw import _layout_core

    structure = STRUCTURES[row["id"]]
    return _layout_core.layout_guaranteed_native(
        structure,
        exterior="line",
        postpass_max_witnesses=PYTHON_POSTPASS_MAX_WITNESSES,
        tighten_loops=False,
        **UNBOUNDED,
    )


def _max_abs_diff(a: list[float], b: list[float]) -> float:
    return max((abs(p - q) for p, q in zip(a, b, strict=True)), default=0.0)


def _coord_tol(row_id: str) -> float:
    return LARGE_COORD_TOL if row_id == LARGE_ID else COORD_TOL


@requires_native
@pytest.mark.parametrize("row", PORTED_ROWS, ids=[row["id"] for row in PORTED_ROWS])
def test_ported_tiers_match_golden(row: dict) -> None:
    cpp = _cpp_layout(row)
    assert cpp["engine_name"] == row["engine_name"]
    assert cpp["node_r"] == row["node_r"]
    assert cpp["flagged"] == row["flagged"]
    assert cpp["num_overlaps"] == row["num_overlaps"]
    assert _max_abs_diff(cpp["x"], row["x"]) <= _coord_tol(row["id"])
    assert _max_abs_diff(cpp["y"], row["y"]) <= _coord_tol(row["id"])


@requires_native
@pytest.mark.parametrize("row", CONSTRUCTIVE_ROWS, ids=[row["id"] for row in CONSTRUCTIVE_ROWS])
def test_constructive_tier_matches_golden(row: dict) -> None:
    cpp = _cpp_layout(row)
    assert cpp["engine_name"] == "constructive"
    assert cpp["node_r"] == row["node_r"]
    assert cpp["flagged"] is True
    assert cpp["num_overlaps"] == row["num_overlaps"] == 0
    golden = CONSTRUCTIVE_COORDS[row["id"]]
    assert _max_abs_diff(cpp["x"], golden["x"]) <= COORD_TOL
    assert _max_abs_diff(cpp["y"], golden["y"]) <= COORD_TOL
    pipeline_diff = max(_max_abs_diff(row["x"], golden["x"]), _max_abs_diff(row["y"], golden["y"]))
    if row["id"] in TIME_TRUNCATED_IDS:
        assert pipeline_diff > COORD_TOL, "no longer truncated: drop it from TIME_TRUNCATED_IDS"
    else:
        assert pipeline_diff <= COORD_TOL


@requires_native
@pytest.mark.parametrize("row", ESCALATION_ROWS, ids=[row["id"] for row in ESCALATION_ROWS])
def test_escalating_layout_matches_postpass_inputs(row: dict) -> None:
    from rna_draw import _layout_core

    x, y = _layout_core.escalating_layout(STRUCTURES[row["id"]])
    assert _max_abs_diff(x, row["x"]) <= _coord_tol(row["id"])
    assert _max_abs_diff(y, row["y"]) <= _coord_tol(row["id"])
