"""Parity: the C++ Auto exterior rule (Phase 2 WP5) vs the WP1 measurement.

Every measured row of `benchmarks/layout_defaults_result.json` is replayed
through `_layout_core.choose_exterior` and the Python `AutoRule`
(`benchmarks.layout_defaults.choose_exterior`), which must agree. (The curl
and orientation were compared against their Python originals until WP8
deleted those; `exterior_shape_test` / `orient_test` (ctest) and
`test_layout_guaranteed.py` cover them now.)
"""

from __future__ import annotations

import json

import pytest

from benchmarks.layout_defaults import RESULT_JSON, choose_exterior
from rna_draw.overlap_native import _native_available

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)


@requires_native
def test_auto_rule_matches_wp1_rows() -> None:
    from rna_draw import _layout_core

    rows = [row for row in json.loads(RESULT_JSON.read_text())["rows"] if row["status"] == "ok"]
    assert len(rows) == 553
    for row in rows:
        inputs = (
            row["n_domains"],
            row["line"]["aspect"],
            row["arc"]["clean"],
            row["circle"]["clean"],
        )
        assert _layout_core.choose_exterior(*inputs) == choose_exterior(*inputs), row["name"]
