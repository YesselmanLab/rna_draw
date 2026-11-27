"""Add the native `layout_guaranteed_native` results the spike harness compares against.

For each fixture in `fixtures.json` (demo, crw1068, hard3995, plus the
pseudoknot fixtures added here: the mockup's H-type demo, the golden
`baseline/trna_midsize` row and an engine-test structure with a straight
crossing connector) this stores the C++ pipeline's Auto-exterior
output with every budget unbounded (deterministic, so WASM must agree),
including the pseudoknot tier's crossing pairs and routed lines, plus native
timings unbounded and at the default budgets. The pseudoknot fixtures carry
only `ss` and `guaranteed` (the harness skips their puzzler check).

Usage (repo root, py3 env, fresh `rna_draw._layout_core`):
    python web/spike/add_guaranteed_fixtures.py
"""

from __future__ import annotations

import json
import time
from pathlib import Path

from rna_draw import _layout_core

FIXTURES = Path(__file__).with_name("fixtures.json")
REPO = Path(__file__).resolve().parents[2]
UNBOUNDED = {
    "postpass_budget_s": None,
    "total_budget_s": None,
    "compaction_budget_s": None,
    "area_min_budget_s": None,
    "pseudoknot_budget_s": None,
}


def _pseudoknot_structures() -> dict[str, str]:
    """The pseudoknot fixtures: the mockup scene `pk`, `pipeline.json`'s pk
    row and `tests/test_pseudoknot_engine.py`'s PK-B regression structure."""
    scenes = json.loads((REPO / ".claude/mockups/web_editor_scenes.json").read_text())
    golden = json.loads((REPO / "tests/resources/golden_port/structures.json").read_text())
    by_id = {row["id"]: row["structure"] for row in golden}
    return {
        "h_type_demo": scenes["pk"]["ss"],
        "trna_midsize": by_id["baseline/trna_midsize"],
        "pk_b_rung": "((([[[[.....<<{]]]]))).>>}",
    }


def _timed(structure: str, **budgets: float | None) -> tuple[dict, float]:
    """One Auto layout and its wall time in seconds."""
    start = time.perf_counter()
    result = _layout_core.layout_guaranteed_native(structure, **budgets)
    return result, time.perf_counter() - start


def main() -> None:
    """Rewrite `fixtures.json` with a `guaranteed` block per fixture."""
    fixtures = json.loads(FIXTURES.read_text())
    for name, structure in _pseudoknot_structures().items():
        fixtures.setdefault(name, {"ss": structure})
    for name, fixture in fixtures.items():
        result, unbounded_s = _timed(fixture["ss"], **UNBOUNDED)
        _default, default_s = _timed(fixture["ss"])
        fixture["guaranteed"] = {
            "x": result["x"],
            "y": result["y"],
            "flagged": result["flagged"],
            "engine_name": result["engine_name"],
            "exterior_used": result["exterior_used"],
            "num_overlaps": result["num_overlaps"],
            "node_r": result["node_r"],
            "aspect": result["aspect"],
            "crossing_pairs": result["crossing_pairs"],
            "crossing_lines": result["crossing_lines"],
            "native_unbounded_s": unbounded_s,
            "native_default_s": default_s,
        }
        print(f"{name}: {result['engine_name']} {result['exterior_used']} {unbounded_s:.2f} s")
    FIXTURES.write_text(json.dumps(fixtures))


if __name__ == "__main__":
    main()
