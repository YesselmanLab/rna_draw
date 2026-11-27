"""Integrity of the frozen Phase 2 golden fixtures (`tests/resources/golden_port/`).

The C++ port is tested against these frozen Python outputs, so they must be
(1) exactly what `manifest.json` recorded, (2) complete -- one row per
structure, refusals recorded rather than dropped -- and (3) honest: every
`layout_guaranteed` row obeys never-silent.
"""

from __future__ import annotations

import json

from conftest import FIXTURE_FILES, GOLDEN_DIR, load_fixture, sha256_file

from rna_draw.overlap import OverlapParams, check_overlaps
from rna_draw.render_rna import get_pairmap_from_secstruct

STRUCTURES = load_fixture("structures.json")
PSEUDOKNOT_ROWS = load_fixture("pseudoknot.json")


def test_files_match_manifest_checksums() -> None:
    manifest = json.loads((GOLDEN_DIR / "manifest.json").read_text())
    assert sorted(manifest) == sorted(FIXTURE_FILES)
    for name in FIXTURE_FILES:
        assert sha256_file(GOLDEN_DIR / name) == manifest[name], f"{name} drifted from manifest"


def test_structure_set_is_the_planned_sixty() -> None:
    ids = [row["id"] for row in STRUCTURES]
    assert len(ids) == 60
    assert len(set(ids)) == 60
    large = next(row for row in STRUCTURES if row["id"] == "edge/large_3995")
    assert len(large["structure"]) == 3995
    assert large["source"] == "bpRNA_RFAM_43122.dbn"
    assert {"edge/empty", "edge/empty_loop"} <= set(ids)


def test_every_file_has_one_row_per_structure_in_order() -> None:
    ids = [row["id"] for row in STRUCTURES]
    for name in ("structure_tree.json", "postpass.json", "pipeline.json", "constructive.json"):
        assert [row["id"] for row in load_fixture(name)] == ids, name


def test_engine_refusals_are_recorded_not_dropped() -> None:
    postpass = {row["id"]: row for row in load_fixture("postpass.json")}
    assert postpass["edge/empty_loop"]["skipped"] == "empty loop"
    assert postpass["baseline/trna_midsize"]["skipped"] == "pseudoknot"
    pipeline = {row["id"]: row for row in load_fixture("pipeline.json")}
    assert pipeline["edge/empty"]["engine_name"] == "empty"
    assert pipeline["edge/empty_loop"]["flagged"] is True


def test_pipeline_rows_are_never_silent() -> None:
    for row in load_fixture("pipeline.json"):
        assert row["flagged"] or row["num_overlaps"] == 0, row["id"]


def test_constructive_rows_are_clean_or_refused() -> None:
    for row in load_fixture("constructive.json"):
        if "error" in row:
            assert row["error"].startswith("ConstructiveEngine"), row["id"]
            continue
        if not row["x"]:
            continue
        structure = next(s["structure"] for s in STRUCTURES if s["id"] == row["id"])
        pair_map = get_pairmap_from_secstruct(structure)
        assert check_overlaps(row["x"], row["y"], pair_map, OverlapParams()).passed, row["id"]


def test_postpass_rows_never_worsen_and_trace_every_move() -> None:
    for row in load_fixture("postpass.json"):
        if row["skipped"] is not None:
            continue
        result = row["result"]
        assert result["report_after"] <= row["report_before"]["count"], row["id"]
        assert len(result["trace"]) == result["moves_applied"], row["id"]
        assert len(row["report_before"]["witnesses"]) == row["report_before"]["count"]


def test_pseudoknot_set_is_the_corpus_plus_demo() -> None:
    corpus = json.loads((GOLDEN_DIR.parents[2] / "benchmarks" / "pseudoknot_set.json").read_text())
    pk_rows = [r for r in PSEUDOKNOT_ROWS if r["id"].startswith("pk/")]
    assert len(pk_rows) == 200
    assert [(r["id"], r["structure"]) for r in pk_rows] == [
        (f"pk/{entry['name']}", entry["structure"]) for entry in corpus
    ]
    assert "h_type_demo" in {r["id"] for r in PSEUDOKNOT_ROWS}
    assert any("stages" in r for r in PSEUDOKNOT_ROWS)


def test_pseudoknot_rows_are_never_silent() -> None:
    for row in PSEUDOKNOT_ROWS:
        if "error" in row:
            assert row["error"].startswith(("EngineError: ", "ValueError: ")), row["id"]
            continue
        assert row["flagged"] or row["num_overlaps"] == 0, row["id"]
        assert row["flagged"] or not row["crossing_lines"], row["id"]
