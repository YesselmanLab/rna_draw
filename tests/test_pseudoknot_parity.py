"""Golden parity: the C++ pseudoknot tier vs the frozen Python output (WP7).

`tests/resources/golden_port/pseudoknot.json` (frozen from the Python
`layout_pseudoknot` with every wall-clock budget unbounded: all 200
`benchmarks/pseudoknot_set.json` structures, the mockup's H-type demo and
the engine-test structures) is the arbiter. C++ (`layout_guaranteed_native`,
whose tier 3 is the C++ `layout_pseudoknot`) must land within `COORD_TOL`
of the frozen coordinates and routed-line vertices, with identical radius,
flag, overlap count, drawn pair map, crossing pairs and nested tier; for
the stage rows every intermediate (parse, extraction, nested layout, bias,
placement) matches too. Synthetic structures (random pseudoknots, an
invalid character) reach the placement outcomes. Never-silent: an
unflagged C++ result is checker-clean.
"""

from __future__ import annotations

import random

import pytest
from conftest import load_fixture, random_structure

from rna_draw.layout import UNBOUNDED
from rna_draw.overlap_native import _native_available

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)

COORD_TOL = 1e-9

ROWS = load_fixture("pseudoknot.json")
STAGE_ROWS = [row for row in ROWS if "stages" in row]


def _random_pseudoknot(seed: int, n: int) -> str:
    """A random `().` structure with up to three `[]`/`{}` stems laid over
    its unpaired positions (crossing or not, as they fall)."""
    chars = list(random_structure(seed, n))
    rng = random.Random(seed)
    for open_char, close_char in (("[", "]"), ("{", "}"), ("[", "]")):
        free = [k for k, c in enumerate(chars) if c == "."]
        if len(free) < 4:
            break
        i, j = sorted(rng.sample(free, 2))
        length = rng.randint(1, 4)
        for k in range(length):
            if i + k < j - k and chars[i + k] == "." and chars[j - k] == ".":
                chars[i + k], chars[j - k] = open_char, close_char
    return "".join(chars)


SYNTHETIC = {
    "invalid_letter": ".((A)).",
    "square_brackets_no_crossing": "((((....))))[((((....))))]",
    **{f"random_pk_{seed}": _random_pseudoknot(seed, 40 + seed) for seed in range(20)},
}


def _cpp(structure: str) -> dict:
    from rna_draw import _layout_core

    return _layout_core.layout_guaranteed_native(
        structure, exterior="line", tighten_loops=False, **UNBOUNDED
    )


def _cpp_stages(structure: str) -> dict | str:
    """C++ `pseudoknot_stages`, unbounded, or `"<Python type>: message"`."""
    from rna_draw import _layout_core

    try:
        return _layout_core.pseudoknot_stages(structure)
    except ValueError as exc:
        return f"ValueError: {exc}"
    except RuntimeError as exc:
        return f"EngineError: {exc}"


def _max_abs_diff(a: list[float], b: list[float]) -> float:
    return max((abs(p - q) for p, q in zip(a, b, strict=True)), default=0.0)


def _pairs(pairs: list) -> list[list[int]]:
    return [list(pair) for pair in pairs]


def _assert_lines(cpp: list, golden: list) -> None:
    """Routed lines: same `(i, j)` and vertex count in order, vertices within `COORD_TOL`."""
    assert len(cpp) == len(golden)
    for (c_i, c_j, c_points), (g_i, g_j, g_points) in zip(cpp, golden):
        assert (c_i, c_j, len(c_points)) == (g_i, g_j, len(g_points))
        for c_point, g_point in zip(c_points, g_points):
            assert _max_abs_diff(list(c_point), g_point) <= COORD_TOL


def _assert_result(cpp: dict, golden: dict) -> None:
    """A C++ result dict against a `pseudoknot.json`-shaped row."""
    assert cpp["node_r"] == golden["node_r"]
    assert cpp["flagged"] == golden["flagged"]
    assert cpp["num_overlaps"] == golden["num_overlaps"]
    assert list(cpp["pair_map"]) == golden["pair_map"]
    assert _pairs(cpp["crossing_pairs"]) == golden["crossing_pairs"]
    assert _max_abs_diff(cpp["x"], golden["x"]) <= COORD_TOL
    assert _max_abs_diff(cpp["y"], golden["y"]) <= COORD_TOL
    _assert_lines(cpp["crossing_lines"], golden["crossing_lines"])


def _assert_pipeline_matches(structure: str, golden: dict) -> None:
    """`layout_guaranteed_native` against a row: the pseudoknot tier, or
    the flagged circle fallback where Python's tier raises."""
    cpp = _cpp(structure)
    if "error" in golden:
        assert cpp["engine_name"] == "fallback" and cpp["flagged"]
        assert _cpp_stages(structure) == golden["error"]
        return
    assert cpp["engine_name"] == "pseudoknot"
    assert cpp["exterior_used"] == "line"
    _assert_result(cpp, golden)
    assert cpp["flagged"] or cpp["num_overlaps"] == 0, "never-silent"


@requires_native
@pytest.mark.parametrize("row", ROWS, ids=[row["id"] for row in ROWS])
def test_layout_matches_golden(row: dict) -> None:
    _assert_pipeline_matches(row["structure"], row)
    if "error" not in row:
        assert _cpp_stages(row["structure"])["nested_engine_name"] == row["nested_engine_name"]


@requires_native
@pytest.mark.parametrize("name", list(SYNTHETIC))
def test_synthetic_layouts_are_never_silent(name: str) -> None:
    cpp = _cpp(SYNTHETIC[name])
    assert cpp["flagged"] or cpp["num_overlaps"] == 0


@requires_native
def test_synthetic_set_reaches_the_interesting_paths() -> None:
    random_rows = [_cpp_stages(s) for name, s in SYNTHETIC.items() if name.startswith("random")]
    assert any(row["pk_b_pairs"] for row in random_rows), "a straight crossing connector"
    assert any(row["pk_a_lines"] for row in random_rows), "a routed line"
    assert any(row["unplaced"] for row in random_rows), "an unplaced stem"
    assert not _cpp_stages(SYNTHETIC["square_brackets_no_crossing"])["flagged"]
    assert _cpp_stages(SYNTHETIC["invalid_letter"]).startswith("ValueError: ")


@requires_native
def test_budget_none_is_unbounded_and_tiny_budget_flags() -> None:
    from rna_draw import _layout_core

    demo = next(row for row in ROWS if row["id"] == "h_type_demo")
    spent = _layout_core.layout_guaranteed_native(
        demo["structure"], exterior="line", pseudoknot_budget_s=1e-9
    )
    assert spent["engine_name"] == "pseudoknot" and spent["flagged"]
    assert spent["crossing_lines"] == []


# ---------------------------------------------------------------------
# Stage-by-stage parity
# ---------------------------------------------------------------------


@requires_native
@pytest.mark.parametrize("row", STAGE_ROWS, ids=[row["id"] for row in STAGE_ROWS])
def test_stages_match_golden(row: dict) -> None:
    from rna_draw import _layout_core

    golden = row["stages"]
    cpp = _layout_core.pseudoknot_stages(row["structure"])
    assert _pairs(cpp["pairs"]) == golden["pairs"]
    for name in ("stems", "retained", "crossing", "unplaced"):
        assert _pairs(cpp[name]) == golden[name], name
    assert cpp["nested"] == golden["nested"]
    assert cpp["nested_engine_name"] == row["nested_engine_name"]
    assert cpp["nested_node_r"] == golden["nested_node_r"]
    assert cpp["nested_flagged"] == golden["nested_flagged"]
    assert _max_abs_diff(cpp["nested_x"], golden["nested_x"]) <= COORD_TOL
    assert _max_abs_diff(cpp["nested_y"], golden["nested_y"]) <= COORD_TOL
    assert _max_abs_diff(cpp["biased_x"], golden["biased"][0]) <= COORD_TOL
    assert _max_abs_diff(cpp["biased_y"], golden["biased"][1]) <= COORD_TOL
    assert _pairs(cpp["pk_b_pairs"]) == golden["pk_b_pairs"]
    _assert_lines(cpp["pk_a_lines"], golden["pk_a_lines"])
    _assert_result(cpp, row)


@requires_native
@pytest.mark.parametrize("row", STAGE_ROWS, ids=[row["id"] for row in STAGE_ROWS])
def test_module_entry_points_match_golden(row: dict) -> None:
    """The bias and the placement alone, fed Python's own inputs."""
    from rna_draw import _layout_core
    from rna_draw.render_rna import get_pairmap_from_secstruct

    golden = row["stages"]
    pair_map = get_pairmap_from_secstruct(golden["nested"])
    crossing = [tuple(stem) for stem in golden["crossing"]]
    if not golden["nested_flagged"]:
        bx, by = _layout_core.pseudoknot_bias(
            golden["nested_x"], golden["nested_y"], pair_map, crossing, golden["nested_node_r"]
        )
        assert _max_abs_diff(bx, golden["biased"][0]) <= COORD_TOL
        assert _max_abs_diff(by, golden["biased"][1]) <= COORD_TOL
    placement = _layout_core.pseudoknot_place_crossings(
        golden["biased"][0], golden["biased"][1], pair_map, crossing, golden["nested_node_r"]
    )
    assert _pairs(placement["pk_b_pairs"]) == golden["pk_b_pairs"]
    assert _pairs(placement["unplaced"]) == golden["unplaced"]
    _assert_lines(placement["pk_a_lines"], golden["pk_a_lines"])
