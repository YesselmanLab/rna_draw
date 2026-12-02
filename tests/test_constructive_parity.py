"""Golden parity: the C++ constructive engine vs the frozen Python output (WP6).

`tests/resources/golden_port/constructive.json` (frozen from the Python
`ConstructiveEngine().layout` with the compaction / area-min wall-clock
budgets unbounded) is the arbiter: for every fixture structure C++ must
raise the same error message or land within `COORD_TOL` of the frozen
coordinates, and for the stage structures match every intermediate
(envelope caches, sound placement, area-min and compaction steps).
Synthetic structures reach paths the fixtures never take (pinned degree-2
chains, higher margin scales, the reach cap). Never-silent: every
constructive layout C++ returns is checker-clean.
"""

from __future__ import annotations

import math

import pytest
from conftest import load_fixture, random_structure

from rna_draw.overlap import OverlapParams, check_overlaps
from rna_draw.overlap_native import _native_available
from rna_draw.render_rna import get_pairmap_from_secstruct

requires_native = pytest.mark.skipif(
    not _native_available(), reason="rna_draw._layout_core not importable"
)

# Loose enough for libm differences between platforms (goldens are from macOS).
COORD_TOL = 1e-6

STRUCTURES = {row["id"]: row["structure"] for row in load_fixture("structures.json")}
CONSTRUCTIVE_ROWS = load_fixture("constructive.json")
STAGE_ROWS = [row for row in CONSTRUCTIVE_ROWS if "stages" in row]



def make_degree2_chain(levels: int) -> str:
    """`levels` nested degree-2 multiloops (a 3-nt side hairpin plus the
    continuing branch each) ending in a 3-nt terminal hairpin -- the chain
    the envelope's straight continuation pins."""
    inner = "(...)"
    for _ in range(levels):
        inner = "((...)" + inner + ")"
    return inner


# Paths the 60 fixtures never take (all of them build at margin 1.0 with no
# pinned degree-2 loop).
SYNTHETIC = {
    "degree2_chain_10": make_degree2_chain(10),
    "degree2_chain_20": make_degree2_chain(20),
    "degree2_chain_60": make_degree2_chain(60),
    "degree2_chain_220_reach_cap": make_degree2_chain(220),
    "dirty_after_five_margins": ".(..(..)(..))(..).",
    "bare_empty_loops": "().()",
    "over_4000_nt": "." * 4001,
    "margin_5.0": random_structure(106, 30),
    "margin_2.0": random_structure(24, 40),
    "margin_3.0": random_structure(32, 40),
    **{f"random_50_seed_{seed}": random_structure(seed, 50) for seed in range(30)},
}


def _cpp_layout(structure: str) -> tuple[list[float], list[float]] | str:
    """C++ `constructive_layout`, unbounded: `(x, y)` or the error message."""
    from rna_draw import _layout_core

    try:
        x, y = _layout_core.constructive_layout(structure, None, None)
    except RuntimeError as exc:
        return str(exc)
    return x, y


def _max_abs_diff(a: list[float], b: list[float]) -> float:
    return max((abs(p - q) for p, q in zip(a, b, strict=True)), default=0.0)


def _assert_same(cpp: tuple | str, expected: tuple | str) -> None:
    if isinstance(expected, str):
        assert cpp == expected
        return
    assert not isinstance(cpp, str), cpp
    assert _max_abs_diff(cpp[0], expected[0]) <= COORD_TOL
    assert _max_abs_diff(cpp[1], expected[1]) <= COORD_TOL


def _assert_clean(structure: str, cpp: tuple | str) -> None:
    if isinstance(cpp, str) or len(structure) == 0:
        return
    report = check_overlaps(cpp[0], cpp[1], get_pairmap_from_secstruct(structure), OverlapParams())
    assert report.passed, f"never-silent: {report.num_overlaps} overlaps"


def _expected(row: dict) -> tuple | str:
    return row["error"] if "error" in row else (row["x"], row["y"])


@requires_native
@pytest.mark.parametrize("row", CONSTRUCTIVE_ROWS, ids=[row["id"] for row in CONSTRUCTIVE_ROWS])
def test_layout_matches_golden(row: dict) -> None:
    cpp = _cpp_layout(STRUCTURES[row["id"]])
    _assert_same(cpp, _expected(row))
    _assert_clean(STRUCTURES[row["id"]], cpp)


@requires_native
@pytest.mark.timeout(120)
@pytest.mark.parametrize("name", list(SYNTHETIC))
def test_synthetic_layouts_are_clean_or_refused(name: str) -> None:
    _assert_clean(SYNTHETIC[name], _cpp_layout(SYNTHETIC[name]))


@requires_native
def test_synthetic_set_reaches_the_untested_paths() -> None:
    from rna_draw import _layout_core

    for name in ("margin_5.0", "margin_2.0", "margin_3.0"):
        stages = _layout_core.constructive_stages(SYNTHETIC[name])
        assert stages["margin_scale"] == float(name.split("_")[1]), name
    envelope = _layout_core.constructive_envelope(SYNTHETIC["degree2_chain_20"])
    assert any(envelope["degree2_pinned"].values()), "a 20-level chain pins"
    assert "reach" in _cpp_layout(SYNTHETIC["degree2_chain_220_reach_cap"])
    assert "dirty layout" in _cpp_layout(SYNTHETIC["dirty_after_five_margins"])


# ---------------------------------------------------------------------
# Stage-by-stage parity
# ---------------------------------------------------------------------


def _assert_steps(cpp: list, golden: list) -> None:
    assert len(cpp) == len(golden)
    for (c_opener, c_value, c_kept), (g_opener, g_value, g_kept) in zip(cpp, golden):
        assert (c_opener, c_kept) == (g_opener, g_kept)
        # The value is a bounding-box area, so its size sets the tolerance.
        assert math.isclose(c_value, g_value, rel_tol=1e-9, abs_tol=COORD_TOL)


def _assert_envelope(cpp: dict, golden: dict) -> None:
    # Python fills lateral reaches lazily; C++ fills every one bottom-up.
    for name in ("branch_reach", "lateral_reach", "degree2_pinned"):
        golden_items = {(i, j): value for i, j, value in golden[name]}
        if name != "lateral_reach":
            assert set(cpp[name]) == set(golden_items), name
        for pair, value in golden_items.items():
            assert abs(cpp[name][pair] - value) <= COORD_TOL, (name, pair)
    assert set(cpp["loop_packing"]) == {(i, j) for i, j, *_ in golden["loop_packing"]}
    for i, j, radius, angles in golden["loop_packing"]:
        cpp_radius, cpp_angles = cpp["loop_packing"][(i, j)]
        assert cpp_radius == radius
        assert _max_abs_diff(cpp_angles, angles) <= COORD_TOL


@requires_native
@pytest.mark.parametrize("row", STAGE_ROWS, ids=[row["id"] for row in STAGE_ROWS])
def test_stages_match_golden(row: dict) -> None:
    from rna_draw import _layout_core

    structure, golden = STRUCTURES[row["id"]], row["stages"]
    cpp = _layout_core.constructive_stages(structure)
    assert cpp["margin_scale"] == golden["margin_scale"]
    _assert_envelope(
        _layout_core.constructive_envelope(structure, golden["margin_scale"]), golden["envelope"]
    )
    for name in ("sound", "rotated", "rotated_compacted", "plain_compacted"):
        _assert_same(cpp[name], tuple(golden[name]))
    for name in ("area_min_steps", "rotated_compaction_steps", "plain_compaction_steps"):
        _assert_steps(cpp[name], golden[name])
