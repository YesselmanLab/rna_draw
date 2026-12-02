"""Contract tests for the C++-backed `rna_draw.layout.layout_guaranteed` entry.

The tiers themselves are proven against the frozen golden fixtures by the
`test_*_parity.py` files; this file pins what the Python entry promises its
callers: never a silent overlap, a report equal to the frozen checker's, the
tier each kind of input reaches, option validation, and the shared helpers.
"""

from __future__ import annotations

import pytest
from conftest import random_structure

from rna_draw.layout import UNBOUNDED, LayoutResult, layout_guaranteed
from rna_draw.layout.base import (
    empty_report,
    has_empty_loop,
    is_pseudoknot_free,
    params_at_node_r,
)
from rna_draw.overlap import OverlapParams, check_overlaps

H_TYPE = "((((....[[[[....))))....]]]]"

# bpRNA_RFAM_35409.dbn (benchmarks/worst_set.json, 684 nt): the stock
# puzzler cannot lay it out clean; the production tier (escalation +
# post-pass) can.
PRODUCTION_CLEAN = (
    ".............................................((((((((...(((((((((....))))..("
    "((.......)))...........................)))))....................(((((((....."
    "..................(((((((((((.............................................(("
    "(((....)))))........................................((((...................."
    "...(((((((..............))))))).....(((((((................................."
    "................................................)))))))....................."
    "......................................................))))..........))))))))"
    ")))......................................((((((......(((((((................"
    "..............)))))))......))))))................)))))))...))))))))........."
)

# bpRNA_RNP_324.dbn (benchmarks/hard_set.json, 348 nt): the rigid post-pass
# moves leave one bulge nucleotide too close to its neighbour; nudging that
# nucleotide keeps the structure on the production tier.
NUDGE_CLEAN = (
    "..............((((........((((((((((.....)))))(((((((((((....)))))))))).)((."
    "..(((((............((((((((((....))))))))..)).......((((((.......))))))((((("
    "((((....)))))))).)..)))..)))))))))))))...((((......(((((((.(((((......)))))."
    "((((((.....))))))..))))))).....))))......((((((((....))))))))..............."
    "..(((((((((((....)))))))))))................"
)

# bpRNA_RNP_79.dbn (benchmarks/hard_set.json, 331 nt): its empty hairpin
# `()` would hang the production engine; the constructive tier draws it
# (flagged, clean).
CONSTRUCTIVE_CLEAN = (
    ".....((((((((((((((((((.((((((....)))))).............((((........((((((((((."
    "....)))))(((((....)))).)((...(((((...........((((()))..)).......((((((......"
    ".))))))(((((((((....))))))).)).)))..)))))))))))))...((((......((((((...((((("
    ".....))))))))))).....))))......((((((((....))))))))..........)))))))........"
    "...........).))))))))))...."
)

# A one-base hairpin between two lone bases cannot be drawn clean on a circle: an explicitly
# requested circle exterior stays dirty at the floor radius -- flagged,
# with witnesses in its report.
DIRTY_CIRCLE = ".(.)."


def _assert_never_silent(result: LayoutResult) -> None:
    assert result.flagged or result.report.passed


def _frozen_report(result: LayoutResult):
    """The frozen Python checker's report on `result` at its own radius."""
    params = params_at_node_r(OverlapParams(), result.node_r)
    return check_overlaps(result.x, result.y, result.pair_map, params)


class TestHelpers:
    @pytest.mark.parametrize("secstruct", ["(())", "....", "", "(((.)))"])
    def test_is_pseudoknot_free_true_cases(self, secstruct: str) -> None:
        assert is_pseudoknot_free(secstruct) is True

    @pytest.mark.parametrize("secstruct", ["([)]", "((", "(]"])
    def test_is_pseudoknot_free_false_cases(self, secstruct: str) -> None:
        assert is_pseudoknot_free(secstruct) is False

    @pytest.mark.parametrize("secstruct", ["()", "(())"])
    def test_has_empty_loop_true_cases(self, secstruct: str) -> None:
        assert has_empty_loop(secstruct) is True

    @pytest.mark.parametrize("secstruct", ["(...)", "....", ""])
    def test_has_empty_loop_false_cases(self, secstruct: str) -> None:
        assert has_empty_loop(secstruct) is False

    def test_empty_report_passed(self) -> None:
        assert empty_report().passed is True


class TestNeverSilent:
    @pytest.mark.timeout(60)
    @pytest.mark.parametrize("seed", range(5))
    @pytest.mark.parametrize("n", [5, 20, 60])
    @pytest.mark.parametrize("exterior", ["auto", "line", "arc", "circle"])
    def test_random_structures(self, seed: int, n: int, exterior: str) -> None:
        _assert_never_silent(layout_guaranteed(random_structure(seed, n), exterior=exterior))

    @pytest.mark.parametrize("diagram", ["circle_plot", "arc_plot"])
    def test_diagrams(self, diagram: str) -> None:
        result = layout_guaranteed(random_structure(3, 60), diagram=diagram)
        assert result.engine_name == diagram
        _assert_never_silent(result)


class TestReport:
    def test_clean_report_matches_the_frozen_checker(self) -> None:
        result = layout_guaranteed(random_structure(1, 60), exterior="line")
        assert result.report.passed
        assert _frozen_report(result).passed

    @pytest.mark.timeout(60)
    def test_dirty_report_matches_the_frozen_checker(self) -> None:
        result = layout_guaranteed(DIRTY_CIRCLE, exterior="circle")
        assert result.flagged
        assert result.report.num_overlaps > 0
        frozen = _frozen_report(result)
        assert result.report.counts_by_kind == frozen.counts_by_kind
        for ours, theirs in zip(result.report.witnesses, frozen.witnesses, strict=True):
            assert (ours.kind, ours.id_a, ours.id_b) == (theirs.kind, theirs.id_a, theirs.id_b)
            assert ours.separation == pytest.approx(theirs.separation, abs=1e-9)
            assert ours.overlap_depth == pytest.approx(theirs.overlap_depth, abs=1e-9)


class TestTiers:
    def test_small_hairpin_is_production(self) -> None:
        result = layout_guaranteed("((..))")
        assert result.engine_name == "production"
        assert result.flagged is False
        assert result.pair_map == [5, 4, -1, -1, 1, 0]

    @pytest.mark.timeout(60)
    def test_production_cleans_a_stock_dirty_structure(self) -> None:
        result = layout_guaranteed(PRODUCTION_CLEAN, exterior="line")
        assert result.engine_name == "production"
        assert result.flagged is False
        assert result.report.passed

    @pytest.mark.timeout(60)
    def test_nudge_keeps_a_bulge_overlap_on_the_production_tier(self) -> None:
        result = layout_guaranteed(NUDGE_CLEAN, exterior="line")
        assert result.engine_name == "production"
        assert result.flagged is False
        assert result.report.passed

    @pytest.mark.timeout(60)
    def test_constructive_rescues_a_production_dirty_structure(self) -> None:
        result = layout_guaranteed(CONSTRUCTIVE_CLEAN, exterior="line")
        assert result.engine_name == "constructive"
        assert result.flagged is True
        assert result.report.passed

    @pytest.mark.parametrize("exterior", ["line", "arc", "circle", "auto"])
    def test_one_nucleotide_has_finite_coordinates(self, exterior: str) -> None:
        result = layout_guaranteed(".", exterior=exterior)
        assert (result.x, result.y, result.flagged) == ([0.0], [0.0], False)

    def test_empty_structure(self) -> None:
        result = layout_guaranteed("")
        assert (result.x, result.y, result.engine_name) == ([], [], "empty")
        assert result.flagged is False

    @pytest.mark.parametrize("secstruct", [".((A)).", "..NN..", "..1..", "..X.."])
    def test_invalid_characters_fall_back_flagged(self, secstruct: str) -> None:
        result = layout_guaranteed(secstruct)
        assert result.engine_name == "fallback"
        assert result.flagged is True


class TestPseudoknots:
    @pytest.mark.parametrize("secstruct", ["([)]", H_TYPE])
    def test_reach_the_pseudoknot_tier(self, secstruct: str) -> None:
        result = layout_guaranteed(secstruct)
        assert result.engine_name == "pseudoknot"
        _assert_never_silent(result)

    def test_pk_free_input_never_reaches_the_pseudoknot_tier(self) -> None:
        assert layout_guaranteed("((((....))))").engine_name != "pseudoknot"

    def test_crossing_pairs_are_in_the_pair_map(self) -> None:
        result = layout_guaranteed(H_TYPE)
        for i, j in result.crossing_pairs:
            assert result.pair_map[i] == j
            assert result.pair_map[j] == i

    def test_routed_lines_end_on_their_nucleotides(self) -> None:
        result = layout_guaranteed(H_TYPE)
        for line in result.crossing_lines:
            assert line.points[0] == pytest.approx((result.x[line.i], result.y[line.i]))
            assert line.points[-1] == pytest.approx((result.x[line.j], result.y[line.j]))


class TestOptions:
    @pytest.mark.parametrize(
        "option", [{"exterior": "spiral"}, {"diagram": "tree"}, {"orientation": "up"}]
    )
    def test_unknown_option_raises_value_error(self, option: dict[str, str]) -> None:
        with pytest.raises(ValueError):
            layout_guaranteed("((..))", **option)

    def test_node_r_is_the_search_ceiling(self) -> None:
        result = layout_guaranteed(random_structure(2, 40), node_r=14.0)
        assert result.node_r <= 14.0
        _assert_never_silent(result)

    def test_unbounded_budgets_are_deterministic(self) -> None:
        structure = random_structure(4, 120)
        first = layout_guaranteed(structure, **UNBOUNDED)
        second = layout_guaranteed(structure, **UNBOUNDED)
        assert (first.x, first.y, first.node_r) == (second.x, second.y, second.node_r)

    @pytest.mark.parametrize("orientation", ["wide", "tall"])
    def test_orientation_shapes_the_bounding_box(self, orientation: str) -> None:
        result = layout_guaranteed("((((....))))" * 4, exterior="line", orientation=orientation)
        width = max(result.x) - min(result.x)
        height = max(result.y) - min(result.y)
        assert (width >= height) == (orientation == "wide")
