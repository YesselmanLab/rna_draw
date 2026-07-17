"""Never-hang guard for the pseudoknot layout engine: `layout_pseudoknot`'s
Phase 3 crossing placement (`placement.place_crossings`) has a candidate
search whose cost is combinatorial in structure size (a quadruple-nested
candidate loop in `routing.find_offset_staple_route` times a linear
per-candidate overlap scan). A large nested pseudoknot used to blow this up
from ~10ms to tens of seconds (an 840 nt structure effectively hung). A
wall-clock budget (`engine._PK_TIME_BUDGET_S`, threaded down as `deadline`
through `place_crossings` -> `_place_one_stem` -> `_route_stem` ->
`_route_pair` -> `routing.find_staple_route`/`find_offset_staple_route`,
checked via `routing.check_deadline`) raises `EngineError` once exceeded;
`place_crossings` CATCHES it, flags the remaining crossings as unplaced, and
keeps the fast nested layout -- so a large pseudoknot yields a legible nested
`"pseudoknot"` result (flagged), NOT the far-slower-to-render circle fallback.
Separately, above `placement.CHEAP_ROUTING_ABOVE_NT` nucleotides the expensive
staple search is skipped outright (direct-route-or-flag), so a big rRNA never
even enters the combinatorial phase.

These tests pin: (1) the deadline guard fires and raises `EngineError` once
past (unit level); (2) `layout_guaranteed` on a budget-spent input keeps the
flagged nested pseudoknot layout rather than hanging or discarding it; (3) a
large nested pseudoknot completes end-to-end in bounded wall-clock time; (4) a
small pseudoknot is unaffected -- it still lays out via the real
`"pseudoknot"` engine, fast.
"""

from __future__ import annotations

import time

import pytest

from rna_draw.layout import pseudoknot as pseudoknot_pkg
from rna_draw.layout.base import EngineError
from rna_draw.layout.pipeline import layout_guaranteed
from rna_draw.layout.pseudoknot.engine import layout_pseudoknot
from rna_draw.layout.pseudoknot.routing import check_deadline
from rna_draw.overlap import OverlapParams

H_TYPE = "((((....[[[[....))))....]]]]"
LARGE_PK_420NT = H_TYPE * 15
LARGE_PK_840NT = H_TYPE * 30
LARGE_STRUCTURE_BUDGET_S = 8.0


class TestCheckDeadlineUnit:
    """Direct unit coverage of `routing.check_deadline` in isolation."""

    def test_past_deadline_raises_engine_error(self) -> None:
        past = time.monotonic() - 1.0
        with pytest.raises(EngineError):
            check_deadline(past)

    def test_future_deadline_does_not_raise(self) -> None:
        future = time.monotonic() + 60.0
        check_deadline(future)  # must not raise

    def test_none_deadline_is_unbounded(self) -> None:
        check_deadline(None)  # must not raise


class TestBudgetExceededKeepsNestedLayout:
    """`engine._PK_TIME_BUDGET_S` monkeypatched to 0.0 forces an immediate
    bail on the very first crossing stem -- the engine keeps the nested layout
    and flags the crossings (never hangs, never a silent overlap, never the
    slow circle fallback).
    """

    def test_layout_pseudoknot_flags_crossings_when_budget_already_past(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # A spent budget no longer raises (which discarded the whole nested
        # layout for the circle): the engine keeps the nested layout and leaves
        # the crossings UNPLACED -> a valid, flagged pseudoknot result.
        import rna_draw.layout.pseudoknot.engine as engine_module

        monkeypatch.setattr(engine_module, "_PK_TIME_BUDGET_S", 0.0)
        result = layout_pseudoknot(H_TYPE, OverlapParams())
        assert result.engine_name == "pseudoknot"
        assert result.flagged is True
        assert len(result.x) == len(H_TYPE)

    def test_layout_guaranteed_keeps_the_nested_layout_when_budget_past(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # Never-silent holds AND the result is the fast nested pseudoknot
        # layout (flagged), not the far-slower-to-render circle fallback: a
        # spent budget flags the crossings rather than discarding everything.
        import rna_draw.layout.pseudoknot.engine as engine_module

        monkeypatch.setattr(engine_module, "_PK_TIME_BUDGET_S", 0.0)
        result = layout_guaranteed(H_TYPE, params=OverlapParams())

        assert result.engine_name == "pseudoknot"
        assert result.flagged is True
        assert len(result.x) == len(H_TYPE)


class TestLargePseudoknotNeverHangs:
    """The end-to-end regression: a large nested pseudoknot that used to
    take tens of seconds (840 nt) or explode the candidate search (420 nt)
    must now complete in bounded wall-clock time via `layout_guaranteed`,
    falling back to a non-pseudoknot engine rather than hanging.
    """

    @pytest.mark.parametrize("secstruct", [LARGE_PK_420NT, LARGE_PK_840NT], ids=["420nt", "840nt"])
    def test_completes_within_budget(self, secstruct: str) -> None:
        start = time.monotonic()
        result = layout_guaranteed(secstruct, params=OverlapParams())
        elapsed = time.monotonic() - start

        assert elapsed < LARGE_STRUCTURE_BUDGET_S, (
            f"pseudoknot layout took {elapsed:.1f}s (budget {LARGE_STRUCTURE_BUDGET_S}s)"
        )
        assert len(result.x) == len(result.y) == len(secstruct)
        assert result.flagged is True

    def test_large_pk_keeps_the_nested_pseudoknot_layout_not_the_circle(self) -> None:
        # Above CHEAP_ROUTING_ABOVE_NT the expensive search is skipped, so a big
        # pseudoknot keeps the fast nested "pseudoknot" layout (flagged) instead
        # of being discarded for the slow-to-render circle "fallback". This is
        # the fix for large bpRNA rRNA loads "taking forever" to draw.
        result = layout_guaranteed(LARGE_PK_840NT, params=OverlapParams())
        assert result.engine_name == "pseudoknot"  # NOT "fallback" (the circle)
        assert result.flagged is True


class TestSmallPseudoknotUnaffected:
    """The budget must not regress the common case: a small pseudoknot
    still resolves via the real `"pseudoknot"` engine, fast.
    """

    def test_small_pk_still_uses_pseudoknot_engine(self) -> None:
        start = time.monotonic()
        result = layout_guaranteed(H_TYPE, params=OverlapParams())
        elapsed = time.monotonic() - start

        assert result.engine_name == "pseudoknot"
        assert elapsed < 1.0


def test_module_exports_layout_pseudoknot() -> None:
    # Sanity: the package's public entry point is unchanged by the budget.
    assert pseudoknot_pkg.layout_pseudoknot is layout_pseudoknot
