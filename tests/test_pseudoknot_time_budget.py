"""Never-hang guard for the pseudoknot layout engine: `layout_pseudoknot`'s
Phase 3 crossing placement (`placement.place_crossings`) has a candidate
search whose cost is combinatorial in structure size (a quadruple-nested
candidate loop in `routing.find_offset_staple_route` times a linear
per-candidate overlap scan). A large nested pseudoknot used to blow this up
from ~10ms to tens of seconds (an 840 nt structure effectively hung). A
wall-clock budget (`engine._PK_TIME_BUDGET_S`, threaded down as `deadline`
through `place_crossings` -> `_place_one_stem` -> `_route_stem` ->
`_route_pair` -> `routing.find_staple_route`/`find_offset_staple_route`,
checked via `routing.check_deadline`) now bails to `EngineError` once
exceeded, so `pipeline.layout_guaranteed` falls through to the
guaranteed-terminating `SafeFallbackEngine` instead of hanging.

These tests pin: (1) the deadline guard fires and raises `EngineError` once
past; (2) `layout_guaranteed` on the same input falls back cleanly rather
than raising or hanging; (3) a large nested pseudoknot completes end-to-end
in bounded wall-clock time; (4) a small pseudoknot is unaffected -- it still
lays out via the real `"pseudoknot"` engine, fast.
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


class TestBudgetExceededBailsToEngineError:
    """`engine._PK_TIME_BUDGET_S` monkeypatched to 0.0 forces an immediate
    bail on the very first crossing stem -- `layout_pseudoknot` must raise
    `EngineError` (never hang, never silently return a partial layout).
    """

    def test_layout_pseudoknot_raises_when_budget_already_past(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        import rna_draw.layout.pseudoknot.engine as engine_module

        monkeypatch.setattr(engine_module, "_PK_TIME_BUDGET_S", 0.0)
        with pytest.raises(EngineError):
            layout_pseudoknot(H_TYPE, OverlapParams())

    def test_layout_guaranteed_falls_back_instead_of_raising(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        # The never-silent contract holds even when the pseudoknot tier
        # bails immediately: the pipeline's own `EngineError` catch
        # (`pipeline._try_pseudoknot`) falls through to the circle
        # `SafeFallbackEngine`, so the caller never sees an exception.
        import rna_draw.layout.pseudoknot.engine as engine_module

        monkeypatch.setattr(engine_module, "_PK_TIME_BUDGET_S", 0.0)
        result = layout_guaranteed(H_TYPE, params=OverlapParams())

        assert result.engine_name != "pseudoknot"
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
