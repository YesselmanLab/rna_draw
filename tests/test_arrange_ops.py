"""Tests for the ARRANGE Stage-1 model ops: flip / nudge / reset / orient.

All editing LOGIC is exercised through `EditorModel` (pure, no Qt) -- see
`test_desktop_mvp.py`'s header for why. The never-silent contract is the
centerpiece: `test_flip_interior_helix_is_reported_flagged_never_silently_clean`
is the "honest verdict" case the plan requires -- a flip that DOES create an
overlap must say so, never be silently reported clean.
"""

from __future__ import annotations

import math

import pytest

import rna_draw.gui.model.io
from rna_draw.gui.model import DEMO_SS, EditorModel, Result
from rna_draw.gui.model.geometry import principal_angle
from rna_draw.layout import LayoutResult

_SS = DEMO_SS  # a three-way junction; helix [8,17] is interior, [0,40] terminal
_TERMINAL_SS = "((((....))))........"  # a single terminal helix + a tail


# -- baseline retention -------------------------------------------------------


def test_from_ss_sets_a_baseline_equal_to_the_initial_coords():
    model = EditorModel.from_ss(_SS)
    assert model._base_x == model._x
    assert model._base_y == model._y


def test_rotate_does_not_change_the_baseline():
    model = EditorModel.from_ss(_SS)
    base_before = (list(model._base_x), list(model._base_y))
    model.select_at(8, "helix")
    model.rotate_selection(0.2)
    assert (model._base_x, model._base_y) == base_before


def test_undo_redo_round_trips_the_baseline():
    # `_capture_state`/`_restore_state` must carry `base_x`/`base_y` -- if
    # either forgot the field, `undo()`/`redo()` below would KeyError.
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    pre_edit_base = (list(model._base_x), list(model._base_y))
    model.push_undo()
    model.rotate_selection(0.3)
    assert model.undo() is True
    assert (model._base_x, model._base_y) == pre_edit_base
    assert model.redo() is True
    assert (model._base_x, model._base_y) == pre_edit_base


def test_relayout_rebaselines():
    model = EditorModel.from_ss(_SS)
    model.relayout()
    assert model._base_x == model._x
    assert model._base_y == model._y


def test_adopt_source_only_document_sets_a_baseline():
    """The "no stored layout" branch of `_adopt_document` re-baselines too."""
    from rna_draw.document import Document
    from rna_draw.document_schema import SourceBand, StructureIntent

    doc = Document(source=SourceBand(structure=StructureIntent(ss=_SS, seq="")))
    assert doc.derived.layout is None  # a source-only document
    model = EditorModel.from_document(doc)
    assert model._base_x == model._x
    assert model._base_y == model._y
    assert model._base_x  # non-empty: a real layout was run


# -- nudge --------------------------------------------------------------------


def test_nudge_moves_only_selected_indices():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    before_x, before_y = list(model._x), list(model._y)
    step = model.nudge_step()
    result = model.nudge_selection(0.0, step)
    assert isinstance(result, Result)
    for i in model.sel_indices:
        assert model._x[i] == pytest.approx(before_x[i])
        assert model._y[i] == pytest.approx(before_y[i] + step)
    for i in range(len(before_x)):
        if i not in model.sel_indices:
            assert model._x[i] == before_x[i]
            assert model._y[i] == before_y[i]


def test_nudge_onto_a_neighbour_is_flagged():
    model = EditorModel.from_ss(_SS)
    model.select_at(0, "residue")
    # A single nucleotide slammed a long way onto its neighbour's disk.
    result = model.nudge_selection(model._x[1] - model._x[0], model._y[1] - model._y[0])
    assert result.flagged is True
    assert result.overlaps
    assert model.flagged is True


def test_nudge_without_selection_is_noop():
    model = EditorModel.from_ss(_SS)
    before = list(model._x)
    result = model.nudge_selection(5.0, 5.0)
    assert model._x == before
    assert result.flagged is False


def test_nudge_step_scales_with_node_r():
    model = EditorModel.from_ss(_SS)
    assert model.nudge_step() == pytest.approx(model._node_r * 0.25)


# -- reset ----------------------------------------------------------------


def test_reset_restores_the_baseline_pose():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    model.rotate_selection(0.3)
    assert model.can_reset() is True
    model.reset_selection()
    for i in model.sel_indices:
        assert model._x[i] == pytest.approx(model._base_x[i], abs=1e-9)
        assert model._y[i] == pytest.approx(model._base_y[i], abs=1e-9)


def test_reset_touches_only_the_selection():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    model.rotate_selection(0.3)
    outside_before = [
        (model._x[i], model._y[i]) for i in range(len(model._x)) if i not in model.sel_indices
    ]
    model.reset_selection()
    outside_after = [
        (model._x[i], model._y[i]) for i in range(len(model._x)) if i not in model.sel_indices
    ]
    assert outside_before == outside_after


def test_reset_is_a_noop_without_a_baseline():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    model._base_x, model._base_y = [], []  # simulate no baseline
    assert model.can_reset() is False
    before = list(model._x)
    result = model.reset_selection()
    assert model._x == before
    assert result.flagged is False


def test_reset_is_a_noop_without_a_selection():
    model = EditorModel.from_ss(_SS)
    assert model.can_reset() is False
    before = list(model._x)
    model.reset_selection()
    assert model._x == before


# -- flip -----------------------------------------------------------------


def test_flip_drawing_is_an_isometry():
    model = EditorModel.from_ss(_SS)
    n = len(model._x)
    before = [(model._x[i], model._y[i]) for i in range(n)]
    result = model.flip_drawing()
    assert result.flagged is False
    for i in range(n):
        for j in range(i + 1, n):
            d0 = math.hypot(before[i][0] - before[j][0], before[i][1] - before[j][1])
            d1 = math.hypot(model._x[i] - model._x[j], model._y[i] - model._y[j])
            assert d0 == pytest.approx(d1, abs=1e-6)


def test_flip_terminal_helix_is_clean():
    model = EditorModel.from_ss(_TERMINAL_SS)
    model.select_at(0, "helix")
    assert model.can_flip() is True
    result = model.flip_selection()
    assert result.flagged is False
    assert result.overlaps == []


def test_flip_interior_helix_is_reported_flagged_never_silently_clean():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    assert model.can_flip() is False  # honest advisory: NOT offered clean
    result = model.flip_selection()  # still callable -- the never-silent case
    assert result.flagged is True
    assert len(result.overlaps) >= 4
    assert model.flagged is True  # the model itself is never silently clean


def test_can_flip_false_for_an_interior_helix():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "helix")
    assert model.can_flip() is False


def test_can_flip_false_without_a_helix_selection():
    model = EditorModel.from_ss(_SS)
    model.select_at(8, "residue")
    assert model.can_flip() is False


def test_can_flip_true_for_the_whole_drawing_terminal_helix():
    model = EditorModel.from_ss(_SS)
    model.select_at(0, "helix")  # the outer helix touches index 0
    assert model.can_flip() is True


def test_flip_selection_without_a_selection_is_noop():
    model = EditorModel.from_ss(_SS)
    before = list(model._x)
    result = model.flip_selection()
    assert model._x == before
    assert result.flagged is False


def test_flip_selection_degenerate_axis_is_a_noop():
    # Rig the pivot to exactly the slice midpoint -- a degenerate mirror axis.
    model = EditorModel.from_ss(_SS)
    model.select_at(0, "helix")
    mx = (model._x[model._sel_start] + model._x[model._sel_end]) / 2.0
    my = (model._y[model._sel_start] + model._y[model._sel_end]) / 2.0
    model._pivot = (mx, my)
    before = list(model._x)
    result = model.flip_selection()
    assert model._x == before
    assert result.flagged is False


def test_flip_drawing_on_an_empty_model_is_a_noop():
    model = EditorModel()
    result = model.flip_drawing()
    assert model._x == []
    assert result.flagged is False


# -- orient_layout ----------------------------------------------------------


def test_orient_horizontal_targets_zero_angle():
    model = EditorModel.from_ss(_SS)
    result = model.orient_layout("horizontal")
    assert result.flagged is False
    angle = principal_angle(model._x, model._y)
    assert angle is not None
    assert math.isclose(angle, 0.0, abs_tol=1e-5) or math.isclose(angle, math.pi, abs_tol=1e-5)


def test_orient_vertical_targets_half_pi():
    model = EditorModel.from_ss(_SS)
    model.orient_layout("vertical")
    angle = principal_angle(model._x, model._y)
    assert angle is not None
    assert math.isclose(angle, math.pi / 2.0, abs_tol=1e-5)


def test_orient_radial_returns_to_the_baseline_angle():
    model = EditorModel.from_ss(_SS)
    baseline_angle = principal_angle(model._base_x, model._base_y)
    model.orient_layout("horizontal")
    model.orient_layout("radial")
    angle = principal_angle(model._x, model._y)
    assert angle is not None and baseline_angle is not None
    # a principal axis is defined mod pi (no inherent direction)
    diff = abs(angle - baseline_angle) % math.pi
    assert min(diff, math.pi - diff) < 1e-5


def test_orient_radial_without_a_baseline_is_a_noop():
    model = EditorModel.from_ss(_SS)
    model._base_x, model._base_y = [], []  # simulate no baseline
    before = list(model._x), list(model._y)
    result = model.orient_layout("radial")
    assert (model._x, model._y) == before
    assert result.flagged is False


def test_orient_is_an_isometry_and_overlap_neutral():
    model = EditorModel.from_ss(_SS)
    n = len(model._x)
    before = [(model._x[i], model._y[i]) for i in range(n)]
    flagged_before = model.flagged
    model.orient_layout("vertical")
    flagged_after = model.orient_layout("horizontal")  # a second rotation, back near start
    for i in range(n):
        for j in range(i + 1, n):
            d0 = math.hypot(before[i][0] - before[j][0], before[i][1] - before[j][1])
            d1 = math.hypot(model._x[i] - model._x[j], model._y[i] - model._y[j])
            assert d0 == pytest.approx(d1, abs=1e-6)
    assert flagged_after.flagged == flagged_before


def test_orient_noop_on_isotropic_cloud():
    # A perfectly regular ring of unpaired nucleotides: isotropic, no axis.
    ss = "." * 24
    model = EditorModel.from_ss(ss)
    before = list(model._x), list(model._y)
    result = model.orient_layout("horizontal")
    assert (model._x, model._y) == before
    assert result.flagged is False


def test_orient_unknown_template_raises():
    model = EditorModel.from_ss(_SS)
    with pytest.raises(ValueError):
        model.orient_layout("diagonal")


# -- scale_spacing ------------------------------------------------------------


def test_scale_spacing_scales_every_pairwise_distance():
    model = EditorModel.from_ss(_SS)
    n = len(model._x)
    before = [(model._x[i], model._y[i]) for i in range(n)]
    result = model.scale_spacing(1.5)
    assert result.flagged is False
    for i in range(n):
        for j in range(i + 1, n):
            d0 = math.hypot(before[i][0] - before[j][0], before[i][1] - before[j][1])
            d1 = math.hypot(model._x[i] - model._x[j], model._y[i] - model._y[j])
            assert d1 == pytest.approx(d0 * 1.5, rel=1e-6)


def test_scale_spacing_leaves_the_centroid_fixed():
    model = EditorModel.from_ss(_SS)
    cx_before, cy_before = model._centroid()
    model.scale_spacing(1.5)
    cx_after, cy_after = model._centroid()
    assert cx_after == pytest.approx(cx_before, abs=1e-6)
    assert cy_after == pytest.approx(cy_before, abs=1e-6)


def test_scale_spacing_up_keeps_a_clean_layout_clean():
    model = EditorModel.from_ss(_SS)
    assert model.flagged is False
    result = model.scale_spacing(1.5)
    assert result.flagged is False
    assert model.flagged is False


def test_scale_spacing_down_far_enough_is_flagged_never_silently_clean():
    model = EditorModel.from_ss(_SS)
    result = model.scale_spacing(0.1)  # node_r is fixed -- this jams every disk
    assert result.flagged is True
    assert result.overlaps
    assert model.scene()["flagged"] is True  # never presented as silently clean


def test_scale_spacing_nonpositive_factor_is_a_noop():
    model = EditorModel.from_ss(_SS)
    before = list(model._x), list(model._y)
    result = model.scale_spacing(0.0)
    assert (model._x, model._y) == before
    assert result.flagged is False
    result = model.scale_spacing(-2.0)
    assert (model._x, model._y) == before
    assert result.flagged is False


def test_scale_spacing_on_an_empty_model_is_a_noop():
    model = EditorModel()
    result = model.scale_spacing(1.5)
    assert model._x == []
    assert result.flagged is False


def test_scale_spacing_then_undo_restores_the_original_coords():
    model = EditorModel.from_ss(_SS)
    before = list(model._x), list(model._y)
    model.push_undo()
    model.scale_spacing(1.5)
    assert (model._x, model._y) != before
    assert model.undo() is True
    assert model._x == pytest.approx(before[0])
    assert model._y == pytest.approx(before[1])


# -- compact_layout -----------------------------------------------------------

_WIDE_SS = "((((....))))" * 20  # a 20-domain hairpin chain: a wide strip


def test_compact_layout_moves_coordinates_on_a_wide_structure():
    model = EditorModel.from_ss(_WIDE_SS)
    before = list(model._x), list(model._y)
    result = model.compact_layout()
    assert isinstance(result, Result)
    assert (model._x, model._y) != before


def test_compact_layout_stays_clean_on_the_clean_wide_synthetic():
    model = EditorModel.from_ss(_WIDE_SS)
    assert model.flagged is False
    result = model.compact_layout()
    assert result.flagged is False
    assert model.flagged is False


def test_compact_layout_flags_overlaps_when_the_layout_has_them(monkeypatch):
    # Never-silent contract: an arc layout that DOES overlap must be
    # reported flagged, never silently accepted -- rig the layout entry
    # `compact_layout` re-runs to collapse every nucleotide onto a single
    # point (certainly overlapping) while claiming an unflagged result.
    model = EditorModel.from_ss(_WIDE_SS)
    real = rna_draw.gui.model.io.layout_guaranteed

    def _collapse_onto_a_point(ss: str, **options: object) -> LayoutResult:
        result = real(ss, **options)
        result.x = [0.0] * len(result.x)
        result.y = [0.0] * len(result.y)
        result.flagged = False
        return result

    monkeypatch.setattr("rna_draw.gui.model.io.layout_guaranteed", _collapse_onto_a_point)
    result = model.compact_layout()
    assert result.flagged is True
    assert result.overlaps
    assert model.scene()["flagged"] is True  # never presented as silently clean


def test_compact_layout_relayouts_with_an_arc_exterior(monkeypatch):
    model = EditorModel.from_ss(_WIDE_SS)
    real = rna_draw.gui.model.io.layout_guaranteed
    seen: list[dict] = []

    def _record(ss: str, **options: object) -> LayoutResult:
        seen.append(options)
        return real(ss, **options)

    monkeypatch.setattr("rna_draw.gui.model.io.layout_guaranteed", _record)
    model.compact_layout()
    assert [options["exterior"] for options in seen] == ["arc"]


def test_compact_layout_is_a_noop_below_the_domain_floor():
    # A single 60nt top-level domain: past the length floor but below
    # `_COMPACT_MIN_DOMAINS` -- nothing to fan apart.
    ss = "(" * 28 + "." * 4 + ")" * 28
    model = EditorModel.from_ss(ss)
    before = list(model._x), list(model._y)
    result = model.compact_layout()
    assert (model._x, model._y) == before
    assert result.flagged is False


def test_compact_layout_is_a_noop_below_the_length_floor():
    # Two tiny domains, well under `_COMPACT_MIN_NT` nucleotides.
    model = EditorModel.from_ss("((((....))))" * 2)
    before = list(model._x), list(model._y)
    result = model.compact_layout()
    assert (model._x, model._y) == before
    assert result.flagged is False


def test_compact_layout_then_undo_restores_the_original_coords():
    model = EditorModel.from_ss(_WIDE_SS)
    before = list(model._x), list(model._y)
    model.push_undo()
    model.compact_layout()
    assert (model._x, model._y) != before
    assert model.undo() is True
    assert model._x == pytest.approx(before[0])
    assert model._y == pytest.approx(before[1])
