"""Headless tests for the 5 Stylize followups found by using the real app.

All run under ``QT_QPA_PLATFORM=offscreen``.

1. Sphere-size slider is capped at 100% (touching) -- covered in
   `test_editor_sliders.py` (`test_sphere_pct_slider_is_capped_at_100`).
2. The highlight/selection region hugs the DRAWN extent (a scaled sphere or a
   measured glyph) plus a visible margin, not a fraction of the LAYOUT
   `node_r` -- so it stays visible at every sphere size.
3. The letters-mode connector end-gap ("Bond gap") is an explicit control,
   decoupled from letter size (the glyph is only a minimum-clearance floor).
4. Backbone + base-pair rungs each have their own line-STYLE control
   (solid/dash/dot), separate from width and from item 3's length control.
5. Named, built-in style presets (Default/Publication/Presentation/RFview/Classic).
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.highlight import HIGHLIGHT_MARGIN_FRAC, region_path  # noqa: E402
from rna_draw.gui.desktop.scene_view import RnaScene  # noqa: E402
from rna_draw.gui.desktop.style_panel import StylePanel  # noqa: E402
from rna_draw.gui.desktop.style_presets import (  # noqa: E402
    NAMED_PRESETS,
    named_preset,
    preset_labels,
)
from rna_draw.gui.model import DEFAULT_VIEW, DEMO_SEQ, DEMO_SS, EditorModel  # noqa: E402
from rna_draw.style import default_preset  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


def _line_items(scene: RnaScene) -> list[QtWidgets.QGraphicsLineItem]:
    return [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]


def _path_items(scene: RnaScene) -> list[QtWidgets.QGraphicsPathItem]:
    return [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]


def _two_nt_letters_scene(
    letter_scale: float = 1.0,
    bond_gap_scale: float = 1.0,
    backbone_style: str = "solid",
    dist: float = 100.0,
) -> dict:
    """A minimal 2-nt, PAIR-FREE letters-mode scene: every drawn line is the
    backbone, so the gap/style controls can be checked with no ambiguity."""
    return {
        "node_r": 10.0,
        "nucleotides": [
            {"id": 0, "x": 0.0, "y": 0.0, "label": "G", "fill": "#888888"},
            {"id": 1, "x": dist, "y": 0.0, "label": "G", "fill": "#888888"},
        ],
        "pairs": [],
        "style": {
            "render_style": "letters",
            "letter_scale": letter_scale,
            "bond_gap_scale": bond_gap_scale,
            "backbone_style": backbone_style,
            "backbone_color": "#000000",
            "backbone_width": 2.0,
        },
    }


def _two_nt_spheres_scene(backbone_style: str = "solid") -> dict:
    """A minimal 2-nt, PAIR-FREE spheres-mode scene for the backbone style."""
    return {
        "node_r": 10.0,
        "nucleotides": [
            {"id": 0, "x": 0.0, "y": 0.0, "label": "G", "fill": "#888888"},
            {"id": 1, "x": 100.0, "y": 0.0, "label": "G", "fill": "#888888"},
        ],
        "pairs": [],
        "style": {"render_style": "spheres", "backbone_style": backbone_style},
    }


def _one_pair_scene(
    render_style: str, kind: str, pair_line_style: str, pair_gap_scale: float = 1.0
) -> dict:
    """A single "large"-symbol pair (``kind`` == "nested" or "crossing")."""
    return {
        "node_r": 10.0,
        "nucleotides": [
            {"id": 0, "x": 0.0, "y": 0.0, "label": "G", "fill": "#888888"},
            {"id": 1, "x": 60.0, "y": 0.0, "label": "C", "fill": "#888888"},
        ],
        "pairs": [{"i": 0, "j": 1, "kind": kind, "bond": "gc", "symbol": "large"}],
        "style": {
            "render_style": render_style,
            "pair_line_style": pair_line_style,
            "letter_scale": 1.0,
            "pair_gap_scale": pair_gap_scale,
        },
    }


# -- (2) highlight/selection region hugs the DRAWN extent, not layout node_r --


def test_region_path_scales_with_extent_not_a_fixed_layout_fraction():
    """`region_path`'s radius is `extent_radius + margin(node_r)` -- so a
    bigger DRAWN extent (a bigger sphere) genuinely grows the region, rather
    than the old fraction-of-node_r formula that ignored the drawn size."""
    centers = {0: QtCore.QPointF(0.0, 0.0)}
    node_r = 10.0
    margin = max(node_r * HIGHLIGHT_MARGIN_FRAC, 3.0)

    small = region_path(centers, [0], 5.0, node_r)
    big = region_path(centers, [0], 20.0, node_r)

    small_r = small.boundingRect().width() / 2.0
    big_r = big.boundingRect().width() / 2.0
    assert small_r == pytest.approx(5.0 + margin, abs=0.75)
    assert big_r == pytest.approx(20.0 + margin, abs=0.75)
    assert big_r > small_r  # the region tracks the DRAWN extent


@pytest.mark.parametrize("sphere_pct", [20, 60, 100])
def test_highlight_region_is_visibly_bigger_than_the_drawn_sphere(sphere_pct):
    """At EVERY sphere size (not just far below 100%), the highlight region
    must extend visibly beyond the drawn sphere -- the item-2 bug was a
    ~1.2px sliver at 100% and a burst-through above 112%."""
    model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    preset = default_preset()
    preset.extra["view"] = {**DEFAULT_VIEW, "sphere_pct": sphere_pct}
    model.set_style(preset)
    data = model.scene()
    data["highlights"] = [{"indices": [2, 3, 4], "color": "#7cc576"}]

    scene = RnaScene()
    scene.build(data, selection=None)
    region = next(
        it
        for it in _path_items(scene)
        if it.brush().style() != QtCore.Qt.BrushStyle.NoBrush and it.zValue() < 0
    )
    node_r = data["node_r"]
    draw_r = node_r * (sphere_pct / 100.0)
    region_half = region.path().boundingRect().width() / 2.0
    # A genuinely visible band: comfortably bigger than the drawn sphere disk.
    assert region_half > draw_r + 1.0


# -- (3) letters-mode bond gap is explicit, decoupled from letter size -------


def test_bond_gap_is_independent_of_letter_size():
    """The SAME `bond_gap_pct` must draw the SAME backbone length regardless
    of letter size (min 40% vs max 100%) -- the letter-size coupling was
    exactly item 3's bug."""
    small_letters = RnaScene()
    small_letters.build(_two_nt_letters_scene(letter_scale=0.4), selection=None)
    big_letters = RnaScene()
    big_letters.build(_two_nt_letters_scene(letter_scale=1.0), selection=None)

    def _backbone_len(scene: RnaScene) -> float:
        lines = _line_items(scene)
        assert lines  # sanity: a backbone segment was actually drawn
        return max(line.line().length() for line in lines)

    assert _backbone_len(small_letters) == pytest.approx(_backbone_len(big_letters), abs=0.5)


def test_bond_gap_pct_changes_the_drawn_length():
    """Raising `bond_gap_pct` (more clearance at each end) shortens the drawn
    backbone segment -- proof the new control actually drives the length."""
    tight = RnaScene()
    tight.build(_two_nt_letters_scene(bond_gap_scale=0.5), selection=None)
    loose = RnaScene()
    loose.build(_two_nt_letters_scene(bond_gap_scale=2.0), selection=None)

    tight_len = max(line.line().length() for line in _line_items(tight))
    loose_len = max(line.line().length() for line in _line_items(loose))
    assert loose_len < tight_len


def test_bond_gap_floors_at_the_glyph_so_it_never_covers_a_letter():
    """Even at `bond_gap_pct == 0`, the connector must still stop clear of
    the glyph -- the glyph is a MINIMUM clearance, never overridden down to
    zero (the "letters never sit on a bond" invariant)."""
    scene = RnaScene()
    scene.build(_two_nt_letters_scene(bond_gap_scale=0.0), selection=None)
    lines = _line_items(scene)
    assert lines
    assert max(line.line().length() for line in lines) < 100.0 - 2 * 1.0


def test_pair_gap_scale_changes_the_letters_mode_rung_length_independent_of_bond_gap():
    """Item 3: `pair_gap_scale` drives the LETTERS-mode rung length on its
    own -- the backbone gap (`bond_gap_scale`, exercised separately above) is
    untouched by it, proving the two are genuinely decoupled."""
    tight = RnaScene()
    tight.build(_one_pair_scene("letters", "nested", "solid", pair_gap_scale=0.3), selection=None)
    loose = RnaScene()
    loose.build(_one_pair_scene("letters", "nested", "solid", pair_gap_scale=2.0), selection=None)

    def _rung_len(scene: RnaScene) -> float:
        rung_lines = [it for it in _line_items(scene) if it.zValue() == -5]
        assert rung_lines
        return max(line.line().length() for line in rung_lines)

    assert _rung_len(loose) < _rung_len(tight)


def test_typed_pair_symbol_survives_at_style3s_big_letters_and_tight_spacing():
    """Style 3 follow-up defect 2: a typed (``=``) pair symbol must render
    with a REAL, visible length on a tight, helix-like spacing (the DEMO
    layout's actual ~28-unit paired-residue distance) at Style 3's big
    letters (`letter_pct` 155 -> `letter_scale` 1.55) -- the old flat-pixel
    gap-cap reserved so much end-gap per glyph at this size/spacing that the
    rung shrank to a ~1.5px sliver, which read as no symbol at all."""
    dist = 28.0
    scene_dict = {
        "node_r": 10.0,
        "nucleotides": [
            {"id": 0, "x": 0.0, "y": 0.0, "label": "G", "fill": "#888888"},
            {"id": 1, "x": dist, "y": 0.0, "label": "C", "fill": "#888888"},
        ],
        "pairs": [{"i": 0, "j": 1, "kind": "nested", "bond": "gc", "symbol": "gc_cis_wc"}],
        "style": {"render_style": "letters", "letter_scale": 1.55, "pair_style": "classic"},
    }
    scene = RnaScene()
    scene.build(scene_dict, selection=None)
    rung_lines = [it for it in _line_items(scene) if it.zValue() == -5]
    assert rung_lines  # the "=" symbol's 2 parallel lines were drawn at all
    length = max(line.line().length() for line in rung_lines)
    # A genuinely visible symbol -- far past the old ~1.5px stub, and at
    # least the guaranteed minimum-visible fraction of the raw distance.
    assert length > 10.0
    assert length >= 0.45 * dist - 0.5


# -- (4) backbone / base-pair line-STYLE controls, separate from width/gap ---


def test_backbone_line_style_in_spheres_mode():
    scene = RnaScene()
    scene.build(_two_nt_spheres_scene(backbone_style="dash"), selection=None)
    backbone = next(it for it in _path_items(scene) if it.zValue() == -10)
    assert backbone.pen().style() == QtCore.Qt.PenStyle.DashLine


def test_backbone_line_style_in_letters_mode():
    scene = RnaScene()
    scene.build(_two_nt_letters_scene(backbone_style="dot"), selection=None)
    lines = _line_items(scene)
    assert lines
    assert all(line.pen().style() == QtCore.Qt.PenStyle.DotLine for line in lines)


def test_nested_pair_line_style_is_applied_in_spheres_mode():
    """The ``large`` symbol rung (a plain full-length line) also honors the
    line-style control."""
    scene = RnaScene()
    scene.build(_one_pair_scene("spheres", "nested", "dot"), selection=None)
    rung_lines = [it for it in _line_items(scene) if it.zValue() == -5]
    assert rung_lines
    assert all(line.pen().style() == QtCore.Qt.PenStyle.DotLine for line in rung_lines)


def test_nested_pair_line_style_is_applied_in_letters_mode():
    scene = RnaScene()
    scene.build(_one_pair_scene("letters", "nested", "dash"), selection=None)
    rung_lines = [it for it in _line_items(scene) if it.zValue() == -5]
    assert rung_lines
    assert all(line.pen().style() == QtCore.Qt.PenStyle.DashLine for line in rung_lines)


@pytest.mark.parametrize("render_style", ["spheres", "letters"])
def test_crossing_pair_rung_ignores_pair_line_style(render_style):
    """A pseudoknot (crossing) rung stays SOLID regardless of the nested-pair
    line-style control -- its own presentation lives under "Pseudoknots"."""
    scene = RnaScene()
    scene.build(_one_pair_scene(render_style, "crossing", "dot"), selection=None)
    rung_lines = [it for it in _line_items(scene) if it.zValue() == -5]
    assert rung_lines
    assert all(line.pen().style() == QtCore.Qt.PenStyle.SolidLine for line in rung_lines)


# -- (5) named, built-in style presets: the four one-click styles -----------


def test_named_presets_are_the_four_specified_and_distinct():
    assert preset_labels() == ["Style 1", "Style 2", "Style 3", "Style 4"]
    views = [p.build().extra["view"] for p in NAMED_PRESETS]
    # every preset's whole view band must be genuinely distinct
    signatures = {tuple(sorted(v.items())) for v in views}
    assert len(signatures) == len(views)


def test_style1_is_touching_spheres_with_a_thick_line_pair_and_no_scheme():
    """Style 1 (original): near-touching circles, letters, `pair_style`
    ``"line"`` (a single thick rung), `render_type` left at ``"none"`` so
    "Color by" persists across picking it (per the user's explicit call)."""
    preset = named_preset("Style 1").build()
    view = preset.extra["view"]
    assert view["render_style"] == "spheres"
    assert view["show_spheres"] is True
    assert view["sphere_pct"] == 96
    assert preset.layout_defaults.render_in_letters is True
    assert view["show_backbone"] is True
    assert view["pair_style"] == "line"
    assert view["pair_pct"] > 100  # thick
    assert view["render_type"] == "none"


def test_style2_is_gapped_spheres_with_typed_symbols_and_no_scheme():
    """Style 2 (rfview): smaller spheres (a visible gap -> backbone shows),
    typed ``classic`` (=/-/o) symbols with a longer bond (a small pair gap)."""
    preset = named_preset("Style 2").build()
    view = preset.extra["view"]
    assert view["render_style"] == "spheres"
    assert view["sphere_pct"] < 100
    assert view["show_backbone"] is True
    assert view["pair_style"] == "classic"
    assert view["pair_gap_pct"] < 100  # a smaller gap -> a LONGER visible bond
    assert view["render_type"] == "none"


def test_style3_is_big_letters_no_backbone_colored_by_res_type():
    """Style 3 (letters, no backbone): no circles/backbone, BIG bold letters
    -- the color is IN the letters (`res_type`), per the user's explicit call."""
    entry = named_preset("Style 3")
    preset = entry.build()
    view = preset.extra["view"]
    assert view["render_style"] == "letters"
    assert view["show_spheres"] is False
    assert view["show_backbone"] is False
    assert preset.layout_defaults.render_in_letters is True
    assert view["letter_pct"] > 100  # big
    assert view["letter_bold"] is True
    assert view["pair_style"] == "classic"
    assert view["render_type"] == "res_type"


def test_style4_is_a_colored_backbone_with_pair_lines_behind_it():
    """Style 4 (backbone + pair lines): no spheres/letters, a THICK backbone
    colored by `res_type`, `pair_style` ``"line"`` (drawn behind it, see
    `scene_view`'s ``colored_backbone`` z-order)."""
    entry = named_preset("Style 4")
    preset = entry.build()
    view = preset.extra["view"]
    assert view["show_spheres"] is False
    assert preset.layout_defaults.render_in_letters is False
    assert view["show_backbone"] is True
    assert view["backbone_pct"] > 100  # thick
    assert view["pair_style"] == "line"
    assert view["render_type"] == "res_type"


def test_named_preset_lookup_is_none_for_unknown_label():
    assert named_preset("Not A Real Preset") is None


def test_style_panel_applies_a_named_preset():
    panel = StylePanel()
    panel._apply_named_preset("Style 3")
    assert panel.render_style() == "letters"
    assert panel._numbers_cb.isChecked() is True

    panel._apply_named_preset("Style 1")
    assert panel.render_style() == "spheres"
    assert panel._numbers_cb.isChecked() is True


def test_style_panel_ignores_an_unknown_preset_label():
    panel = StylePanel()
    before = panel.render_style()
    panel._apply_named_preset("Not A Real Preset")
    assert panel.render_style() == before
