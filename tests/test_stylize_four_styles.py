"""Headless tests for the Stylize four-styles redesign, pass 1 (rendering).

Covers the 4 genuinely new rendering capabilities behind the four one-click
style presets (see `.claude/mockups/stylize_styles.html` and
`style_presets.NAMED_PRESETS`):

1. `pair_style == "line"` -- a single (gapped) rung per pair, no ladder.
2. The per-residue COLORED backbone (Style 4's only new drawing path).
3. `letter_font` / `letter_bold` reaching the drawn text in BOTH letter paths.
4. `number_start` renumbering a domain/slice of a larger RNA correctly.

The preset dicts themselves are covered in `test_stylize_followups.py`
(named-preset section); this file is about the RENDERING they build on.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.scene_view import _NT_INDEX_KEY, RnaScene  # noqa: E402
from rna_draw.gui.model import DEMO_SS, EditorModel  # noqa: E402
from rna_draw.style import default_preset  # noqa: E402

# A hairpin whose four pairs are, from outside in, GC / AU / GU / non-canonical
# (mirrors `test_render_style.py`'s `_BOND_SS`/`_BOND_SEQ`).
_BOND_SS = "((((....))))"
_BOND_SEQ = "GAGGAAAAAUUC"


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


def _line_items(scene: RnaScene) -> list[QtWidgets.QGraphicsLineItem]:
    return [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsLineItem)]


def _text_items(scene: RnaScene) -> list[QtWidgets.QGraphicsSimpleTextItem]:
    return [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]


def _disk_items(scene: RnaScene) -> list[QtWidgets.QGraphicsEllipseItem]:
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsEllipseItem) and it.data(_NT_INDEX_KEY) is not None
    ]


def _styled_scene(
    view: dict, ss: str = _BOND_SS, seq: str = _BOND_SEQ, show_letters: bool = True
) -> tuple[dict, RnaScene]:
    """Build a real model with `view` merged into its preset, then render it.

    `show_letters` sets `layout_defaults.render_in_letters` -- `default_preset()`
    starts it False, and it (not any `view` key) is what the SPHERES branch
    reads for "show letters" (see `style_presets._preset`'s docstring); the
    LETTERS render style always draws its glyphs regardless.
    """
    model = EditorModel.from_ss(ss, seq=seq)
    preset = default_preset()
    preset.extra["view"] = dict(view)
    preset.layout_defaults.render_in_letters = show_letters
    model.set_style(preset)
    scene_dict = model.scene()
    scene = RnaScene()
    scene.build(scene_dict, selection=None)
    return scene_dict, scene


# -- (1) pair_style "line": one gapped rung per pair, no ladder --------------


def test_pair_style_line_resolves_on_every_pair():
    scene_dict, _ = _styled_scene({"pair_style": "line"})
    assert scene_dict["pairs"]
    assert all(p["symbol"] == "line" for p in scene_dict["pairs"])


def test_pair_style_line_draws_exactly_one_gapped_line_per_pair():
    """ "line" draws ONE line per pair (no =/-/o markers) and, unlike "large",
    honors the pair gap -- so its rungs are strictly shorter than "large"'s
    full center-to-center ones."""
    _, large_scene = _styled_scene({"pair_style": "large"})
    _, line_scene = _styled_scene({"pair_style": "line"})

    def _rungs(scene: RnaScene) -> list[QtWidgets.QGraphicsLineItem]:
        return [it for it in _line_items(scene) if it.zValue() == -5]

    large_rungs, line_rungs = _rungs(large_scene), _rungs(line_scene)
    assert len(large_rungs) == len(line_rungs) == 4  # one per pair, both styles
    assert all(
        line.line().length() < large.line().length() for line, large in zip(line_rungs, large_rungs)
    )
    # no marker glyphs (LINE has no markers -- unlike the typed gu/other symbols).
    markers = [
        it
        for it in line_scene.items()
        if isinstance(it, QtWidgets.QGraphicsEllipseItem) and it.data(_NT_INDEX_KEY) is None
    ]
    assert markers == []


# -- (2) the per-residue COLORED backbone (Style 4's only new path) ----------


def test_colored_backbone_draws_n_minus_1_differently_colored_segments():
    view = {
        "render_style": "spheres",
        "show_spheres": False,
        "show_backbone": True,
        "render_type": "res_type",
    }
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    preset = default_preset()
    preset.extra["view"] = view
    preset.layout_defaults.render_in_letters = False  # letters off too
    model.set_style(preset)
    scene_dict = model.scene()
    scene = RnaScene()
    scene.build(scene_dict, selection=None)

    assert _disk_items(scene) == []
    assert _text_items(scene) == []
    segments = [it for it in _line_items(scene) if it.zValue() == -3]
    assert len(segments) == len(_BOND_SEQ) - 1
    colors = {seg.pen().color().name() for seg in segments}
    assert len(colors) > 1  # G/A/U/C all present -> genuinely per-residue

    # Pairs draw BEHIND the colored backbone (mockup's Style 4 z-order).
    pair_rungs = [it for it in _line_items(scene) if it.zValue() == -5]
    assert pair_rungs
    assert all(pr.zValue() < seg.zValue() for pr in pair_rungs for seg in segments)


def test_colored_backbone_only_replaces_the_flat_backbone_when_spheres_and_letters_are_both_off():
    """Turning spheres off ALONE (letters still on) must keep the ordinary
    flat single-color backbone -- the colored path is Style 4's, gated on
    BOTH being off, per the spec."""
    view = {"render_style": "spheres", "show_spheres": False, "show_backbone": True}
    _, scene = _styled_scene(view, show_letters=True)
    flat_backbone = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsPathItem)]
    assert flat_backbone  # the ordinary single-path backbone, unchanged
    colored_segments = [it for it in _line_items(scene) if it.zValue() == -3]
    assert colored_segments == []


# -- (3) letter_font / letter_bold reach BOTH letter-drawing paths -----------


def test_letter_font_and_bold_reach_the_spheres_overlay_label():
    _, scene = _styled_scene({"letter_font": "mono", "letter_bold": False})
    texts = _text_items(scene)
    assert texts
    assert all(not t.font().bold() for t in texts)
    assert all(t.font().styleHint() == QtGui.QFont.StyleHint.Monospace for t in texts)


def test_letter_font_and_bold_reach_the_letters_mode_glyph():
    view = {"render_style": "letters", "letter_font": "mono", "letter_bold": False}
    _, scene = _styled_scene(view)
    texts = _text_items(scene)
    assert texts
    assert all(not t.font().bold() for t in texts)
    assert all(t.font().styleHint() == QtGui.QFont.StyleHint.Monospace for t in texts)


def test_letter_bold_defaults_true_in_both_letter_paths():
    _, spheres_scene = _styled_scene({})
    assert all(t.font().bold() for t in _text_items(spheres_scene))
    _, letters_scene = _styled_scene({"render_style": "letters"})
    assert all(t.font().bold() for t in _text_items(letters_scene))


# -- (4) number_start renumbers a domain/slice correctly ----------------------


def test_number_start_offsets_the_displayed_labels():
    model = EditorModel.from_ss(DEMO_SS)
    model.set_numbering(True, 10)
    preset = default_preset()
    preset.extra["view"] = {"number_start": 45}
    model.set_style(preset)

    n = len(DEMO_SS)
    nums = {num["index"]: num["text"] for num in model.scene()["numbers"]}
    assert nums[0] == "45"
    assert nums[n - 1] == str(n - 1 + 45)


def test_number_start_default_is_1_and_unchanged():
    model = EditorModel.from_ss(DEMO_SS)
    model.set_numbering(True, 10)
    n = len(DEMO_SS)
    nums = {num["index"]: num["text"] for num in model.scene()["numbers"]}
    assert nums[0] == "1"
    assert nums[n - 1] == str(n)
