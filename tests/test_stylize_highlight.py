"""Headless tests for the Stage-1 selection RING + overlap HALO display marks.

Selection used to FILL the nucleotide disk teal, and overlap used to fill it
red -- hiding the fill/letter the user was actually editing, and forcing the
two effects to fight over one pixel. This module pins the new invariant: a
selected/overlapping residue's fill (and pen) is BYTE-IDENTICAL to its
unselected/non-overlapping fill; the ring/halo (`desktop/highlight.py`) are
the only visual differences, and they COMPOSE rather than overwrite each
other. All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.highlight import (  # noqa: E402
    OVERLAP_RED,
    SELECT_TEAL,
    add_overlap_halo,
    add_selection_ring,
)
from rna_draw.gui.desktop.scene_view import _NT_INDEX_KEY, RnaScene  # noqa: E402
from rna_draw.gui.model import DEMO_SEQ, DEMO_SS, EditorModel  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    """A single QApplication for the module (RnaScene needs one to exist)."""
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


def _disk_items(scene: RnaScene) -> list[QtWidgets.QGraphicsEllipseItem]:
    """Every nucleotide-disk ellipse item (carries the nt index as data)."""
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsEllipseItem) and it.data(_NT_INDEX_KEY) is not None
    ]


def _marks(scene: RnaScene, color: QtGui.QColor) -> list[QtWidgets.QGraphicsEllipseItem]:
    """Stroked, unfilled, non-nt ellipses of ``color`` -- a ring or a halo."""
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsEllipseItem)
        and it.data(_NT_INDEX_KEY) is None
        and it.pen().color().rgb() == color.rgb()
        and it.brush().style() == QtCore.Qt.BrushStyle.NoBrush
    ]


def _rings(scene: RnaScene) -> list[QtWidgets.QGraphicsEllipseItem]:
    return _marks(scene, SELECT_TEAL)


def _halos(scene: RnaScene) -> list[QtWidgets.QGraphicsEllipseItem]:
    return _marks(scene, OVERLAP_RED)


def _selection_regions(scene: RnaScene) -> list[QtWidgets.QGraphicsPathItem]:
    """Filled, stroked path items in the SELECTION teal (LETTERS mode's merged region)."""
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsPathItem)
        and it.brush().style() != QtCore.Qt.BrushStyle.NoBrush
        and it.pen().color().rgb() == SELECT_TEAL.rgb()
    ]


def _model_scene() -> tuple[EditorModel, dict]:
    model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    return model, model.scene()


# -- (a) unit geometry: the halo never coincides with the ring ---------------


@pytest.mark.parametrize("radius", [6.0, 10.0, 30.0])
def test_ring_and_halo_radii_never_coincide(radius):
    scene = RnaScene()
    center = QtCore.QPointF(0.0, 0.0)
    ring = add_selection_ring(scene, center, radius)
    halo = add_overlap_halo(scene, center, radius)
    ring_r = ring.rect().width() / 2
    halo_r = halo.rect().width() / 2
    assert halo_r > ring_r > radius


def test_ring_and_halo_are_unfilled_and_carry_no_nt_index():
    scene = RnaScene()
    center = QtCore.QPointF(0.0, 0.0)
    ring = add_selection_ring(scene, center, 10.0)
    halo = add_overlap_halo(scene, center, 10.0)
    for item in (ring, halo):
        assert item.brush().style() == QtCore.Qt.BrushStyle.NoBrush
        assert item.data(_NT_INDEX_KEY) is None


# -- (b) THE invariant: selection/overlap never touch the disk's fill/pen ----


def test_selected_disk_fill_is_identical_to_unselected():
    model, base = _model_scene()
    unselected_scene = RnaScene()
    unselected_scene.build(base, selection=None)
    unselected = {
        it.data(_NT_INDEX_KEY): (it.brush().color().rgb(), it.pen().color().rgb())
        for it in _disk_items(unselected_scene)
    }

    _, data = _model_scene()
    data["selected"] = [0, 1, 2]
    selected_scene = RnaScene()
    selected_scene.build(data, selection=None)
    selected = {
        it.data(_NT_INDEX_KEY): (it.brush().color().rgb(), it.pen().color().rgb())
        for it in _disk_items(selected_scene)
    }

    assert selected  # sanity: disks were actually drawn
    assert selected == unselected  # byte-identical fill AND pen, EVERY disk


def test_overlapping_disk_fill_is_identical_to_non_overlapping():
    _, base = _model_scene()
    base_scene = RnaScene()
    base_scene.build(base, selection=None)
    base_colors = {
        it.data(_NT_INDEX_KEY): it.brush().color().rgb() for it in _disk_items(base_scene)
    }

    _, data = _model_scene()
    data["overlaps"] = [4, 5]
    overlap_scene = RnaScene()
    overlap_scene.build(data, selection=None)
    overlap_colors = {
        it.data(_NT_INDEX_KEY): it.brush().color().rgb() for it in _disk_items(overlap_scene)
    }

    assert overlap_colors == base_colors  # no red fill tint anywhere


def test_selected_disk_gets_exactly_one_ring():
    _, data = _model_scene()
    data["selected"] = [3, 4]
    scene = RnaScene()
    scene.build(data, selection=None)
    assert len(_rings(scene)) == 2
    assert _halos(scene) == []


def test_selection_and_overlap_compose():
    """An index that is BOTH selected and overlapping keeps its fill AND
    grows both a teal ring and a red halo -- neither hides the other."""
    _, data = _model_scene()
    data["selected"] = [5]
    data["overlaps"] = [5]
    scene = RnaScene()
    scene.build(data, selection=None)
    assert len(_rings(scene)) == 1
    assert len(_halos(scene)) == 1
    disk = next(it for it in _disk_items(scene) if it.data(_NT_INDEX_KEY) == 5)
    expected_fill = QtGui.QColor(data["nucleotides"][5]["fill"])
    assert disk.brush().color().rgb() == expected_fill.rgb()


def test_ring_drawn_even_when_show_spheres_off():
    _, data = _model_scene()
    data["selected"] = [7]
    data.setdefault("style", {})["show_spheres"] = False
    scene = RnaScene()
    scene.build(data, selection=None)
    assert _disk_items(scene) == []  # a hidden disk...
    assert len(_rings(scene)) == 1  # ...must still be selectable-and-visible


def test_halo_drawn_even_when_show_spheres_off():
    _, data = _model_scene()
    data["overlaps"] = [7]
    data.setdefault("style", {})["show_spheres"] = False
    scene = RnaScene()
    scene.build(data, selection=None)
    assert _disk_items(scene) == []
    assert len(_halos(scene)) == 1


def test_show_overlaps_false_suppresses_the_halo():
    _, data = _model_scene()
    data["overlaps"] = [4]
    scene = RnaScene()
    scene.build(data, selection=None, show_overlaps=False)
    assert _halos(scene) == []


# -- (c) letters mode: the glyph keeps its own color, gets ringed instead ----


def test_letters_selected_glyph_keeps_its_own_color():
    """LETTERS mode selection is ONE merged region, not N per-glyph rings.

    Adjacent glyphs sit only ~2*node_r apart; once the letters doubled in
    size (the default-is-the-max change) a per-glyph ring for each selected
    residue collided into an unreadable tangle. The merged region (reusing
    `highlight.add_selection_region`'s Catmull-Rom sweep) replaces it.
    """
    _, data = _model_scene()
    data.setdefault("style", {})["render_style"] = "letters"
    data["selected"] = [0, 1, 2]
    scene = RnaScene()
    scene.build(data, selection=None)
    texts = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert texts
    assert all(t.brush().color().rgb() != SELECT_TEAL.rgb() for t in texts)
    assert _rings(scene) == []  # no colliding per-glyph rings in this mode
    regions = _selection_regions(scene)
    assert len(regions) == 1  # ONE merged band, not three
    positions = scene.nt_positions()
    assert all(regions[0].path().contains(positions[i]) for i in (0, 1, 2))


def test_letters_overlapping_glyph_keeps_its_own_color_and_gets_a_halo():
    _, data = _model_scene()
    data.setdefault("style", {})["render_style"] = "letters"
    data["overlaps"] = [0, 1]
    scene = RnaScene()
    scene.build(data, selection=None)
    texts = [it for it in scene.items() if isinstance(it, QtWidgets.QGraphicsSimpleTextItem)]
    assert all(t.brush().color().rgb() != OVERLAP_RED.rgb() for t in texts)
    assert len(_halos(scene)) == 2


# -- (e) a HIGHLIGHT is ONE merged region per group, not N discs -------------


def _regions(scene: RnaScene) -> list[QtWidgets.QGraphicsPathItem]:
    """Filled, stroked path items -- the merged highlight regions."""
    return [
        it
        for it in scene.items()
        if isinstance(it, QtWidgets.QGraphicsPathItem)
        and it.brush().style() != QtCore.Qt.BrushStyle.NoBrush
    ]


def test_a_highlight_group_renders_as_one_merged_region():
    """N highlighted residues must produce ONE region, not N translucent discs.

    A highlight marks a REGION (a motif, a domain, a helix). Drawing a separate
    disc per residue made a group read as a lumpy chain of beads with no edge --
    the bug the user reported with a reference figure.
    """
    _model, data = _model_scene()
    scene_obj = RnaScene()
    data["highlights"] = [{"indices": [2, 3, 4, 5, 6], "color": "#7cc576"}]
    scene_obj.build(data, selection=None)
    regions = _regions(scene_obj)
    assert len(regions) == 1  # ONE shape, not five


def test_two_highlight_groups_stay_two_regions():
    _model, data = _model_scene()
    scene_obj = RnaScene()
    data["highlights"] = [
        {"indices": [2, 3, 4], "color": "#7cc576"},
        {"indices": [8, 9, 10], "color": "#7fb2e5"},
    ]
    scene_obj.build(data, selection=None)
    assert len(_regions(scene_obj)) == 2


def test_the_region_is_outlined_and_sits_under_the_disks():
    """It must have a visible edge, and never cover the residues it marks."""
    _model, data = _model_scene()
    scene_obj = RnaScene()
    data["highlights"] = [{"indices": [2, 3, 4], "color": "#7cc576"}]
    scene_obj.build(data, selection=None)
    region = _regions(scene_obj)[0]
    assert region.pen().style() != QtCore.Qt.PenStyle.NoPen  # has an outline
    assert region.brush().color().alpha() < 255  # translucent
    assert region.data(_NT_INDEX_KEY) is None  # never in the nt hit-test
    disks = _disk_items(scene_obj)
    assert region.zValue() < min(d.zValue() for d in disks)  # letters read on top


def test_a_helix_highlight_does_not_bar_across_the_drawing():
    """Two strands = two consecutive runs; they must not be joined by a bar.

    A helix's indices are NOT one contiguous run. Sweeping a single spine
    through all of them would draw a band straight across the middle of the
    drawing between the two strands.
    """
    from rna_draw.gui.desktop.highlight import region_path

    centers = {i: QtCore.QPointF(float(i * 20), 0.0) for i in range(4)}
    centers.update({i: QtCore.QPointF(float((i - 10) * 20), 400.0) for i in range(10, 14)})
    strands = [0, 1, 2, 3, 10, 11, 12, 13]
    path = region_path(centers, strands, 10.0)
    # the midpoint between the two far-apart strands must NOT be inside the region
    assert not path.contains(QtCore.QPointF(30.0, 200.0))


# -- (f) ONE color per nucleotide: highlights never stack --------------------


def test_re_highlighting_moves_a_residue_instead_of_stacking():
    """A nucleotide belongs to at most ONE highlight group.

    Layering a second translucent region over the first muddies the color and
    makes "what color is this residue?" ambiguous. Re-highlighting MOVES the
    residue to the new group; any group left empty is dropped.
    """
    model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    model.select_indices(list(range(5, 16)))
    model.highlight_selection("#7cc576")
    model.select_indices(list(range(11, 20)))  # OVERLAPS the first group
    model.highlight_selection("#7fb2e5")

    groups = model.highlights
    everything = [i for g in groups for i in g["indices"]]
    assert len(everything) == len(set(everything))  # no residue in two groups
    assert groups[0]["indices"] == list(range(5, 11))  # green trimmed
    assert groups[1]["indices"] == list(range(11, 20))  # blue took the rest


def test_a_fully_overtaken_group_is_dropped():
    model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    model.select_indices([4, 5, 6])
    model.highlight_selection("#7cc576")
    model.select_indices([3, 4, 5, 6, 7])  # swallows the first group whole
    model.highlight_selection("#7fb2e5")
    assert len(model.highlights) == 1
    assert model.highlights[0]["color"] == "#7fb2e5"


def test_the_swept_region_covers_every_residue_it_marks():
    """The constant-width sweep must not miss a residue (no circles patch it)."""
    from rna_draw.gui.desktop.highlight import region_path

    model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    data = model.scene()
    centers = {
        i: QtCore.QPointF(float(n["x"]), -float(n["y"])) for i, n in enumerate(data["nucleotides"])
    }
    idx = list(range(5, 20))
    path = region_path(centers, idx, float(data["node_r"]))
    assert all(path.contains(centers[i]) for i in idx)
