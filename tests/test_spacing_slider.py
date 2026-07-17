"""Headless tests for the Stylize panel's live "Residue spacing" slider.

Unlike every other Stylize control, "Residue spacing" moves COORDINATES
(`EditorModel.scale_spacing`), so it must honor the never-silent-overlap
contract -- a scale-down that jams the layout must FLAG, never report clean.
`StylizeActions` coalesces a whole slider drag into one undo entry (armed on
`sliderPressed`, closed on `sliderReleased`); a keyboard/track tick with no
press gets its own entry. All run under ``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.model import DEMO_SEQ, DEMO_SS  # noqa: E402


@pytest.fixture(scope="module", autouse=True)
def _qapp():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    yield app


@pytest.fixture
def app_window():
    app, win = build_app(ss=DEMO_SS, seq=DEMO_SEQ)
    yield app, win
    win.close()


# -- panel/fold shape -----------------------------------------------------------


def test_layout_fold_holds_a_dedicated_spacing_slider(app_window):
    _, win = app_window
    panel = win._panel
    assert panel.section("Layout") is not None
    slider = panel._spacing_slider
    assert isinstance(slider, QtWidgets.QSlider)
    assert (slider.minimum(), slider.maximum()) == (50, 200)
    assert slider.value() == 100
    # A live GEOMETRY control, not a display-only view-key slider.
    assert "spacing" not in panel._pct_sliders


# -- drag coalescing: one undo entry per gesture ---------------------------------


def test_drag_pushes_one_undo_entry_and_scales_the_model(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    slider = panel._spacing_slider
    before_xy = list(zip(model._x, model._y))
    undo_depth_before = len(model._undo)

    slider.sliderPressed.emit()
    assert len(model._undo) == undo_depth_before + 1  # exactly one push, on press
    slider.setValue(70)
    slider.setValue(60)  # a second tick of the SAME drag -- no extra undo push
    slider.sliderReleased.emit()

    assert len(model._undo) == undo_depth_before + 1
    after_xy = list(zip(model._x, model._y))
    assert after_xy != before_xy  # geometry actually moved


def test_keyboard_tick_with_no_press_gets_its_own_undo_entry(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    slider = panel._spacing_slider
    undo_depth_before = len(model._undo)

    slider.setValue(110)  # no sliderPressed -- a discrete keyboard/track step

    assert len(model._undo) == undo_depth_before + 1


def test_a_noop_tick_back_to_the_same_value_does_not_move_geometry(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    slider = panel._spacing_slider
    before_xy = list(zip(model._x, model._y))

    slider.setValue(100)  # already 100 -- ratio == 1.0, an explicit no-op

    assert list(zip(model._x, model._y)) == before_xy


# -- never-silent overlap contract -----------------------------------------------


def test_scaling_down_far_enough_flags_never_silently_clean(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    assert model.flagged is False

    panel._spacing_slider.setValue(50)  # node_r fixed -- 50% jams the layout

    assert model.flagged is True
    assert win._overlap_label.text().startswith("⚠")


def test_scaling_up_stays_clean_and_status_reads_clean(app_window):
    _, win = app_window
    panel, model = win._panel, win._model

    panel._spacing_slider.setValue(150)

    assert model.flagged is False
    assert win._overlap_label.text().startswith("✓")


# -- reset (new model / document load) -------------------------------------------


def test_reset_spacing_slider_does_not_move_geometry(app_window):
    _, win = app_window
    panel, model = win._panel, win._model
    panel._spacing_slider.setValue(150)
    scaled_xy = list(zip(model._x, model._y))
    assert scaled_xy  # sanity: the slider actually did something above

    win._stylize.reset_spacing_slider()

    assert panel._spacing_slider.value() == 100
    # the guarded reset re-anchors `_spacing_prev` WITHOUT calling scale_spacing
    assert list(zip(model._x, model._y)) == scaled_xy


def test_loading_a_fresh_structure_resets_the_slider_to_100(app_window):
    _, win = app_window
    panel = win._panel
    panel._spacing_slider.setValue(150)

    win.load_ss("((((....))))", "GAGGAAAAAUUC")

    assert panel._spacing_slider.value() == 100


# -- render-and-look: spacing visibly changes, status stays honest ---------------


def _render_png(view, out_path: str) -> None:
    scene = view._scene
    rect = scene.itemsBoundingRect().adjusted(-20, -20, 20, 20)
    img = QtGui.QImage(700, 560, QtGui.QImage.Format.Format_ARGB32)
    img.fill(QtGui.QColor("#ffffff"))
    painter = QtGui.QPainter(img)
    scene.render(painter, QtCore.QRectF(img.rect()), rect)
    painter.end()
    assert img.save(out_path)


def test_render_spacing_pngs_at_60_100_160_percent(app_window):
    _, win = app_window
    panel, view, model = win._panel, win._view, win._model
    scratch = os.environ.get(
        "CLAUDE_SCRATCH",
        "/private/tmp/claude-503/-Users-jyesselman2-local-code-python-developing-rna-draw/"
        "641187e9-926c-4fa2-a1cd-2ce8215f508a/scratchpad",
    )
    os.makedirs(scratch, exist_ok=True)

    # Real sequential ticks (100 -> 60 -> 100 -> 160): each ratio is relative
    # to the PREVIOUS tick, so 60 -> 100 undoes the first scale exactly (the
    # live "incremental scaling" the slider actually does during a drag).
    for pct in (60, 100, 160):
        panel._spacing_slider.setValue(pct)
        _render_png(view, os.path.join(scratch, f"spacing_{pct}.png"))
        if pct == 60:
            assert model.flagged is True  # DEMO structure jams at 60% -- honest red
        else:
            assert model.flagged is False
