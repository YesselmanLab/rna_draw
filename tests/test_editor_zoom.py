"""Headless tests for the zoom controls: the +/- buttons, the shared wheel/
button zoom step, and zoom-to-selection.

Covers `RnaGraphicsView.zoom_in`/`zoom_out`/`zoom_to_selection`/
`selection_scene_rect` and the toolbar actions that drive them. All run under
``QT_QPA_PLATFORM=offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.model import DEMO_SS  # noqa: E402

_MINUS = "−"  # U+2212, the zoom-out button label


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    w.resize(900, 700)
    yield w
    w.close()


def _scale(view) -> float:
    """The view's uniform zoom factor (transform is always uniform here)."""
    return view.transform().m11()


# -- +/- zoom ---------------------------------------------------------------


def test_zoom_in_increases_scale(win):
    view = win._view
    before = _scale(view)
    view.zoom_in()
    assert _scale(view) > before


def test_zoom_out_decreases_scale(win):
    view = win._view
    before = _scale(view)
    view.zoom_out()
    assert _scale(view) < before


def test_zoom_in_then_out_round_trips(win):
    view = win._view
    before = _scale(view)
    view.zoom_in()
    view.zoom_out()
    assert _scale(view) == pytest.approx(before, rel=1e-9)


def test_zoom_in_is_clamped_at_max(win):
    view = win._view
    for _ in range(300):
        view.zoom_in()
    assert _scale(view) <= view._MAX_ZOOM * (1 + 1e-9)


def test_zoom_out_is_clamped_at_min(win):
    view = win._view
    for _ in range(300):
        view.zoom_out()
    assert _scale(view) >= view._MIN_ZOOM * (1 - 1e-9)


def test_zoom_at_center_restores_the_mouse_anchor(win):
    """+/- zoom must not leave the wheel's AnchorUnderMouse clobbered."""
    from PySide6 import QtWidgets

    view = win._view
    view.setTransformationAnchor(QtWidgets.QGraphicsView.ViewportAnchor.AnchorUnderMouse)
    view.zoom_in()
    assert (
        view.transformationAnchor()
        == QtWidgets.QGraphicsView.ViewportAnchor.AnchorUnderMouse
    )


# -- zoom to selection ------------------------------------------------------


def test_selection_scene_rect_none_when_empty(win):
    win._model.select_indices([])
    assert win._view.selection_scene_rect() is None


def test_zoom_to_selection_returns_false_with_no_selection(win):
    win._model.select_indices([])
    assert win._view.zoom_to_selection() is False


def test_zoom_to_selection_fits_the_selected_part(win):
    view = win._view
    win._model.select_indices([3, 4, 5, 6])
    view.fit()  # start from the whole-structure view
    small = view.selection_view_rect()
    assert view.zoom_to_selection() is True
    big = view.selection_view_rect()
    # the selected part occupies strictly more pixels after zooming to it
    assert big.width() * big.height() > small.width() * small.height()


def test_zoom_to_selection_single_residue(win):
    """A single-residue selection is a 2r×2r rect — non-null, so it still zooms."""
    view = win._view
    win._model.select_indices([5])
    assert view.selection_scene_rect() is not None
    assert view.zoom_to_selection() is True


def test_zoom_to_selection_no_op_leaves_view_unchanged(win):
    view = win._view
    win._model.select_indices([])
    before = view.transform()
    view.zoom_to_selection()
    assert view.transform() == before


# -- pan vs zoom on the wheel/trackpad --------------------------------------


def _wheel(view, pixel=(0, 0), angle=(0, 0)):
    from PySide6 import QtCore, QtGui

    pos = QtCore.QPointF(100.0, 100.0)
    return QtGui.QWheelEvent(
        pos,
        QtCore.QPointF(view.mapToGlobal(QtCore.QPoint(100, 100))),
        QtCore.QPoint(*pixel),
        QtCore.QPoint(*angle),
        QtCore.Qt.MouseButton.NoButton,
        QtCore.Qt.KeyboardModifier.NoModifier,
        QtCore.Qt.ScrollPhase.NoScrollPhase,
        False,
    )


def test_trackpad_two_finger_scroll_pans_not_zooms(win):
    """A wheel event carrying `pixelDelta` (a trackpad) scrolls the view and
    leaves the zoom untouched."""
    view = win._view
    for _ in range(8):  # zoom in so the scene overflows -> scrollbars have range
        view.zoom_in()
    scale_before = _scale(view)
    hbar = view.horizontalScrollBar()
    vbar = view.verticalScrollBar()
    hbar.setValue((hbar.minimum() + hbar.maximum()) // 2)
    vbar.setValue((vbar.minimum() + vbar.maximum()) // 2)
    h0, v0 = hbar.value(), vbar.value()

    view.wheelEvent(_wheel(view, pixel=(-40, -30)))

    assert _scale(view) == pytest.approx(scale_before)  # no zoom
    assert (hbar.value(), vbar.value()) != (h0, v0)  # it panned


def test_mouse_wheel_still_zooms(win):
    """A wheel event with only `angleDelta` (a mouse notch) zooms as before."""
    view = win._view
    before = _scale(view)
    view.wheelEvent(_wheel(view, angle=(0, 120)))
    assert _scale(view) > before


# -- toolbar wiring ---------------------------------------------------------


def test_toolbar_exposes_zoom_actions(win):
    labels = {a.text() for a in win._toolbar.actions()}
    assert "+" in labels
    assert _MINUS in labels
    assert "Zoom to selection" in labels


def test_zoom_actions_have_shortcuts(win):
    from PySide6 import QtGui

    by_label = {a.text(): a for a in win._toolbar.actions()}
    assert by_label["+"].shortcut() == QtGui.QKeySequence(QtGui.QKeySequence.StandardKey.ZoomIn)
    assert by_label[_MINUS].shortcut() == QtGui.QKeySequence(
        QtGui.QKeySequence.StandardKey.ZoomOut
    )
    assert by_label["Zoom to selection"].shortcut() == QtGui.QKeySequence("Ctrl+E")
