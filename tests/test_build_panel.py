"""Tests for `BuildPanel`'s opt-in "Compact layout (circular)" toggle.

Runs under ``QT_QPA_PLATFORM=offscreen``, following
`tests/test_arrange_panel.py`'s fixtures. Compact is OFF by default; ON
applies `EditorModel.compact_layout` as one undo entry, OFF re-runs a fresh
straight layout from the Structure/Sequence fields.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from PySide6 import QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.build_panel import BuildPanel  # noqa: E402

_WIDE_SS = "((((....))))" * 20  # a 20-domain hairpin chain: a wide strip


@pytest.fixture(autouse=True)
def _ensure_app():
    if QtWidgets.QApplication.instance() is None:
        QtWidgets.QApplication([])
    yield


@pytest.fixture
def win():
    _, w = build_app(ss=_WIDE_SS, seq=None)
    yield w
    w.close()


def test_compact_checkbox_exists_and_is_off_by_default():
    panel = BuildPanel()
    assert isinstance(panel.compact_cb, QtWidgets.QCheckBox)
    assert panel.compact_cb.isChecked() is False


def test_compact_checkbox_emits_compact_toggled():
    panel = BuildPanel()
    seen: list[bool] = []
    panel.compactToggled.connect(seen.append)
    panel.compact_cb.setChecked(True)
    assert seen == [True]
    panel.compact_cb.setChecked(False)
    assert seen == [True, False]


def test_toggling_on_curls_the_layout_with_one_undo_entry(win):
    depth = len(win._model._undo)
    before = list(win._model._x), list(win._model._y)
    win._build_panel.compact_cb.setChecked(True)
    assert len(win._model._undo) == depth + 1
    assert (win._model._x, win._model._y) != before


def test_toggling_off_restraightens_the_layout(win):
    straight_x, straight_y = list(win._model._x), list(win._model._y)
    win._build_panel.compact_cb.setChecked(True)
    curled_x, curled_y = list(win._model._x), list(win._model._y)
    assert (curled_x, curled_y) != (straight_x, straight_y)
    win._build_panel.compact_cb.setChecked(False)
    assert win._model._x == pytest.approx(straight_x)
    assert win._model._y == pytest.approx(straight_y)


def test_compact_toggle_with_no_model_is_a_true_noop(win):
    win._model = None
    win._build_panel.compact_cb.setChecked(True)  # must not raise
