"""Tests for the SYNCHRONOUS Draw / layout path in `MainWindow`.

Layout runs on the main thread: it is fast (<~0.3s typical, bounded ~2.7s
worst case by the pseudoknot time budget), and running the native C++ layout
on a background `QThread` segfaults under macOS/cocoa. `load_ss(threaded=True)`
(the Draw button / Open) shows a busy cursor around the brief compute; the
model is adopted immediately, in the same call. All run headless under
``offscreen``.
"""

from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.model import DEMO_SS, EditorModel  # noqa: E402

_SS = "((((....))))((((....))))"


@pytest.fixture
def win():
    _, w = build_app(ss=DEMO_SS, seq=None)
    yield w
    w.close()


def test_draw_lays_out_synchronously_and_adopts_the_model(win):
    """`load_ss(threaded=True)` adopts the freshly laid-out model in-call."""
    win.load_ss(_SS, None, threaded=True)
    assert win._model is not None
    assert len(win._model.scene()["nucleotides"]) == len(_SS)
    assert len(win._view.scene().items()) > 0
    assert win._engine_label.text().startswith(f"{len(_SS)} nt")
    # the busy-UI is restored: Draw re-enabled after the (synchronous) layout
    assert win._draw_btn.isEnabled() is True


def test_draw_via_edit_fields_redraws(win):
    """The Draw button path (`_draw_from_edit`) re-lays out from the fields."""
    win._ss_edit.setText(_SS)
    win._seq_edit.setText("")
    win._draw_from_edit(threaded=True)
    assert len(win._model.scene()["nucleotides"]) == len(_SS)


def test_synchronous_load_ss_applies(win):
    """The non-busy path (construction / returnPressed / tests) also applies."""
    win.load_ss("(((...)))", None, threaded=False)
    assert len(win._model.scene()["nucleotides"]) == 9


def test_bad_structure_surfaces_error_without_crashing(win, monkeypatch):
    """A layout failure is caught and shown; the app stays alive."""

    def _boom(cls, *a, **k):
        raise ValueError("bad structure")

    monkeypatch.setattr(EditorModel, "from_ss", classmethod(_boom))
    before = win._model
    win.load_ss("....", None, threaded=True)
    assert win._model is before  # unchanged; not adopted
    assert "bad structure" in win._overlap_label.text()
    assert win._draw_btn.isEnabled() is True  # busy-UI still restored (finally)


def test_redraw_switches_structure(win):
    """A second Draw replaces the drawing with the new structure."""
    win.load_ss(_SS, None, threaded=True)
    assert len(win._model.scene()["nucleotides"]) == len(_SS)
    win.load_ss("(((...)))", None, threaded=True)
    assert len(win._model.scene()["nucleotides"]) == 9
