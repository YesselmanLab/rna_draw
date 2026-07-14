"""Headless model/panel tests: the reactivity overlay in the desktop editor.

Covers the model-side mixin (`ReactivityMixin`) headlessly, plus the
`DataOverlaySection` widget + `MainWindow` wiring under ``QT_QPA_PLATFORM=
offscreen`` -- no real mouse/paint events, just signal-driven state changes
and scene inspection (mirrors `test_style_panel.py`'s pattern).
"""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

PySide6 = pytest.importorskip("PySide6")

from rna_draw.gui.model import DEMO_SEQ, DEMO_SS, EditorModel  # noqa: E402
from rna_draw.reactivity import ReactivityError  # noqa: E402

RESOURCES = Path(__file__).parent / "resources" / "reactivity"


# -- model-level (no Qt) --------------------------------------------------


class TestReactivityMixinHeadless:
    def _shape_file(self, tmp_path: Path, n: int) -> Path:
        path = tmp_path / "data.shape"
        path.write_text("\n".join(f"{i}\t{0.01 * i}" for i in range(1, n + 1)) + "\n")
        return path

    def test_load_fills_change_and_summary_reports_coverage(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        summary = model.reactivity_summary
        assert summary is not None
        assert summary["covered"] == n
        assert summary["total"] == n

    def test_overlay_off_by_default_leaves_fills_unaffected(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        before = list(model.scene()["nucleotides"])
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        after = model.scene()["nucleotides"]
        # data_overlay defaults to False -- loading alone must not repaint.
        assert [nt["fill"] for nt in before] == [nt["fill"] for nt in after]

    def test_overlay_on_wins_over_render_type(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        view = model.preset.extra.setdefault("view", {})
        view["render_type"] = "res_type"
        view["data_overlay"] = True
        model.restyle()
        fills = {nt["fill"] for nt in model.scene()["nucleotides"]}
        # a gradient over distinct reactivity values, not the 4-color scheme
        assert len(fills) > 4

    def test_bad_file_raises_and_mutates_nothing(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        bad = tmp_path / "bad.shape"
        bad.write_text("1\t0.1\n2\t0.2\n")  # far too short for DEMO_SS
        with pytest.raises(ReactivityError):
            model.load_reactivity_file(str(bad))
        assert model.reactivity_summary is None

    def test_clear_reactivity_reverts_to_scheme_fill(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        model.preset.extra.setdefault("view", {})["data_overlay"] = True
        model.restyle()
        model.clear_reactivity()
        assert model.reactivity_summary is None

    def test_structure_change_invalidates_stale_reactivity(self, tmp_path: Path) -> None:
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        assert model.reactivity_summary is not None
        other = EditorModel.from_ss("((((....))))").to_document()
        model._adopt_document(other)
        assert model.reactivity_summary is None

    def test_overlay_accessor_refuses_a_length_mismatch_even_if_not_cleared(
        self, tmp_path: Path
    ) -> None:
        """B2's second, independent net: `_overlay_data`/`reactivity_summary`
        refuse on a length mismatch regardless of WHY `_reactivity` is
        stale -- not just via the `_adopt_document` clear. Simulates a
        hypothetical path that forgot to clear it (undo/redo deliberately
        does not capture `_reactivity` at all, see `reactivity.py`)."""
        model = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
        n = len(model._x)
        model.load_reactivity_file(str(self._shape_file(tmp_path, n)))
        assert model.reactivity_summary is not None
        model._reactivity = model._reactivity[:-1]  # now one short
        assert model.reactivity_summary is None
        assert model._overlay_data() is None


# -- Qt widget + MainWindow wiring ----------------------------------------

from PySide6 import QtWidgets  # noqa: E402

from rna_draw.gui.desktop.app import build_app  # noqa: E402
from rna_draw.gui.desktop.data_overlay import DataOverlaySection  # noqa: E402


@pytest.fixture(autouse=True)
def _ensure_app():
    if QtWidgets.QApplication.instance() is None:
        QtWidgets.QApplication([])
    yield


@pytest.fixture
def app_window():
    app, win = build_app(ss=DEMO_SS, seq=DEMO_SEQ)
    yield app, win
    win.close()


def _shape_file(tmp_path: Path, n: int) -> Path:
    path = tmp_path / "data.shape"
    path.write_text("\n".join(f"{i}\t{0.01 * i}" for i in range(1, n + 1)) + "\n")
    return path


class TestDataOverlaySectionWidget:
    def test_section_starts_with_overlay_disabled(self) -> None:
        section = DataOverlaySection()
        assert section.overlay_cb.isEnabled() is False
        assert section.status_label.text() == "no data loaded"

    def test_set_loaded_enables_the_toggle(self) -> None:
        section = DataOverlaySection()
        section.set_loaded(True, "42/50 residues covered")
        assert section.overlay_cb.isEnabled() is True
        assert "42/50" in section.status_label.text()

    def test_view_band_reflects_widget_state(self) -> None:
        section = DataOverlaySection()
        section.set_loaded(True, "ok")
        section.overlay_cb.setChecked(True)
        section.ignore_gu_cb.setChecked(True)
        band = section.view_band()
        assert band["data_overlay"] is True
        assert band["data_ignore_restype"] == "GU"

    def test_palette_change_updates_the_gradient_and_view_band(self) -> None:
        section = DataOverlaySection()
        events = []
        section.viewChanged.connect(events.append)
        section.palette_cb.setCurrentText("plasma")
        assert section.gradient._palette_name == "plasma"
        assert events[-1]["data_palette"] == "plasma"

    def test_gradient_bar_falls_back_to_the_default_on_a_bad_name(self) -> None:
        from rna_draw.gui.desktop.data_overlay import DEFAULT_DATA_PALETTE

        section = DataOverlaySection()  # kept alive: GradientBar is its child
        section.gradient.set_palette("not_a_real_colormap")
        assert section.gradient._palette_name == DEFAULT_DATA_PALETTE == "Reds"

    def test_gradient_bar_paints_without_raising(self) -> None:
        from PySide6 import QtGui

        section = DataOverlaySection()  # kept alive: GradientBar is its child
        bar = section.gradient
        bar.resize(64, 16)
        bar.show()
        bar.paintEvent(QtGui.QPaintEvent(bar.rect()))
        bar.hide()

    def test_auto_toggle_disables_manual_range_and_emits(self) -> None:
        section = DataOverlaySection()
        events = []
        section.viewChanged.connect(events.append)
        section.auto_cb.setChecked(False)
        assert section.vmin_sp.isEnabled() is True
        assert events[-1]["data_vmin"] == section.vmin_sp.value()

    def test_set_range_updates_spin_boxes_and_legend_labels(self) -> None:
        section = DataOverlaySection()
        section.set_range(0.2, 0.8)
        assert section.vmin_sp.value() == 0.2
        assert section.vmax_sp.value() == 0.8
        assert section.vmin_label.text() == "0.20"
        assert section.vmax_label.text() == "0.80"

    def test_pick_file_dialog_emits_load_requested(self, monkeypatch) -> None:
        section = DataOverlaySection()
        monkeypatch.setattr(
            "rna_draw.gui.desktop.data_overlay.QtWidgets.QFileDialog.getOpenFileName",
            lambda *a, **k: ("/tmp/picked.shape", ""),
        )
        seen = []
        section.loadRequested.connect(seen.append)
        section._pick_file()
        assert seen == ["/tmp/picked.shape"]


class TestMainWindowIntegration:
    def test_stylize_page_has_data_overlay_section(self, app_window) -> None:
        _, win = app_window
        # "Data / SHAPE overlay" is no longer its own section (redesign stage
        # 3) -- it is hosted INLINE by the pinned "Color by" block, and only
        # shown while Color by == Data.
        assert win._panel.section("Data / SHAPE overlay") is None
        assert isinstance(win._data_overlay, DataOverlaySection)
        assert win._data_overlay is win._color_by_section.data_overlay
        assert win._data_overlay.isHidden() is True  # Color by defaults to None
        win._color_by_section._buttons["Data"].click()
        assert win._data_overlay.isHidden() is False

    def test_successful_load_enables_overlay_and_recolors(self, app_window, tmp_path) -> None:
        _, win = app_window
        n = len(win._model._x)
        path = _shape_file(tmp_path, n)
        win._on_load_reactivity(str(path))
        assert win._data_overlay.overlay_cb.isChecked() is True
        summary = win._model.reactivity_summary
        assert summary is not None and summary["covered"] == n

    def test_mismatched_file_shows_dialog_and_leaves_model_untouched(
        self, app_window, tmp_path, monkeypatch
    ) -> None:
        _, win = app_window
        shown = {}

        def fake_warning(parent, title, text):
            shown["title"] = title
            shown["text"] = text

        monkeypatch.setattr(
            "rna_draw.gui.desktop.main_window.QtWidgets.QMessageBox.warning", fake_warning
        )
        bad = tmp_path / "bad.shape"
        bad.write_text("1\t0.1\n2\t0.2\n")
        win._on_load_reactivity(str(bad))
        assert "title" in shown
        assert win._model.reactivity_summary is None

    def test_redraw_clears_a_loaded_overlay(self, app_window, tmp_path) -> None:
        _, win = app_window
        n = len(win._model._x)
        win._on_load_reactivity(str(_shape_file(tmp_path, n)))
        assert win._model.reactivity_summary is not None
        win.load_ss("((((....))))", None)
        assert win._model.reactivity_summary is None
        assert win._data_overlay.status_label.text() == "no data loaded"

    def test_view_changed_signal_reaches_the_style_panel(self, app_window) -> None:
        _, win = app_window
        win._data_overlay.set_loaded(True, "ok")
        win._data_overlay.overlay_cb.setChecked(True)
        view = win._model.preset.extra.get("view", {})
        assert view.get("data_overlay") is True


class TestReactivityDefaultsAndLegend:
    """The palette default, the NO-DATA gray, and the canvas color bar."""

    def test_default_palette_is_reds(self) -> None:
        from rna_draw.gui.model.style import DEFAULT_VIEW

        assert DEFAULT_VIEW["data_palette"] == "Reds"

    def test_missing_values_are_gray_not_the_default_fill(self) -> None:
        """A residue with NO data must be GRAY -- never the user's default fill.

        Otherwise "we never measured this" is indistinguishable from "this is
        styled normally", and a reader mistakes unprobed for unreactive.
        """
        from rna_draw.colorer import NO_DATA_GRAY, color_by_data
        from rna_draw.data import Data

        data = Data.from_values([0.5, None, 1.0])
        colors = color_by_data(data, missing_color=NO_DATA_GRAY)
        assert list(colors[1]) == list(NO_DATA_GRAY)
        assert list(colors[0]) != list(NO_DATA_GRAY)

    def test_color_bar_shows_only_while_an_overlay_is_drawn(self, app_window, tmp_path) -> None:
        _, win = app_window
        n = len(win._model._x)
        f = tmp_path / "r.shape"
        f.write_text("".join(f"{i}\t{i / n:.3f}\n" for i in range(1, n + 1)))

        # `isHidden` (not `isVisible`): the window is never shown under offscreen,
        # so every child reads as not-visible regardless of its own state.
        assert win._color_bar.isHidden()  # nothing loaded
        win._model.load_reactivity_file(str(f))
        win._panel.set_view_values({"data_overlay": True})
        assert not win._color_bar.isHidden()

        win._panel.set_view_values({"data_overlay": False})
        assert win._color_bar.isHidden()  # legend must not outlive the overlay

    def test_color_bar_reports_the_resolved_clamp(self, app_window, tmp_path) -> None:
        _, win = app_window
        n = len(win._model._x)
        f = tmp_path / "r.shape"
        f.write_text("".join(f"{i}\t{i / n:.3f}\n" for i in range(1, n + 1)))
        win._model.load_reactivity_file(str(f))
        win._panel.set_view_values({"data_overlay": True, "data_vmin": 0.2, "data_vmax": 0.8})
        # the bar must show the USER's clamp, which is what the colorer normalizes to
        assert win._color_bar._vmin == 0.2
        assert win._color_bar._vmax == 0.8


class TestColorBarNeverOccludesTheCanvas:
    """The legend sits BESIDE the drawing, never on top of it.

    It used to be a child of the viewport pinned to the right edge, so `fit`
    (which fills the whole viewport, knowing nothing of the overlay) laid the
    drawing out UNDERNEATH it and residues vanished behind the legend.
    """

    def test_color_bar_is_a_sibling_of_the_view_not_a_child(self, app_window) -> None:
        _, win = app_window
        assert not win._view.isAncestorOf(win._color_bar)
        assert win.centralWidget().isAncestorOf(win._color_bar)
        assert win.centralWidget().isAncestorOf(win._view)

    def test_showing_the_bar_shrinks_the_canvas_instead_of_covering_it(
        self, app_window, tmp_path
    ) -> None:
        _, win = app_window
        win.resize(1100, 800)
        win.show()
        n = len(win._model._x)
        f = tmp_path / "r.shape"
        f.write_text("".join(f"{i}\t{i / n:.3f}\n" for i in range(1, n + 1)))

        wide = win._view.width()
        win._model.load_reactivity_file(str(f))
        win._panel.set_view_values({"data_overlay": True})
        win.centralWidget().layout().activate()

        assert not win._color_bar.isHidden()
        assert win._view.width() < wide  # the canvas gave up room, it wasn't covered
        assert not win._view.geometry().intersects(win._color_bar.geometry())
