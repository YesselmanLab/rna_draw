"""`MainWindow`: toolbar + graphics view + one swapping LEFT control panel.

The window is a thin shell: it owns an `EditorModel`, hands it to the
`RnaGraphicsView`, and reflects the never-silent verdict in the status bar.
The single LEFT dock hosts a `QStackedWidget` of three mode PAGES -- Stylize
(`StylePanel`), Arrange (`ArrangePanel`), Build (`BuildPanel`) -- swapped by
the top-toolbar `ModeSwitch`; there is no separate right Options dock. The
persistent hint keeps the core interaction discoverable at all times.
"""

from __future__ import annotations

import json
from datetime import datetime

from PySide6 import QtCore, QtGui, QtWidgets

from rna_draw.document import Document
from rna_draw.gui.model import DEMO_SEQ, DEMO_SS, PAIR_SYMBOLS, EditorModel, PairSymbol
from rna_draw.gui.model.style import resolved_view
from rna_draw.io_formats import OPEN_FILTER, parse_structure_file
from rna_draw.reactivity import ReactivityError

from .arrange_actions import ArrangeActions
from .arrange_panel import ArrangePanel
from .build_panel import BuildPanel
from .collapsible import CollapsibleSection
from .color_bar import ReactivityColorBar
from .data_overlay import DataOverlaySection
from .floating_selection import FloatingSelectionPanel
from .lw_picker import LwPickerPopover
from .mode_switch import ModeSwitch
from .modes import MODE_META, MODE_ORDER, EditorMode, ModeController, ModeMeta
from .scene_view import RnaGraphicsView
from .selection_styling import SelectionStylingSection
from .style_panel import StylePanel
from .svg_export import export_scene_svg
from .theme import mode_accent_qss, qss_for


class _LayoutWorker(QtCore.QObject):
    """Runs `EditorModel.from_ss` off the UI thread (pure, touches no Qt).

    Lives on a `QThread`; its `run` slot builds the model and emits either
    `finished` (the model) or `failed` (an error string) back to the main
    thread. `from_ss` is a pure layout computation -- it constructs no Qt
    objects -- so it is safe to run on a worker thread; only the main-thread
    slot (`MainWindow._on_layout_done`) touches the view/model wiring.
    """

    finished = QtCore.Signal(object)
    failed = QtCore.Signal(str)

    def __init__(self, ss: str, seq: str | None) -> None:
        super().__init__()
        self._ss = ss
        self._seq = seq

    @QtCore.Slot()
    def run(self) -> None:
        """Lay out the structure and emit the model (or the error)."""
        try:
            model = EditorModel.from_ss(self._ss, seq=self._seq)
        except Exception as exc:  # keep the app alive on a bad structure
            self.failed.emit(str(exc))
            return
        self.finished.emit(model)


class MainWindow(QtWidgets.QMainWindow):
    """The desktop RNA editor's main window."""

    def __init__(self, ss: str = DEMO_SS, seq: str | None = None) -> None:
        super().__init__()
        self.setWindowTitle("rna_draw -- RNA structure editor")
        self.resize(1000, 760)

        # The demo opens WITH its sequence so letters show on launch; a
        # user-supplied structure with no sequence stays blank.
        if seq is None and ss == DEMO_SS:
            seq = DEMO_SEQ

        self._model: EditorModel | None = None
        # Background-layout state: a threaded `load_ss` keeps the window
        # responsive while `from_ss` runs. `_loading` gates Draw/Open re-entry;
        # `_closing` makes the finished-slot a no-op if the window is torn down
        # mid-load; the thread/worker refs keep them alive until they finish.
        self._loading = False
        self._closing = False
        self._layout_thread: QtCore.QThread | None = None
        self._layout_worker: _LayoutWorker | None = None
        # Widgets/actions disabled while a background layout is in flight.
        self._open_actions: list[QtGui.QAction] = []
        self._draw_btn: QtWidgets.QPushButton | None = None
        # Residue-numbering state, re-applied to every freshly laid-out model.
        self._show_numbers = True
        self._number_interval = 10
        # Path of the currently open `.rnadoc.json` (Save target); None until a
        # document is opened or saved-as.
        self._current_path: str | None = None
        # In-memory version-history snapshots (each a full `Document`), also
        # persisted into a saved file's `extra["versions"]`.
        self._versions: list[Document] = []
        # Reentrancy guard: while the window is syncing panels to a restored
        # model (undo/redo, document load), `load_preset` re-emits
        # `visualChanged` -- this suppresses the style-undo push so a refresh
        # never mangles the undo history.
        self._syncing = False
        # Active chrome theme ("dark" default -- the mockup's default). Applied
        # via `set_theme`, which also pushes canvas/grid colors to the view.
        self._theme_name = "dark"
        # The three-mode shell: which mode is CURRENT (default ARRANGE, D1).
        # Built before `_build_toolbar` so the switch can show it immediately;
        # wired to the mode PAGES once `_build_left_panel` creates them.
        self._mode_controller = ModeController()

        self._view = RnaGraphicsView()
        self.setCentralWidget(self._view)
        self._view.selectionChanged.connect(self._on_selection)
        self._view.overlapChanged.connect(self._on_overlap)

        self._build_toolbar()
        self._build_file_menu()
        self._build_edit_menu()
        self._build_left_panel()
        # Arrange's Move&rotate/Layout-template handlers + arrow-key nudge
        # shortcuts (needs `_view` and `_arrange_panel`, both built above).
        self._arrange_actions = ArrangeActions(self, self._arrange_panel, self._view)
        self._wire_mode_controller()
        self._build_statusbar()
        self._build_floating_panel()
        self._build_lw_picker()

        self.load_ss(ss, seq)

    # -- chrome -------------------------------------------------------------

    def _build_toolbar(self) -> None:
        bar = QtWidgets.QToolBar("Main")
        bar.setMovable(False)
        bar.setIconSize(QtCore.QSize(16, 16))
        self.addToolBar(bar)
        self._toolbar = bar
        self._mount_mode_switch(bar)

        open_act = QtGui.QAction("Open", self)
        open_act.setToolTip(
            "Open a .rnadoc.json document or an RNA structure file "
            "(.dbn, .dot, .ct, .bpseq, .fasta, .txt)"
        )
        open_act.triggered.connect(self._open_file)
        bar.addAction(open_act)
        self._open_actions.append(open_act)

        save_act = QtGui.QAction("Save", self)
        save_act.setToolTip("Save the current drawing as a .rnadoc.json document")
        save_act.triggered.connect(self._save_document)
        bar.addAction(save_act)

        fit_act = QtGui.QAction("Fit", self)
        fit_act.setToolTip("Fit the whole structure in view")
        fit_act.triggered.connect(self._view.fit)
        bar.addAction(fit_act)

        zoom_out_act = QtGui.QAction("−", self)  # minus sign
        zoom_out_act.setToolTip("Zoom out (Ctrl+-)")
        zoom_out_act.setShortcut(QtGui.QKeySequence.StandardKey.ZoomOut)
        zoom_out_act.triggered.connect(self._view.zoom_out)
        bar.addAction(zoom_out_act)

        zoom_in_act = QtGui.QAction("+", self)
        zoom_in_act.setToolTip("Zoom in (Ctrl++)")
        zoom_in_act.setShortcut(QtGui.QKeySequence.StandardKey.ZoomIn)
        zoom_in_act.triggered.connect(self._view.zoom_in)
        bar.addAction(zoom_in_act)

        zoom_sel_act = QtGui.QAction("Zoom to selection", self)
        zoom_sel_act.setToolTip("Zoom to the selected part (Ctrl+E)")
        zoom_sel_act.setShortcut("Ctrl+E")
        zoom_sel_act.triggered.connect(self._zoom_to_selection)
        bar.addAction(zoom_sel_act)

        bar.addSeparator()
        self._toggle_panel_act = QtGui.QAction("Controls", self)
        self._toggle_panel_act.setToolTip("Show/hide the left controls panel")
        self._toggle_panel_act.setCheckable(True)
        self._toggle_panel_act.setChecked(True)
        self._toggle_panel_act.toggled.connect(self._toggle_panel_dock)
        bar.addAction(self._toggle_panel_act)

        # Live dark/light theme toggle (checked == light). Default is dark.
        self._theme_act = QtGui.QAction("Light mode", self)
        self._theme_act.setToolTip("Switch between the dark and light theme")
        self._theme_act.setCheckable(True)
        self._theme_act.setChecked(False)
        self._theme_act.toggled.connect(self._toggle_theme)
        bar.addAction(self._theme_act)

    def _zoom_to_selection(self) -> None:
        """Zoom to the current selection, or hint the user if nothing is selected."""
        if not self._view.zoom_to_selection():
            self.statusBar().showMessage(
                "Select a residue, helix, or motif first to zoom to it.", 3000
            )

    def _mount_mode_switch(self, bar: QtWidgets.QToolBar) -> None:
        """Mount the Stylize/Arrange/Build switch near the toolbar's start.

        Built here (before the mode pages exist) so it is visible immediately;
        `_wire_mode_controller` connects it once the pages + `ModeController`
        are ready.
        """
        self._mode_switch = ModeSwitch()
        self._mode_switch.set_mode(self._mode_controller.current)
        bar.addWidget(self._mode_switch)
        bar.addSeparator()

    def _wire_mode_controller(self) -> None:
        """Connect the switch <-> controller <-> `_apply_mode`, then apply D1."""
        self._mode_switch.modeSelected.connect(self._mode_controller.set_mode)
        self._mode_controller.modeChanged.connect(self._apply_mode)
        self._apply_mode(self._mode_controller.current)

    def _apply_mode(self, mode: EditorMode) -> None:
        """Push `mode`'s interaction spec + panel page + switch sync (D1-D6)."""
        meta = MODE_META[mode]
        opts = self._options_panel.options()
        opts.allow_rotate = meta.allow_rotate
        opts.allow_box_select = meta.allow_box_select
        opts.allow_residue_drag = meta.allow_residue_drag
        opts.select_for_style_only = meta.select_for_style_only
        opts.allow_pair_select = meta.allow_pair_select
        opts.unified_select = meta.unified_select
        opts.granularity = self._arrange_panel.granularity()
        self._view.set_options(opts)
        self._stack.setCurrentIndex(MODE_ORDER.index(mode))
        self._mode_switch.set_mode(mode)
        self._update_dock_header(meta)
        if hasattr(self, "_mode_status_lbl"):
            self._update_mode_status_label(meta)
        if hasattr(self, "_hint_label"):
            # The persistent hint must describe only what THIS mode allows --
            # Stylize's click is select-for-style, so it must not say "drag to
            # rotate". Tinted in the mode's accent like the rest of the chrome.
            self._hint_label.setText(meta.hint)
            self._hint_label.setStyleSheet(f"color: {meta.accent};")
        if mode is EditorMode.STYLIZE and hasattr(self, "_sel_readout"):
            # D3: the selection survives the switch -- refresh the (possibly
            # stale) styling readout/enablement for the newly-shown page.
            self._update_selection_styling()
        if mode is not EditorMode.STYLIZE and hasattr(self, "_lw_picker"):
            self._lw_picker.hide()
        self.set_theme(self._theme_name)  # re-tint accent-following controls

    def _build_file_menu(self) -> None:
        """The File menu: Open / Save / Save As over the `.rnadoc` document layer."""
        menu = self.menuBar().addMenu("&File")

        open_act = QtGui.QAction("&Open...", self)
        open_act.setShortcut(QtGui.QKeySequence.StandardKey.Open)
        open_act.triggered.connect(self._open_file)
        menu.addAction(open_act)
        self._open_actions.append(open_act)

        menu.addSeparator()

        save_act = QtGui.QAction("&Save", self)
        save_act.setShortcut(QtGui.QKeySequence.StandardKey.Save)
        save_act.triggered.connect(self._save_document)
        menu.addAction(save_act)

        save_as_act = QtGui.QAction("Save &As...", self)
        save_as_act.setShortcut(QtGui.QKeySequence.StandardKey.SaveAs)
        save_as_act.triggered.connect(self._save_document_as)
        menu.addAction(save_as_act)

        menu.addSeparator()

        export_svg_act = QtGui.QAction("Export as &SVG...", self)
        export_svg_act.setToolTip("Export the drawing as a vector SVG figure")
        export_svg_act.triggered.connect(self._export_svg)
        menu.addAction(export_svg_act)

    def _export_svg(self) -> None:
        """Prompt for a path and export the current drawing as a vector SVG."""
        if self._model is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export as SVG", "drawing.svg", "SVG image (*.svg)"
        )
        if not path:
            return
        if not path.lower().endswith(".svg"):
            path += ".svg"
        try:
            export_scene_svg(self._model.scene(), path)
        except (OSError, ValueError) as exc:
            self._overlap_label.setText(f"SVG export failed: {exc}")
            return
        self.statusBar().showMessage(f"Exported {path}", 4000)

    def _build_edit_menu(self) -> None:
        """The Edit menu: Undo / Redo over the model's full-state history.

        Undo is Cmd+Z (Mac) / Ctrl+Z (Windows); Redo is Cmd+Shift+Z / Ctrl+Y,
        both via the platform-standard key sequences. The actions are also put
        on the main toolbar and are enabled/disabled from `can_undo`/`can_redo`
        (refreshed after every edit and every undo/redo).
        """
        menu = self.menuBar().addMenu("&Edit")

        self._undo_act = QtGui.QAction("&Undo", self)
        self._undo_act.setShortcut(QtGui.QKeySequence.StandardKey.Undo)
        self._undo_act.setToolTip("Undo the last change")
        self._undo_act.triggered.connect(self._on_undo)
        self._undo_act.setEnabled(False)
        menu.addAction(self._undo_act)

        self._redo_act = QtGui.QAction("&Redo", self)
        self._redo_act.setShortcut(QtGui.QKeySequence.StandardKey.Redo)
        self._redo_act.setToolTip("Redo the last undone change")
        self._redo_act.triggered.connect(self._on_redo)
        self._redo_act.setEnabled(False)
        menu.addAction(self._redo_act)

        # Mirror onto the main toolbar (optional convenience).
        self._toolbar.addSeparator()
        self._toolbar.addAction(self._undo_act)
        self._toolbar.addAction(self._redo_act)

    def _build_left_panel(self) -> None:
        """Build the LEFT dock: a header row + a `QStackedWidget` of 3 pages.

        One `QDockWidget` holds a header (mode dot + name + role, see
        `_build_dock_header`) above a stack of the Stylize/Arrange/Build
        pages (`MODE_ORDER`) -- `_apply_mode` swaps `stack.currentIndex`.
        """
        self._build_stylize_page()
        self._build_arrange_page()
        self._build_build_page()
        self._stack = QtWidgets.QStackedWidget()
        pages = {
            EditorMode.STYLIZE: self._panel,
            EditorMode.ARRANGE: self._arrange_panel,
            EditorMode.BUILD: self._build_panel,
        }
        for mode in MODE_ORDER:
            self._stack.addWidget(pages[mode])

        container = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(container)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(0)
        col.addWidget(self._build_dock_header())
        col.addWidget(self._stack, 1)

        self._dock = QtWidgets.QDockWidget("Controls", self)
        self._dock.setObjectName("controlsDock")
        self._dock.setAllowedAreas(
            QtCore.Qt.DockWidgetArea.LeftDockWidgetArea
            | QtCore.Qt.DockWidgetArea.RightDockWidgetArea
        )
        self._dock.setWidget(container)
        # A comfortable min width so combos ("res_type"/"paired") never clip.
        self._dock.setMinimumWidth(300)
        self.addDockWidget(QtCore.Qt.DockWidgetArea.LeftDockWidgetArea, self._dock)
        self._dock.visibilityChanged.connect(lambda vis: self._toggle_panel_act.setChecked(vis))

        self._view_menu = self.menuBar().addMenu("&View")
        self._view_menu.addAction(self._dock.toggleViewAction())
        self._view_menu.addSeparator()
        self._view_menu.addAction(self._theme_act)

    def _build_dock_header(self) -> QtWidgets.QWidget:
        """A small header row above the pages: mode dot + name + role label."""
        header = QtWidgets.QWidget()
        header.setObjectName("modeHeader")
        row = QtWidgets.QHBoxLayout(header)
        row.setContentsMargins(14, 11, 14, 11)
        row.setSpacing(8)
        self._mode_dot = QtWidgets.QLabel()
        self._mode_dot.setFixedSize(9, 9)
        self._mode_name_lbl = QtWidgets.QLabel()
        name_font = QtGui.QFont(self._mode_name_lbl.font())
        name_font.setPointSizeF(name_font.pointSizeF() * 1.04)
        name_font.setWeight(QtGui.QFont.Weight.Bold)
        self._mode_name_lbl.setFont(name_font)
        self._mode_role_lbl = QtWidgets.QLabel()
        self._mode_role_lbl.setStyleSheet("color:#6b756f; font-size:10px; letter-spacing:1px;")
        row.addWidget(self._mode_dot)
        row.addWidget(self._mode_name_lbl)
        row.addStretch(1)
        row.addWidget(self._mode_role_lbl)
        return header

    def _update_dock_header(self, meta: ModeMeta) -> None:
        """Refresh the dock header's dot/name/role for the CURRENT mode."""
        self._mode_dot.setStyleSheet(f"background:{meta.accent}; border-radius:4px;")
        self._mode_name_lbl.setText(meta.title)
        self._mode_role_lbl.setText(meta.role.upper())

    def _build_stylize_page(self) -> None:
        """The Stylize page: the existing `StylePanel` + injected sections.

        D3: selection STYLING (color/highlight) lives here, not Arrange, so
        the flow "select in Arrange -> switch to Stylize -> color it" works
        without the selection ever being cleared on a mode switch.
        """
        self._panel = StylePanel()
        self._stylize_panel = self._panel
        self._build_selection_styling_section()
        self._build_numbering_section()
        self._build_data_overlay_section()
        self._panel.visualChanged.connect(self._on_style_visual)
        self._panel.relayoutRequested.connect(self._on_style_relayout)

    def _build_arrange_page(self) -> None:
        """The Arrange page: selection scope, editing toggles, versions."""
        self._arrange_panel = ArrangePanel()
        self._options_panel = self._arrange_panel.options_panel
        self._gran_combo = self._arrange_panel.gran_combo
        self._versions_list = self._arrange_panel.versions_list
        self._options_panel.optionsChanged.connect(self._on_options_changed)
        self._arrange_panel.granularityChanged.connect(self._on_granularity)
        self._arrange_panel.snapshot_btn.clicked.connect(self._take_snapshot)
        self._arrange_panel.versions_list.itemDoubleClicked.connect(self._restore_version_item)
        self._arrange_panel.restore_btn.clicked.connect(self._restore_selected_version)

    def _build_build_page(self) -> None:
        """The Build page: the real Structure & Sequence input + stubs."""
        self._build_panel = BuildPanel()
        self._ss_edit = self._build_panel.ss_edit
        self._seq_edit = self._build_panel.seq_edit
        self._draw_btn = self._build_panel.draw_btn
        self._build_panel.drawRequested.connect(self._draw_from_edit)

    def _on_granularity(self, text: str) -> None:
        """Adopt a selection granularity and push it to the view (visual only)."""
        opts = self._options_panel.options()
        opts.granularity = text.strip().lower()
        self._view.set_options(opts)

    def _build_numbering_section(self) -> None:
        """VARNA-style residue numbering controls (drive the model's scene numbers)."""
        section = CollapsibleSection("Numbering", expanded=False)
        row = QtWidgets.QWidget()
        num_lay = QtWidgets.QHBoxLayout(row)
        num_lay.setContentsMargins(0, 0, 0, 0)
        num_lay.setSpacing(6)
        self._numbers_cb = QtWidgets.QCheckBox("Show residue numbers")
        self._numbers_cb.setChecked(self._show_numbers)
        self._numbers_cb.toggled.connect(self._on_numbering_changed)
        num_lay.addWidget(self._numbers_cb)
        num_lay.addStretch(1)
        num_lay.addWidget(QtWidgets.QLabel("every"))
        self._number_interval_sp = QtWidgets.QSpinBox()
        self._number_interval_sp.setRange(1, 100)
        self._number_interval_sp.setValue(self._number_interval)
        self._number_interval_sp.valueChanged.connect(self._on_numbering_changed)
        num_lay.addWidget(self._number_interval_sp)
        num_lay.addWidget(QtWidgets.QLabel("nt"))
        col = QtWidgets.QVBoxLayout()
        col.setContentsMargins(6, 4, 6, 8)
        col.addWidget(row)
        section.set_content_layout(col)
        self._panel.add_section_bottom(section)

    def _build_data_overlay_section(self) -> None:
        """ "Data / SHAPE overlay": load/toggle/tune a reactivity overlay.

        The LOADER (`rna_draw.reactivity`) is the actual feature; this just
        wires the widget's signals to the model + the existing
        `visualChanged` -> `set_style` -> `_recompute_colors` restyle path
        (no new signal plumbing, per the plan).
        """
        self._data_overlay = DataOverlaySection()
        self._data_overlay.loadRequested.connect(self._on_load_reactivity)
        self._data_overlay.viewChanged.connect(self._panel.set_view_values)
        section = CollapsibleSection("Data / SHAPE overlay", expanded=False)
        section.add_widget(self._data_overlay)
        self._panel.add_section_bottom(section)

    def _on_load_reactivity(self, path: str) -> None:
        """ "Load…" clicked: parse+align via the model (all-or-nothing).

        A mismatch (wrong length, ambiguous/wrong base, a sequence
        disagreement, ...) shows a dialog and changes NOTHING -- never a
        partial load.
        """
        if self._model is None:
            return
        try:
            note = self._model.load_reactivity_file(path)
        except ReactivityError as exc:
            QtWidgets.QMessageBox.warning(self, "Could not load reactivity data", str(exc))
            return
        self._refresh_data_overlay_section()
        self._data_overlay.overlay_cb.setChecked(True)
        summary = self._model.reactivity_summary
        covered, total = (summary["covered"], summary["total"]) if summary else (0, 0)
        self.statusBar().showMessage(note or f"Loaded {covered}/{total} residues", 8000)

    def _refresh_data_overlay_section(self) -> None:
        """Sync the Data-overlay section's status/legend to the model's reactivity.

        `EditorModel.reactivity_summary` is `None` whenever nothing is
        loaded OR (B2) the loaded values no longer fit the live structure --
        either way the section falls back to "no data loaded" rather than
        show a stale readout.
        """
        summary = self._model.reactivity_summary if self._model is not None else None
        if summary is None:
            self._data_overlay.set_loaded(False, "")
            self._refresh_color_bar(None)
            return
        name = summary["source"].rsplit("/", 1)[-1]
        status = f"{name} -- {summary['covered']}/{summary['total']} residues covered"
        self._data_overlay.set_loaded(True, status)
        if summary["vmin"] is not None and summary["vmax"] is not None:
            self._data_overlay.set_range(summary["vmin"], summary["vmax"])
        self._refresh_color_bar(summary)

    def _refresh_color_bar(self, summary: dict | None) -> None:
        """Show/sync the canvas-side reactivity legend, or hide it.

        Visible ONLY when an overlay is actually being drawn -- data loaded AND
        the overlay toggle on -- otherwise the legend would describe colors that
        nothing on the canvas is using. The clamp shown is the RESOLVED one: the
        user's vmin/vmax when set, else the data's own range (which is exactly
        what the colorer normalizes against).
        """
        if self._model is None or summary is None:
            self._color_bar.hide()
            return
        view = resolved_view(self._model.preset)
        if not view.get("data_overlay"):
            self._color_bar.hide()
            return
        vmin = view.get("data_vmin")
        vmax = view.get("data_vmax")
        vmin = summary["vmin"] if vmin is None else vmin
        vmax = summary["vmax"] if vmax is None else vmax
        if vmin is None or vmax is None:
            self._color_bar.hide()
            return
        self._color_bar.set_scale(str(view.get("data_palette", "Reds")), vmin, vmax)
        self._color_bar.show()

    def _build_selection_styling_section(self) -> None:
        """Per-region styling: recolor the selection or add a highlight halo.

        Enabled only when a selection exists (any granularity). Purely
        visual -- no geometry moves, so the never-silent contract is
        untouched. The widgets live in `SelectionStylingSection`; this just
        wires its signals to the model-mutating handlers below.
        """
        self._selstyle = SelectionStylingSection()
        self._sel_readout = self._selstyle.readout
        self._sel_apply_widgets = self._selstyle.apply_widgets
        self._sel_color_btn = self._selstyle.color_btn
        self._sel_highlight_btn = self._selstyle.highlight_btn
        self._selstyle.colorRequested.connect(self._apply_selection_color)
        self._selstyle.highlightRequested.connect(self._apply_selection_highlight)
        self._selstyle.clearColorRequested.connect(self._on_clear_color)
        self._selstyle.clearHighlightsRequested.connect(self._on_clear_highlights)

        section = CollapsibleSection("Selection styling", expanded=False)
        section.add_widget(self._selstyle)
        self._panel.add_section_bottom(section)
        self._update_selection_styling()

    def _update_selection_styling(self) -> None:
        """Refresh the Selection-styling readout + enablement from the model."""
        has_sel = bool(self._model is not None and self._model.sel_indices)
        n = len(self._model.sel_indices) if has_sel else 0
        kind = (self._model.sel_kind or "selection") if has_sel else ""
        self._selstyle.refresh(has_sel, n, kind)

    def _apply_selection_color(self, hex_color: str) -> None:
        """Recolor the selection (push_undo + model + restyle). Undoable, visual.

        Shared by the left "Selection styling" section and the floating popover
        so both routes are identical and coalesce to one undo entry per action.
        """
        if self._model is None:
            return
        self._model.push_undo()
        self._model.apply_color_to_selection(hex_color)
        self._view.restyle()
        self._sync_edit_actions()

    def _apply_selection_highlight(self, hex_color: str) -> None:
        """Add a highlight halo over the selection (push_undo + model + restyle)."""
        if self._model is None:
            return
        self._model.push_undo()
        self._model.highlight_selection(hex_color)
        self._view.restyle()
        self._sync_edit_actions()

    def _clear_selection_styling(self) -> None:
        """Clear the selection's color override + highlight halos (one undo)."""
        if self._model is None:
            return
        self._model.push_undo()
        self._model.clear_color_on_selection()
        self._model.clear_highlights()
        self._view.restyle()
        self._sync_edit_actions()

    def _on_color_selection(self) -> None:
        """Apply a per-nt color override to the current selection (visual)."""
        self._apply_selection_color(self._sel_color_btn.color())

    def _on_highlight_selection(self) -> None:
        """Add a persistent highlight halo over the current selection (visual)."""
        self._apply_selection_highlight(self._sel_highlight_btn.color())

    def _on_clear_color(self) -> None:
        """Drop color overrides on the current selection (revert to scheme)."""
        if self._model is None:
            return
        self._model.push_undo()
        self._model.clear_color_on_selection()
        self._view.restyle()
        self._sync_edit_actions()

    def _on_clear_highlights(self) -> None:
        """Remove every highlight halo (visual)."""
        if self._model is None:
            return
        self._model.push_undo()
        self._model.clear_highlights()
        self._view.restyle()
        self._sync_edit_actions()

    def _toggle_panel_dock(self, on: bool) -> None:
        self._dock.setVisible(on)

    # -- theming ------------------------------------------------------------

    def set_theme(self, name: str) -> None:
        """Apply the dark or light chrome theme live (default is dark).

        Swaps the QApplication stylesheet, pushes the theme's canvas + dot-grid
        colors into the view, and re-syncs the toggle action. Purely visual --
        no editor behavior, geometry, or overlap logic is touched.
        """
        name = "light" if str(name).lower() == "light" else "dark"
        self._theme_name = name
        app = QtWidgets.QApplication.instance()
        if app is not None:
            accent = MODE_META[self._mode_controller.current].accent
            app.setStyleSheet(qss_for(name) + mode_accent_qss(accent))
        self._view.set_theme(name)
        # Restyle the floating popover + color bar + mode switch to match.
        if hasattr(self, "_color_bar"):
            self._color_bar.apply_theme(name)
        if hasattr(self, "_floating"):
            self._floating.apply_theme(name)
        if hasattr(self, "_lw_picker"):
            self._lw_picker.apply_theme(name)
        if hasattr(self, "_mode_switch"):
            self._mode_switch.apply_theme(name)
        # Keep the toggle in sync without re-triggering `_toggle_theme`.
        if hasattr(self, "_theme_act"):
            self._theme_act.blockSignals(True)
            self._theme_act.setChecked(name == "light")
            self._theme_act.setText("Light mode" if name == "dark" else "Dark mode")
            self._theme_act.blockSignals(False)

    def current_theme(self) -> str:
        """The active chrome theme name (``"dark"`` or ``"light"``)."""
        return self._theme_name

    def _toggle_theme(self, to_light: bool) -> None:
        """Toolbar/menu toggle handler: checked == light theme."""
        self.set_theme("light" if to_light else "dark")

    def _on_options_changed(self) -> None:
        """A behavior toggle flipped: re-read options + refresh (visual only)."""
        self._view.set_options(self._options_panel.options())

    def _on_numbering_changed(self, *_args) -> None:
        """Residue-numbering toggle/interval changed: re-apply to the model (visual)."""
        self._show_numbers = self._numbers_cb.isChecked()
        self._number_interval = int(self._number_interval_sp.value())
        if self._model is not None:
            self._model.set_numbering(self._show_numbers, self._number_interval)
            self._view.restyle()

    def _build_statusbar(self) -> None:
        sb = self.statusBar()
        # The mode chip + hint are seeded from the CURRENT mode (the status bar
        # is built after `_apply_mode` has already run once), then kept in sync
        # by `_apply_mode` on every switch.
        meta = MODE_META[self._mode_controller.current]
        self._mode_status_lbl = QtWidgets.QLabel("")
        self._engine_label = QtWidgets.QLabel("")
        self._overlap_label = QtWidgets.QLabel("")
        self._hint_label = QtWidgets.QLabel(meta.hint)
        self._hint_label.setStyleSheet(f"color: {meta.accent};")
        sb.addWidget(self._mode_status_lbl)
        sb.addWidget(self._engine_label)
        sb.addWidget(self._overlap_label)
        sb.addPermanentWidget(self._hint_label)
        self._update_mode_status_label(MODE_META[self._mode_controller.current])

    def _update_mode_status_label(self, meta: ModeMeta) -> None:
        """Refresh the status bar's leading MODE NAME chip (bold, mode-colored)."""
        self._mode_status_lbl.setText(meta.title)
        self._mode_status_lbl.setStyleSheet(f"color:{meta.accent}; font-weight:700;")

    def _build_floating_panel(self) -> None:
        """A contextual popover floating over the canvas next to a selection.

        Lives as a child of the view's viewport so it hovers over the drawing.
        Its actions reuse the SAME model calls + undo the left "Selection
        styling" section uses, so the two entry points stay consistent. Shown /
        positioned / hidden from `_update_floating_panel` on selection change,
        and repositioned on pan/zoom (scrollbar moves).
        """
        # The reactivity legend lives over the canvas's right edge, and is shown
        # only while an overlay is actually drawn (`_refresh_color_bar`).
        self._color_bar = ReactivityColorBar(self._view.viewport())
        self._color_bar.apply_theme(self._theme_name)

        self._floating = FloatingSelectionPanel(self._view.viewport())
        self._floating.apply_theme(self._theme_name)
        self._floating.colorRequested.connect(self._apply_selection_color)
        self._floating.highlightRequested.connect(self._apply_selection_highlight)
        self._floating.clearRequested.connect(self._clear_selection_styling)
        self._floating.closed.connect(self._floating.hide)
        # Reposition (only while visible) as the canvas pans/zooms.
        self._view.horizontalScrollBar().valueChanged.connect(self._reposition_floating)
        self._view.verticalScrollBar().valueChanged.connect(self._reposition_floating)

    def _update_floating_panel(self) -> None:
        """Show + position the popover near a live selection, or hide it."""
        if not hasattr(self, "_floating"):
            return
        if self._model is not None and self._model.sel_indices:
            self._floating.set_selection(self._model.sel_kind, self._model.sel_indices)
            rect = self._view.selection_view_rect()
            if rect is not None:
                self._floating.place_near(rect, self._view.viewport().rect())
            self._floating.show()
            self._floating.raise_()
        else:
            self._floating.hide()

    def _reposition_floating(self) -> None:
        """Re-anchor the popover to the current selection's viewport bbox."""
        if not hasattr(self, "_floating") or not self._floating.isVisible():
            return
        rect = self._view.selection_view_rect()
        if rect is not None:
            self._floating.place_near(rect, self._view.viewport().rect())

    def _build_lw_picker(self) -> None:
        """The full Leontis-Westhof symbol popover, pinned top-right of the canvas."""
        self._lw_picker = LwPickerPopover(self._view.viewport())
        self._lw_picker.apply_theme(self._theme_name)
        self._lw_picker.symbolChosen.connect(self._on_lw_symbol)
        self._lw_picker.clearRequested.connect(self._on_lw_clear)
        self._lw_picker.closed.connect(self._lw_picker.hide)
        self._panel.lwRequested.connect(self._toggle_lw_picker)
        self._view.pairSelected.connect(self._on_pair_selected)
        self._view.horizontalScrollBar().valueChanged.connect(self._reposition_lw_picker)
        self._view.verticalScrollBar().valueChanged.connect(self._reposition_lw_picker)

    def _toggle_lw_picker(self) -> None:
        """ "LW…" clicked: show (positioned + synced) or hide the popover."""
        if self._lw_picker.isVisible():
            self._lw_picker.hide()
            return
        self._sync_lw_picker()
        self._lw_picker.place_top_right(self._view.viewport().rect())
        self._lw_picker.show()
        self._lw_picker.raise_()

    def _reposition_lw_picker(self) -> None:
        """Re-pin the popover top-right as the canvas pans/zooms (while visible)."""
        if not hasattr(self, "_lw_picker") or not self._lw_picker.isVisible():
            return
        self._lw_picker.place_top_right(self._view.viewport().rect())

    def _on_pair_selected(self, _pair: object) -> None:
        """A pair was (de)selected on the canvas: retarget the popover if open."""
        if self._lw_picker.isVisible():
            self._sync_lw_picker()

    def _sync_lw_picker(self) -> None:
        """Refresh the popover's "Assigning to: ..." line + document-default row."""
        if self._model is None:
            return
        view = resolved_view(self._model.preset)
        self._lw_picker.sync_default(str(view.get("pair_lw_default", "ww_cis")))
        pair = self._model.sel_pair
        if pair is not None:
            self._lw_picker.set_target("pair", f"Pair {pair[0] + 1}·{pair[1] + 1}")
        elif self._model.pairs_in_selection():
            n = len(self._model.pairs_in_selection())
            self._lw_picker.set_target("selection", f"{n} pair(s) in selection")
        else:
            self._lw_picker.set_target("default", "Default (all pairs)")

    def _on_lw_symbol(self, key: str) -> None:
        """A popover row was clicked: annotate the selected pair(s), or set the default."""
        if self._model is None:
            return
        self._model.push_undo()
        label = PAIR_SYMBOLS[PairSymbol(key)].label
        pair = self._model.sel_pair
        if pair is not None or self._model.pairs_in_selection():
            self._model.set_pair_symbol_on_selection(key)
            target = f"Pair {pair[0] + 1}·{pair[1] + 1}" if pair else "Selection"
        else:
            self._panel.set_view_values({"pair_style": "lw", "pair_lw_default": key})
            self._panel._pair_style_section.set_style("lw")
            target = "Default"
        self._view.restyle()
        self._sync_lw_picker()
        self.statusBar().showMessage(f"{target} → {label} (manual annotation)", 6000)
        self._sync_edit_actions()

    def _on_lw_clear(self) -> None:
        """Footer "Clear": drop the selected pair(s)' override, or reset the default."""
        if self._model is None:
            return
        self._model.push_undo()
        pair = self._model.sel_pair
        if pair is not None:
            self._model.clear_pair_symbol(*pair)
        elif self._model.pairs_in_selection():
            for lo, hi in self._model.pairs_in_selection():
                self._model.clear_pair_symbol(lo, hi)
        else:
            self._panel.set_view_values({"pair_style": "auto"})
            self._panel._pair_style_section.set_style("auto")
        self._view.restyle()
        self._sync_lw_picker()
        self.statusBar().showMessage("Cleared -- back to Auto", 4000)
        self._sync_edit_actions()

    # -- actions ------------------------------------------------------------

    def load_ss(self, ss: str, seq: str | None = None, threaded: bool = False) -> None:
        """Lay out `ss` and render it, or show the error in the status bar.

        Args:
            ss: Dot-bracket structure to lay out.
            seq: Optional sequence for per-nt labels.
            threaded: When True, run `EditorModel.from_ss` on a background
                `QThread` so a large structure never freezes the window; the
                model is adopted on the main thread when the worker finishes.
                When False (the default -- construction, the returnPressed
                quick path, and headless tests), lay out synchronously.
        """
        if threaded:
            self._load_ss_threaded(ss, seq)
            return
        try:
            model = EditorModel.from_ss(ss, seq=seq)
        except Exception as exc:  # keep the app alive on a bad structure
            self._overlap_label.setText(f"Could not lay out structure: {exc}")
            return
        self._apply_model(model, ss, seq)

    def _apply_model(self, model: EditorModel, ss: str, seq: str | None) -> None:
        """Adopt a freshly laid-out model into the view (main thread only)."""
        # A fresh `from_ss` model never carries reactivity over on its own,
        # but the panel's SECTION widget is a separate, persistent object --
        # it must be told the structure changed too (same misalignment bug
        # by another door otherwise, plan B2).
        had_reactivity = self._model is not None and self._model.reactivity_summary is not None
        # carry the current panel styling + numbering onto the fresh model
        model.set_style(self._panel.preset())
        model.set_numbering(self._show_numbers, self._number_interval)
        self._model = model
        self._ss_edit.setText(ss)
        self._seq_edit.setText(seq or "")
        self._view.set_model(model)
        self._engine_label.setText(f"{len(ss)} nt  |  engine: {model.engine_name}")
        self._on_overlap(model.flagged, len(model.scene()["overlaps"]))
        self._refresh_data_overlay_section()
        if had_reactivity:
            self.statusBar().showMessage("reactivity overlay cleared (structure changed)", 6000)

    def _load_ss_threaded(self, ss: str, seq: str | None) -> None:
        """Lay `ss` out on a background thread, keeping the window responsive."""
        if self._loading:
            # A load is already in flight; ignore the re-entry rather than
            # racing two layouts onto the view.
            return
        self._loading = True
        self._set_loading_ui(True, len(ss))
        thread = QtCore.QThread(self)
        worker = _LayoutWorker(ss, seq)
        worker.moveToThread(thread)
        thread.started.connect(worker.run)
        worker.finished.connect(lambda m: self._on_layout_done(m, ss, seq))
        worker.failed.connect(self._on_layout_failed)
        worker.finished.connect(thread.quit)
        worker.failed.connect(thread.quit)
        # Drop our refs BEFORE the deleteLater frees the C++ objects, so a
        # later `closeEvent` never touches a dangling QThread wrapper.
        thread.finished.connect(self._on_layout_thread_finished)
        thread.finished.connect(worker.deleteLater)
        thread.finished.connect(thread.deleteLater)
        # Keep strong refs so neither is GC'd before the thread finishes.
        self._layout_thread = thread
        self._layout_worker = worker
        thread.start()

    def _on_layout_thread_finished(self) -> None:
        """Release the finished thread/worker refs (they self-delete next)."""
        self._layout_thread = None
        self._layout_worker = None

    def _set_loading_ui(self, loading: bool, n: int = 0) -> None:
        """Toggle the busy cursor, status hint, and Draw/Open re-entry lock."""
        if loading:
            QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
            self._overlap_label.setText(f"Laying out {n} nt…")
        else:
            QtWidgets.QApplication.restoreOverrideCursor()
        for act in self._open_actions:
            act.setEnabled(not loading)
        if self._draw_btn is not None:
            self._draw_btn.setEnabled(not loading)
        self._ss_edit.setEnabled(not loading)
        self._seq_edit.setEnabled(not loading)

    def _on_layout_done(self, model: EditorModel, ss: str, seq: str | None) -> None:
        """Main-thread slot: adopt the worker's model + re-enable input."""
        self._loading = False
        if self._closing:
            return
        self._set_loading_ui(False)
        self._apply_model(model, ss, seq)

    def _on_layout_failed(self, message: str) -> None:
        """Main-thread slot: surface the layout error + re-enable input."""
        self._loading = False
        if self._closing:
            return
        self._set_loading_ui(False)
        self._overlap_label.setText(f"Could not lay out structure: {message}")

    def closeEvent(self, event: QtGui.QCloseEvent) -> None:
        """Guard against a background layout finishing after teardown."""
        self._closing = True
        if self._layout_thread is not None and self._layout_thread.isRunning():
            self._layout_thread.quit()
            self._layout_thread.wait(5000)
        super().closeEvent(event)

    def _draw_from_edit(self, threaded: bool = False) -> None:
        """Apply BOTH the Structure and Sequence fields via a fresh layout.

        The Draw button passes `threaded=True` (background layout, no freeze);
        returnPressed and direct calls stay synchronous.
        """
        ss = self._ss_edit.text().strip()
        if not ss:
            return
        seq = self._seq_edit.text().strip() or None
        self.load_ss(ss, seq, threaded=threaded)

    def _apply_sequence(self) -> None:
        """Relabel the current drawing from the Sequence field (no re-layout, no move)."""
        if self._model is None:
            return
        self._model.push_undo()
        note = self._model.set_sequence(self._seq_edit.text())
        self._view.restyle()
        self._sync_edit_actions()
        if note:
            self.statusBar().showMessage(note, 6000)

    def _open_file(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Open", "", OPEN_FILTER)
        if not path:
            return
        if path.endswith(".rnadoc.json") or path.endswith(".rnadoc"):
            self._open_document(path)
            return
        try:
            ss, seq, _name = parse_structure_file(path)
        except (OSError, ValueError) as exc:
            self._overlap_label.setText(f"Could not read structure: {exc}")
            return
        # Opened structures can be large; lay out off the UI thread.
        self.load_ss(ss, seq, threaded=True)

    # -- documents (.rnadoc.json) -------------------------------------------

    def _open_document(self, path: str) -> None:
        """Load a `.rnadoc.json`, restore its layout+style+version history."""
        try:
            doc = Document.load(path)
        except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
            self._overlap_label.setText(f"Could not load document: {exc}")
            return
        self._load_document(doc)
        self._current_path = path
        self._restore_versions_from_doc(doc)

    def _load_document(self, doc: Document, undoable: bool = False) -> None:
        """Adopt `doc` into the model + view (never-silent gate re-run).

        The stored coordinates are re-validated live; an overlapping layout is
        surfaced flagged (status message) rather than drawn silently clean.

        Args:
            doc: The document to adopt.
            undoable: When True and a model already exists, adopt IN PLACE after
                recording an undo point, so a version restore / re-load can be
                undone. When False (a brand-new document), build a fresh model
                and reset the history (a new document starts a fresh timeline).
        """
        try:
            if undoable and self._model is not None:
                self._model.push_undo()
                self._model._adopt_document(doc)
                model = self._model
            else:
                model = EditorModel.from_document(doc)
                model.reset_history()
        except Exception as exc:  # keep the app alive on a malformed document
            self._overlap_label.setText(f"Could not restore document: {exc}")
            return
        model.set_numbering(self._show_numbers, self._number_interval)
        self._model = model
        self._syncing = True
        try:
            self._ss_edit.setText(model._ss or "")
            self._seq_edit.setText(model._seq or "")
            self._view.set_model(model)
            # Adopt the document's style into the panel (so the controls reflect
            # it and stay bound to the same preset the model draws with).
            self._panel.load_preset(model.preset)
        finally:
            self._syncing = False
        self._refresh_engine_label()
        self._on_overlap(model.flagged, len(model.scene()["overlaps"]))
        self._refresh_data_overlay_section()
        if model.load_note:
            self.statusBar().showMessage(model.load_note, 8000)

    def _save_document(self) -> None:
        """Save to the current path, or prompt for one on first save."""
        if self._current_path:
            self._write_document(self._current_path)
        else:
            self._save_document_as()

    def _save_document_as(self) -> None:
        """Prompt for a path and save the drawing (+ version history) there."""
        if self._model is None:
            return
        path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save RNA document", "drawing.rnadoc.json", "RNA documents (*.rnadoc.json)"
        )
        if not path:
            return
        if not (path.endswith(".rnadoc.json") or path.endswith(".rnadoc")):
            path += ".rnadoc.json"
        self._current_path = path
        self._write_document(path)

    def _write_document(self, path: str) -> None:
        """Serialize the live model (+ snapshot history) to `path`."""
        if self._model is None:
            return
        doc = self._model.to_document()
        doc.extra["versions"] = [snap.to_dict() for snap in self._versions]
        try:
            doc.save(path)
        except OSError as exc:
            self._overlap_label.setText(f"Could not save: {exc}")
            return
        self.statusBar().showMessage(f"Saved {path}", 4000)

    # -- version history ----------------------------------------------------

    def _take_snapshot(self, _checked: bool = False, name: str | None = None) -> None:
        """Capture the current editor state as a named version snapshot."""
        if self._model is None:
            return
        if not name:
            name = f"v{len(self._versions) + 1} - {datetime.now():%H:%M:%S}"
        self._versions.append(self._model.to_document(name=name))
        self._versions_list.addItem(name)

    def _restore_version_item(self, item: QtWidgets.QListWidgetItem) -> None:
        self._restore_version(self._versions_list.row(item))

    def _restore_selected_version(self) -> None:
        self._restore_version(self._versions_list.currentRow())

    def _restore_version(self, row: int) -> None:
        """Load the snapshot at `row` back into the model (never-silent gate).

        Undoable: a version restore records an undo point so it can be reverted.
        """
        if 0 <= row < len(self._versions):
            self._load_document(self._versions[row], undoable=True)

    def _restore_versions_from_doc(self, doc: Document) -> None:
        """Rebuild the snapshot list from a loaded file's `extra["versions"]`."""
        self._versions = []
        self._versions_list.clear()
        for entry in doc.extra.get("versions", []):
            try:
                snap = Document.from_dict(entry)
            except (KeyError, TypeError, ValueError):
                continue
            name = snap.extra.get("name") or f"v{len(self._versions) + 1}"
            self._versions.append(snap)
            self._versions_list.addItem(str(name))

    # -- style editor -------------------------------------------------------

    def _on_style_visual(self) -> None:
        """A live-visual style change: restyle the canvas without re-layout.

        Undoable (global style change), UNLESS we are mid-sync restoring a
        model -- `load_preset` re-emits `visualChanged` and that must not push
        a fresh undo entry over the state we are restoring.
        """
        if self._model is None:
            return
        if not self._syncing:
            self._model.push_undo()
        self._model.set_style(self._panel.preset())
        self._view.restyle()
        # The overlay toggle / palette / clamp all live in the style preset, so
        # the canvas legend has to follow a visual change too.
        self._refresh_color_bar(self._model.reactivity_summary)
        if not self._syncing:
            self._sync_edit_actions()

    def _on_style_relayout(self) -> None:
        """Apply staged geometry (node_r/spacing): re-run layout + re-check."""
        if self._model is None:
            return
        self._model.push_undo()
        result = self._model.relayout(self._panel.preset())
        self._view.set_model(self._model)
        self._refresh_engine_label()
        self._on_overlap(result.flagged, len(result.overlaps))

    # -- undo / redo --------------------------------------------------------

    def _on_undo(self) -> None:
        """Undo the last change and fully refresh the view + panels."""
        if self._model is None or not self._model.undo():
            return
        self._refresh_after_history()

    def _on_redo(self) -> None:
        """Redo the last undone change and fully refresh the view + panels."""
        if self._model is None or not self._model.redo():
            return
        self._refresh_after_history()

    def _refresh_after_history(self) -> None:
        """Rebuild the scene and sync every panel to the restored model state.

        Style panel reflects the restored preset, the Structure/Sequence fields
        and selection-styling readout re-sync, the engine/overlap status bar is
        recomputed, and the Undo/Redo actions are re-enabled. The `_syncing`
        guard stops `load_preset`'s `visualChanged` from pushing a spurious
        undo entry.
        """
        model = self._model
        if model is None:
            return
        self._syncing = True
        try:
            self._view.set_model(model)
            self._panel.load_preset(model.preset)
            self._ss_edit.setText(model._ss or "")
            self._seq_edit.setText(model._seq or "")
        finally:
            self._syncing = False
        self._update_selection_styling()
        self._update_floating_panel()
        self._refresh_engine_label()
        self._on_overlap(model.flagged, len(model.scene()["overlaps"]))
        self._refresh_data_overlay_section()

    def _refresh_engine_label(self) -> None:
        """Update the status bar's "N nt | engine: X" readout from `_model`."""
        if self._model is None:
            return
        self._engine_label.setText(
            f"{len(self._model.scene()['nucleotides'])} nt  |  engine: {self._model.engine_name}"
        )

    def _sync_edit_actions(self) -> None:
        """Enable/disable Undo/Redo from the model's history depth."""
        has_model = self._model is not None
        if hasattr(self, "_undo_act"):
            self._undo_act.setEnabled(has_model and self._model.can_undo())
            self._redo_act.setEnabled(has_model and self._model.can_redo())

    # -- signals ------------------------------------------------------------

    def _on_selection(self, selection) -> None:
        self._update_selection_styling()
        self._update_floating_panel()
        if selection is None:
            self._overlap_label.setText("No helix selected")
        else:
            self._on_overlap(self._model.flagged, len(self._model.scene()["overlaps"]))
        self._arrange_actions.sync_capabilities()

    def _on_overlap(self, flagged: bool, count: int) -> None:
        if flagged:
            self._overlap_label.setText(f"⚠ {count} overlap(s) flagged")
            self._overlap_label.setStyleSheet("color: #e5484d; font-weight: 600;")
        else:
            self._overlap_label.setText("✓ clean")
            self._overlap_label.setStyleSheet("color: #2ea043; font-weight: 600;")
        # Every committed edit (drag/relayout/move) funnels through here, so
        # keep the Undo/Redo enablement current.
        self._sync_edit_actions()


__all__ = ["MainWindow"]
