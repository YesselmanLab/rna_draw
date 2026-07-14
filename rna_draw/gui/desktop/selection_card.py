"""`SelectionCard`: the contextual card pinned atop the Stylize panel.

"Selection styling" stops being a foldable section (spec §3) -- it becomes
this card, always in the SAME place at the top of the panel, whose verbs
change with WHAT is selected (`refresh`'s `kind` argument, straight from
`EditorModel.sel_kind`):

    residue -> Fill / Highlight / Clear color / Clear highlights
    pair    -> the symbol picker (`PairStyleSection`, reused -- not rebuilt)
    helix   -> Fill all + the SAME symbol picker (every pair at once) + Highlight
    loop/all -> Fill / Highlight / Clear
    range   -> Fill / Highlight only (the verbs common to every hand-picked member)
    None    -> an empty-state message; the panel's global defaults are what you edit

Honesty note (plan §4): the mockup's residue/pair cards also show "size / show
letter / number it" and "rung color / rung width" -- NONE of those exist as
per-nt/per-pair model state (`EditorModel` has no such band), so they are NOT
offered here; they stay global, in the folded sections.

The card holds no `EditorModel` reference -- it only emits signals;
`StylizeActions` wires them to the model mutations + undo.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from rna_draw.gui.model import Scope

from .breadcrumb import ScopeBreadcrumb
from .pair_style_section import PairStyleSection
from .style_panel import ColorButton

_EMPTY_TEXT = (
    "Nothing selected. Click a base — or a pair rung — on the drawing. "
    "The controls that appear depend on what you picked."
)
_DEFAULT_FILL = "#e5484d"
_DEFAULT_HIGHLIGHT = "#ffd300"


class SelectionCard(QtWidgets.QWidget):
    """The pinned, kind-dependent selection card (NOT a `CollapsibleSection`).

    Signals:
        colorRequested: a "Fill"/"Fill all" apply was clicked; emits the hex.
        highlightRequested: a "Highlight" apply was clicked; emits the hex.
        clearColorRequested: "Clear color" clicked (residue kind only).
        clearHighlightsRequested: "Clear highlights" clicked (residue), or
            "Clear" (loop/all -- emitted alongside `clearColorRequested`).
        pairSymbolRequested: a pair-symbol quick pick was clicked
            (``"large" | "auto" | "circle"``).
        lwRequested: the pair picker's "LW…" was clicked.
        scopeChosen: a breadcrumb chip was clicked; emits its `Scope.key`.
    """

    colorRequested = QtCore.Signal(str)
    highlightRequested = QtCore.Signal(str)
    clearColorRequested = QtCore.Signal()
    clearHighlightsRequested = QtCore.Signal()
    pairSymbolRequested = QtCore.Signal(str)
    lwRequested = QtCore.Signal()
    scopeChosen = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("selectionCard")
        self._build_ui()
        self.refresh(None, 0, "", [])

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(10, 9, 10, 10)
        outer.setSpacing(7)

        self._title = QtWidgets.QLabel("Selection")
        self._title.setObjectName("selectionCardTitle")
        outer.addWidget(self._title)

        self.breadcrumb = ScopeBreadcrumb()
        self.breadcrumb.scopeChosen.connect(self.scopeChosen)
        outer.addWidget(self.breadcrumb)

        self._empty_lbl = QtWidgets.QLabel(_EMPTY_TEXT)
        self._empty_lbl.setWordWrap(True)
        self._empty_lbl.setObjectName("selectionCardEmpty")
        outer.addWidget(self._empty_lbl)

        self.pair_picker = PairStyleSection(show_hint=False)
        self.pair_picker.styleSelected.connect(self.pairSymbolRequested)
        self.pair_picker.lwRequested.connect(self.lwRequested)
        # The ONE shared picker's mount LAYOUT per kind ("pair" vs "helix"),
        # keyed so `_mount_pair_picker` never calls the widget's `.layout()`
        # (typed `Optional`) -- populated by `_build_mount_widget` below.
        self._mount_layouts: dict[str, QtWidgets.QVBoxLayout] = {}

        self._residue_widget = self._build_residue_widget()
        self._pair_widget, self._pair_mount = self._build_mount_widget("pair", "Pair symbol")
        self._helix_widget, self._helix_mount = self._build_helix_widget()
        self._loop_all_widget, self._clear_all_btn = self._build_loop_all_widget()
        self._range_widget = self._build_range_widget()
        self._kind_widget: dict[str, QtWidgets.QWidget] = {
            "residue": self._residue_widget,
            "pair": self._pair_widget,
            "helix": self._helix_widget,
            "loop": self._loop_all_widget,
            "all": self._loop_all_widget,
            "range": self._range_widget,
        }
        for widget in (
            self._residue_widget,
            self._pair_widget,
            self._helix_widget,
            self._loop_all_widget,
            self._range_widget,
        ):
            outer.addWidget(widget)

    def _apply_row(
        self, swatch: ColorButton, label: str, signal: QtCore.SignalInstance
    ) -> QtWidgets.QWidget:
        """A swatch + apply-button row wired to emit `signal(swatch.color())`."""
        row = QtWidgets.QWidget()
        lay = QtWidgets.QHBoxLayout(row)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(6)
        btn = QtWidgets.QPushButton(label)
        btn.clicked.connect(lambda: signal.emit(swatch.color()))
        lay.addWidget(swatch)
        lay.addWidget(btn, 1)
        return row

    def _build_residue_widget(self) -> QtWidgets.QWidget:
        widget = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(widget)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)
        self.color_btn = ColorButton(_DEFAULT_FILL)
        col.addWidget(self._apply_row(self.color_btn, "Fill", self.colorRequested))
        self.highlight_btn = ColorButton(_DEFAULT_HIGHLIGHT)
        col.addWidget(self._apply_row(self.highlight_btn, "Highlight", self.highlightRequested))
        clear_row = QtWidgets.QWidget()
        clear_lay = QtWidgets.QHBoxLayout(clear_row)
        clear_lay.setContentsMargins(0, 0, 0, 0)
        clear_lay.setSpacing(6)
        self.clear_color_btn = QtWidgets.QPushButton("Clear color")
        self.clear_color_btn.clicked.connect(self.clearColorRequested.emit)
        self.clear_highlights_btn = QtWidgets.QPushButton("Clear highlights")
        self.clear_highlights_btn.clicked.connect(self.clearHighlightsRequested.emit)
        clear_lay.addWidget(self.clear_color_btn)
        clear_lay.addWidget(self.clear_highlights_btn)
        col.addWidget(clear_row)
        return widget

    def _build_mount_widget(
        self, key: str, label: str
    ) -> tuple[QtWidgets.QWidget, QtWidgets.QWidget]:
        """A `label` header over an empty mount point for `self.pair_picker`.

        Registers the mount's own layout under `key` in `self._mount_layouts`
        (see `_mount_pair_picker`) and returns ``(widget, mount_widget)``.
        """
        widget = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(widget)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(4)
        heading = QtWidgets.QLabel(label)
        heading.setObjectName("selectionCardGroupLabel")
        col.addWidget(heading)
        mount = QtWidgets.QWidget()
        mount_lay = QtWidgets.QVBoxLayout(mount)
        mount_lay.setContentsMargins(0, 0, 0, 0)
        self._mount_layouts[key] = mount_lay
        col.addWidget(mount)
        return widget, mount

    def _build_helix_widget(self) -> tuple[QtWidgets.QWidget, QtWidgets.QWidget]:
        widget = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(widget)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)
        self.helix_fill_btn = ColorButton(_DEFAULT_FILL)
        col.addWidget(self._apply_row(self.helix_fill_btn, "Fill all", self.colorRequested))
        symbols, mount = self._build_mount_widget("helix", "Symbol for all its pairs")
        col.addWidget(symbols)
        self.helix_highlight_btn = ColorButton(_DEFAULT_HIGHLIGHT)
        col.addWidget(
            self._apply_row(self.helix_highlight_btn, "Highlight", self.highlightRequested)
        )
        return widget, mount

    def _build_loop_all_widget(self) -> tuple[QtWidgets.QWidget, QtWidgets.QPushButton]:
        widget = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(widget)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)
        self.loop_all_fill_btn = ColorButton(_DEFAULT_FILL)
        col.addWidget(self._apply_row(self.loop_all_fill_btn, "Fill", self.colorRequested))
        self.loop_all_highlight_btn = ColorButton(_DEFAULT_HIGHLIGHT)
        col.addWidget(
            self._apply_row(self.loop_all_highlight_btn, "Highlight", self.highlightRequested)
        )
        clear_btn = QtWidgets.QPushButton("Clear")
        clear_btn.clicked.connect(self._emit_clear_both)
        col.addWidget(clear_btn)
        return widget, clear_btn

    def _build_range_widget(self) -> QtWidgets.QWidget:
        widget = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(widget)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)
        self.range_fill_btn = ColorButton(_DEFAULT_FILL)
        col.addWidget(self._apply_row(self.range_fill_btn, "Fill", self.colorRequested))
        self.range_highlight_btn = ColorButton(_DEFAULT_HIGHLIGHT)
        col.addWidget(
            self._apply_row(self.range_highlight_btn, "Highlight", self.highlightRequested)
        )
        note = QtWidgets.QLabel(
            "A hand-picked set: only the verbs that apply to every member are offered."
        )
        note.setWordWrap(True)
        note.setObjectName("selectionCardHint")
        col.addWidget(note)
        return widget

    def _emit_clear_both(self) -> None:
        self.clearColorRequested.emit()
        self.clearHighlightsRequested.emit()

    # -- refresh ----------------------------------------------------------

    def refresh(self, kind: str | None, count: int, label: str, path: list[Scope]) -> None:
        """Show the verbs for `kind`, the breadcrumb `path`, and the title.

        Args:
            kind: `EditorModel.sel_kind` (``None`` when nothing is selected).
            count: ``len(sel_indices)`` (informational; unused when `label`
                already carries a count, e.g. the breadcrumb's own labels).
            label: Human-readable selection label (e.g. ``"Residue 20"``,
                ``"3 residues"``); ignored when `kind` is ``None``.
            path: The breadcrumb chips (`EditorModel.scope_path()`).
        """
        has_sel = kind is not None
        self._empty_lbl.setVisible(not has_sel)
        self.breadcrumb.set_path(path)
        self._title.setText(f"Selection · {label}" if has_sel and label else "Selection")
        self._mount_pair_picker(kind)
        for widget in {
            self._residue_widget,
            self._pair_widget,
            self._helix_widget,
            self._loop_all_widget,
            self._range_widget,
        }:
            widget.setVisible(False)
        target = self._kind_widget.get(kind or "")
        if target is not None:
            target.setVisible(True)

    def _mount_pair_picker(self, kind: str | None) -> None:
        """Reparent the ONE shared `pair_picker` into whichever mount is live."""
        key = "helix" if kind == "helix" else "pair"
        self._mount_layouts[key].addWidget(self.pair_picker)


__all__ = ["SelectionCard"]
