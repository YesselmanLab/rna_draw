"""`LwPickerPopover`: the mockup's `lwmenu` -- the full Leontis-Westhof picker.

A frameless, themed card pinned to the canvas's TOP-RIGHT (mockup:
``top:20px; right:16px; width:214px``), modeled on `FloatingSelectionPanel`.
Lists exactly `LW_GROUPS`' rows (4 canonical/wobble + 12 edge-to-edge, verbatim
from the mockup -- no bifurcated/water/single-H-bond section). Carries the
mandatory honest-limit notice (§3 of the plan): this panel must never imply
rna_draw knows an edge or cis/trans it cannot infer from a dot-bracket.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from rna_draw.gui.model import LW_GROUPS, PAIR_SYMBOLS, PairSymbol

from .popover import clamp_near
from .theme import THEMES

_WIDTH = 214
_MAX_LIST_HEIGHT = 340
_MARGIN_TOP = 20
_MARGIN_RIGHT = 16
#: Gap/edge used when anchoring next to a selected pair (mirrors
#: `FloatingSelectionPanel`'s own constants -- see `place_near`).
_GAP = 12
_EDGE = 6

_HONEST_LIMIT_NOTICE = (
    "rna_draw cannot infer the edge or cis/trans from a dot-bracket. What you "
    "pick here is YOUR annotation, not a prediction."
)


class LwPickerPopover(QtWidgets.QFrame):
    """The full Leontis-Westhof symbol picker, pinned top-right of the canvas.

    Signals:
        symbolChosen: emits the clicked row's `PairSymbol` key (str).
        clearRequested: the footer's "Clear -> back to Auto" was clicked.
        closed: the popover was dismissed.
    """

    symbolChosen = QtCore.Signal(str)
    clearRequested = QtCore.Signal()
    closed = QtCore.Signal()

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("lwPicker")
        self.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        self.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
        self.setFixedWidth(_WIDTH)
        self._rows: dict[str, QtWidgets.QToolButton] = {}
        self._build_ui()
        self.apply_theme("dark")
        self.hide()

    # -- construction ---------------------------------------------------

    def _build_ui(self) -> None:
        outer = QtWidgets.QVBoxLayout(self)
        outer.setContentsMargins(11, 10, 11, 10)
        outer.setSpacing(3)

        header = QtWidgets.QLabel("Base-pair symbol · Leontis–Westhof")
        header.setObjectName("lwTitle")
        header.setWordWrap(True)
        outer.addWidget(header)

        sub = QtWidgets.QLabel("Assign per pair (click a pair) or as the default")
        sub.setObjectName("lwSub")
        sub.setWordWrap(True)
        outer.addWidget(sub)

        notice = QtWidgets.QLabel(_HONEST_LIMIT_NOTICE)
        notice.setObjectName("lwNotice")
        notice.setWordWrap(True)
        outer.addWidget(notice)

        self._target_lbl = QtWidgets.QLabel("Default (all pairs)")
        self._target_lbl.setObjectName("lwTarget")
        self._target_lbl.setWordWrap(True)
        outer.addWidget(self._target_lbl)

        outer.addWidget(self._build_scroll_body())

        clear_btn = QtWidgets.QPushButton("Clear → back to Auto")
        clear_btn.clicked.connect(self.clearRequested.emit)
        outer.addWidget(clear_btn)

    def _build_scroll_body(self) -> QtWidgets.QScrollArea:
        """Every `LW_GROUPS` section + row, exactly in the mockup's order."""
        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QtWidgets.QFrame.Shape.NoFrame)
        scroll.setMaximumHeight(_MAX_LIST_HEIGHT)
        body = QtWidgets.QWidget()
        col = QtWidgets.QVBoxLayout(body)
        col.setContentsMargins(0, 4, 0, 4)
        col.setSpacing(1)
        for title, symbols in LW_GROUPS:
            section = QtWidgets.QLabel(title)
            section.setObjectName("lwSection")
            section.setWordWrap(True)
            col.addWidget(section)
            for symbol in symbols:
                col.addWidget(self._row(symbol))
        col.addStretch(1)
        scroll.setWidget(body)
        return scroll

    def _row(self, symbol: PairSymbol) -> QtWidgets.QToolButton:
        """One flat, left-aligned ``glyph  label`` clickable row."""
        entry = PAIR_SYMBOLS[symbol]
        btn = QtWidgets.QToolButton()
        btn.setObjectName("lwRow")
        btn.setToolButtonStyle(QtCore.Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        btn.setText(f"{entry.glyph}  {entry.label}")
        btn.setCheckable(True)
        btn.setAutoRaise(True)
        btn.setSizePolicy(
            QtWidgets.QSizePolicy.Policy.Expanding, QtWidgets.QSizePolicy.Policy.Fixed
        )
        btn.clicked.connect(lambda _checked, key=symbol.value: self.symbolChosen.emit(key))
        self._rows[symbol.value] = btn
        return btn

    # -- public API -----------------------------------------------------

    def set_target(self, kind: str, text: str) -> None:
        """Update the live "Assigning to: ..." readout line.

        Args:
            kind: ``"pair" | "selection" | "default"`` (reserved for a future
                kind-specific accent; unused today).
            text: The readout text (e.g. ``"Pair 8·17"``).
        """
        self._target_lbl.setText(text)

    def sync_default(self, key: str) -> None:
        """Mark the row for the document-default LW symbol as checked."""
        for row_key, btn in self._rows.items():
            btn.setChecked(row_key == key)

    def place_near(self, anchor: QtCore.QRect, viewport: QtCore.QRect) -> None:
        """Anchor the popover next to the SELECTED PAIR's view rect.

        Mirrors `FloatingSelectionPanel.place_near` (same `clamp_near` math)
        so the picker sits by the canvas selection instead of covering
        anything else, and never drifts outside `viewport`.
        """
        self.adjustSize()
        self.move(clamp_near(self.size(), anchor, viewport, _GAP, _EDGE))

    def place_top_right(self, viewport_rect: QtCore.QRect) -> None:
        """Fallback placement (nothing selected): clamped near the top-right.

        Mirrors the mockup's ``top:20px; right:16px``, but -- unlike the
        original unclamped math -- BOTH axes are clamped into `viewport_rect`,
        so a small viewport (or a tall popover) can never push it off-screen.
        Safe to call headlessly.
        """
        self.adjustSize()
        anchor = QtCore.QRect(
            viewport_rect.right() - _MARGIN_RIGHT, viewport_rect.top() + _MARGIN_TOP, 0, 0
        )
        self.move(clamp_near(self.size(), anchor, viewport_rect, gap=0, edge=_EDGE))

    def apply_theme(self, name: str) -> None:
        """Restyle the popover with the active theme tokens (dark/light)."""
        t = THEMES.get(name, THEMES["dark"])
        self.setStyleSheet(_popover_qss(t))


def _popover_qss(t: dict) -> str:
    """QSS for the popover from a theme token dict (see `theme.THEMES`)."""
    return f"""
QFrame#lwPicker {{
    background: {t["panel"]};
    border: 1px solid {t["line"]};
    border-radius: 10px;
}}
QFrame#lwPicker QLabel {{ color: {t["muted"]}; background: transparent; }}
QLabel#lwTitle {{ color: {t["ink"]}; font-weight: 700; font-size: 11.5px; }}
QLabel#lwSub {{ color: {t["faint"]}; font-size: 10px; }}
QLabel#lwNotice {{ color: {t["faint"]}; font-size: 10px; font-style: italic; }}
QLabel#lwTarget {{ color: {t["accent"]}; font-size: 10.5px; font-weight: 600; }}
QLabel#lwSection {{
    color: {t["faint"]}; font-size: 9px; letter-spacing: 0.05em;
    text-transform: uppercase; border-top: 1px solid {t["line"]}; padding-top: 6px;
    margin-top: 6px;
}}
QToolButton#lwRow {{
    color: {t["muted"]}; font-size: 11px; text-align: left;
    padding: 3px 4px; border-radius: 5px; border: none; background: transparent;
}}
QToolButton#lwRow:hover {{ background: {t["sunk"]}; color: {t["ink"]}; }}
QToolButton#lwRow:checked {{ background: {t["accent_soft"]}; color: {t["accent_ink"]}; }}
QFrame#lwPicker QPushButton {{
    padding: 5px 10px; border-radius: 6px; background: {t["field"]};
    color: {t["ink"]}; border: 1px solid {t["line"]};
}}
QFrame#lwPicker QPushButton:hover {{ background: {t["hover"]}; border: 1px solid {t["accent"]}; }}
"""


__all__ = ["LwPickerPopover"]
