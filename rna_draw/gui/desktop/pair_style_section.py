"""`PairStyleSection`: the Stylize panel's base-pair quick-pick segmented control.

The mockup's `segmini` row (`Large | -/= | O | LW...`) + its hint label,
mounted at the top of `StylePanel`'s "Base-pair style" group. Reuses the
`#segButton` QSS the mode-accent stylesheet already themes (see
`theme.mode_accent_qss` + `arrange_panel._build_template_segments`) rather
than re-deriving a translucent-fill style here.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

#: (button label, `pair_style` value) for the 3 mutually-exclusive quick picks.
_QUICK_PICKS: tuple[tuple[str, str], ...] = (
    ("Large", "large"),
    ("−/=", "auto"),
    ("○", "circle"),
)

_AUTO_TOOLTIP = "From base composition only -- no edge or cis/trans is inferred."

_HINT_TEXT = (
    "Quick: − AU · = GC · ●/○ GU wobble. LW… opens the full Leontis–Westhof set. "
    "Click a base pair → highlights both partners → set that pair's symbol individually.\n"
    "Auto uses base composition only (GC ═ · AU — · GU ○). The edge (WC / Hoogsteen / "
    "Sugar) and cis/trans are not inferable from a dot-bracket -- assign them here, or "
    "import them from 3D annotation later."
)


class PairStyleSection(QtWidgets.QWidget):
    """The 4-button quick-pick row (`Large | -/= | O | LW...`) + honest-limit hint.

    Signals:
        styleSelected: emits ``"large" | "auto" | "circle"`` when a quick
            pick is clicked.
        lwRequested: emits when ``LW…`` is clicked (show/hide the popover;
            this button never itself sets `pair_style`).
    """

    styleSelected = QtCore.Signal(str)
    lwRequested = QtCore.Signal()

    def __init__(self, parent: QtWidgets.QWidget | None = None, show_hint: bool = True) -> None:
        super().__init__(parent)
        self._loading = False
        self._pair_style = "auto"
        self._group = QtWidgets.QButtonGroup(self)
        self._group.setExclusive(True)
        self._buttons: dict[str, QtWidgets.QPushButton] = {}
        self._build_ui(show_hint)

    # -- construction ---------------------------------------------------

    def _build_ui(self, show_hint: bool) -> None:
        col = QtWidgets.QVBoxLayout(self)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(6)

        row = QtWidgets.QHBoxLayout()
        row.setSpacing(4)
        for label, key in _QUICK_PICKS:
            btn = self._quick_button(label, key)
            row.addWidget(btn)
        self._lw_btn = self._lw_button()
        row.addWidget(self._lw_btn)
        col.addLayout(row)

        if not show_hint:
            return
        hint = QtWidgets.QLabel(_HINT_TEXT)
        hint.setWordWrap(True)
        hint.setStyleSheet("color:#7a828d; font-size:10.5px;")
        col.addWidget(hint)

    def _quick_button(self, label: str, key: str) -> QtWidgets.QPushButton:
        btn = QtWidgets.QPushButton(label)
        btn.setObjectName("segButton")
        btn.setCheckable(True)
        if key == "auto":
            btn.setToolTip(_AUTO_TOOLTIP)
        btn.clicked.connect(lambda _checked, k=key: self._on_quick_clicked(k))
        self._group.addButton(btn)
        self._buttons[key] = btn
        return btn

    def _lw_button(self) -> QtWidgets.QPushButton:
        btn = QtWidgets.QPushButton("LW…")
        btn.setObjectName("segButton")
        btn.setCheckable(True)
        btn.setToolTip("Open the full Leontis–Westhof symbol picker")
        btn.clicked.connect(self._on_lw_clicked)
        return btn

    # -- change handlers --------------------------------------------------

    def _on_quick_clicked(self, key: str) -> None:
        if self._loading:
            return
        self.styleSelected.emit(key)

    def _on_lw_clicked(self, _checked: bool) -> None:
        # The LW button never sets `pair_style` on its own click -- only a
        # popover symbol pick does that. Restore its checked look to match
        # the MODEL's last-synced state (undoing Qt's own click-toggle)
        # before asking the caller to show/hide the popover.
        self._lw_btn.setChecked(self._pair_style == "lw")
        self.lwRequested.emit()

    # -- public API ---------------------------------------------------------

    def set_style(self, name: str) -> None:
        """Sync the checked segment to `pair_style` value `name`, without emitting.

        `name` may be a value this quick-pick row does not offer at all
        (e.g. Style 1/4's ``"line"`` -- set by the Pairing fold's OWN "Style"
        segment, see `style_groups._build_pairing_group`): honest in that
        case is EVERY button unchecked, not a stale leftover pick. An
        exclusive `QButtonGroup` refuses to let its last-checked button
        become unchecked via a plain `setChecked(False)` though, so
        `setExclusive` is toggled off/on around that no-match case (same
        fix as `StyleGallery.set_active`).
        """
        self._loading = True
        self._pair_style = name
        try:
            if name not in self._buttons:
                self._group.setExclusive(False)
                for btn in self._buttons.values():
                    btn.setChecked(False)
                self._group.setExclusive(True)
            else:
                for key, btn in self._buttons.items():
                    btn.setChecked(key == name)
            self._lw_btn.setChecked(name == "lw")
        finally:
            self._loading = False


__all__ = ["PairStyleSection"]
