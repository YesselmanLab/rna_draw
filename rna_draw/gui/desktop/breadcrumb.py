"""`ScopeBreadcrumb`: the Stylize selection card's scope-jump chip row.

Renders `EditorModel.scope_path()` (a `list[Scope]`, built ONLY from scopes
that actually exist at the clicked point -- see `gui.model.scope`) as chips
separated by "›", e.g. ``Residue 20 › Junction › All``. Clicking any chip --
including the already-active one -- re-emits its `key` so the caller can jump
the selection there via `EditorModel.select_scope`. Purely a dumb renderer:
it holds no model reference and mutates nothing.
"""

from __future__ import annotations

from PySide6 import QtCore, QtWidgets

from rna_draw.gui.model import Scope


class ScopeBreadcrumb(QtWidgets.QWidget):
    """A row of scope chips (mockup's `.crumb`), built from `set_path`.

    Signals:
        scopeChosen: emits the clicked chip's `Scope.key`.
    """

    scopeChosen = QtCore.Signal(str)

    def __init__(self, parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._row = QtWidgets.QHBoxLayout(self)
        self._row.setContentsMargins(0, 0, 0, 0)
        self._row.setSpacing(4)
        self._row.addStretch(1)
        self.setVisible(False)

    def set_path(self, path: list[Scope]) -> None:
        """Rebuild the chip row from `path`; hides the whole widget when empty."""
        self._clear()
        self.setVisible(bool(path))
        for i, scope in enumerate(path):
            if i:
                self._row.insertWidget(self._row.count() - 1, self._separator())
            self._row.insertWidget(self._row.count() - 1, self._chip(scope))

    def _clear(self) -> None:
        while self._row.count() > 1:  # keep the trailing stretch
            item = self._row.takeAt(0)
            w = item.widget() if item is not None else None
            if w is not None:
                w.deleteLater()

    def _separator(self) -> QtWidgets.QLabel:
        sep = QtWidgets.QLabel("›")  # ›
        sep.setObjectName("crumbSep")
        return sep

    def _chip(self, scope: Scope) -> QtWidgets.QPushButton:
        btn = QtWidgets.QPushButton(scope.label)
        btn.setObjectName("segButton")
        btn.setCheckable(True)
        btn.setChecked(scope.active)
        btn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        btn.clicked.connect(lambda _checked, key=scope.key: self.scopeChosen.emit(key))
        return btn


__all__ = ["ScopeBreadcrumb"]
