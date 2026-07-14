"""`EditorModel` package: the frontend-agnostic RNA-helix editing controller.

Re-exports the public surface so ``from rna_draw.gui.model import X`` is
unchanged for callers, regardless of which submodule ``X`` physically lives
in (see the package's migration plan for the mode-aligned split).
"""

from __future__ import annotations

from .basepair import LW_GROUPS, PAIR_SYMBOLS, PairStyleContext, PairSymbol, resolve_pair_symbol
from .core import DEMO_SEQ, DEMO_SS, MAX_HELIX_ROTATION, EditorModel
from .scope import Scope
from .selection import Selection

# `_bond_type` is intentionally NOT in `__all__` (it wasn't in the pre-split
# `model.py`'s `__all__` either) but IS re-exported here because
# `tests/test_render_style.py` imports it directly.
from .style import DEFAULT_VIEW, RENDER_TYPES, _bond_type, view_style  # noqa: F401
from .transform import Result

__all__ = [
    "EditorModel",
    "Result",
    "Scope",
    "Selection",
    "MAX_HELIX_ROTATION",
    "DEMO_SS",
    "DEMO_SEQ",
    "RENDER_TYPES",
    "DEFAULT_VIEW",
    "view_style",
    "PairSymbol",
    "PAIR_SYMBOLS",
    "LW_GROUPS",
    "PairStyleContext",
    "resolve_pair_symbol",
]
