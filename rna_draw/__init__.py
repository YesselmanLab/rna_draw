from importlib.metadata import PackageNotFoundError, version

from .draw import rna_draw
from .figure import Editor, Figure, editor, figure, grid
from .layout import LayoutResult, layout_guaranteed
from .overlap import OverlapKind, OverlapParams, OverlapReport, Witness, check_overlaps
from .table import TableRow, read_table

try:
    __version__ = version("rna_draw")
except PackageNotFoundError:  # source tree without install
    __version__ = "0.0.0"

__all__ = [
    "rna_draw",
    "figure",
    "Figure",
    "grid",
    "editor",
    "Editor",
    "read_table",
    "TableRow",
    "__version__",
    "check_overlaps",
    "OverlapReport",
    "OverlapParams",
    "Witness",
    "OverlapKind",
    "layout_guaranteed",
    "LayoutResult",
]
