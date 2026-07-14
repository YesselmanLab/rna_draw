"""Typing-only shared shape for the `EditorModel` mixins (never runtime-imported).

Mypy's documented mixin self-typing trick (``self: <Shape>``) requires the
self-type to have NO inheritance relationship with the mixin being typed
(mypy: "the erased type of self must be a supertype of its class"). Since
every mixin IS an actual base of `EditorModel`, typing self as the concrete
`EditorModel` fails that check. `ModelState` is a structural `Protocol`
stand-in that `EditorModel` satisfies without a nominal inheritance edge,
so it carries no such conflict. Every mixin imports this ONLY under
``if TYPE_CHECKING:`` -- it adds no runtime dependency and no import cycle.
"""

from __future__ import annotations

from typing import Any, Protocol

from rna_draw.layout.structure_tree import Loop
from rna_draw.style import StylePreset


class ModelState(Protocol):  # pragma: no cover
    """Structural shape of every private attribute/method the mixins share.

    Mirrors `EditorModel.__init__` field-for-field (see `core.py`) plus every
    private helper one mixin calls on `self` that another mixin defines.
    ``# pragma: no cover``: a `Protocol` is a pure typing construct -- it is
    never instantiated and its stub bodies never execute, so there is
    nothing here for the test suite to exercise.
    """

    _x: list[float]
    _y: list[float]
    _base_x: list[float]
    _base_y: list[float]
    _node_r: float
    _pair_map: list[int]
    _ss: str | None
    _seq: str | None
    _colors: Any
    _preset: StylePreset
    _crossing_pairs: list
    _crossing_lines: list
    _tree: Any
    _engine_name: str
    _sel_start: int | None
    _sel_end: int | None
    _pivot: tuple[float, float] | None
    _sel_loop: Loop | None
    _sel_indices: set[int]
    _sel_kind: str | None
    _sel_ref_angle: float | None
    _sel_dev_lo: float
    _sel_dev_hi: float
    _flagged: bool
    _overlaps: list[int]
    _load_note: str
    _show_numbers: bool
    _number_interval: int
    _color_overrides: dict[int, str]
    _highlights: list[dict]
    _undo: list[dict]
    _redo: list[dict]
    _undo_cap: int
    _reactivity: list[float | None] | None
    _reactivity_source: str
    _pair_symbols: dict[tuple[int, int], str]
    _sel_pair: tuple[int, int] | None

    def _clear_selection(self) -> None: ...
    def _recompute_colors(self) -> None: ...
    def _centroid(self) -> tuple[float, float]: ...
    def _scaled_params(self) -> Any: ...
    def _overlap_indices(self) -> list[int]: ...
    def _commit(self, nx: list[float], ny: list[float]) -> Any: ...
    def _clamp_rotation(self, angle: float) -> float: ...
    def _restore_region_styling(self, doc: Any) -> None: ...
    def _restore_pair_symbols(self, doc: Any) -> None: ...
    def _prune_pair_symbols(self) -> None: ...
    def set_pair_symbol(self, i: int, j: int, key: str) -> bool: ...
    def pairs_in_selection(self) -> list[tuple[int, int]]: ...
    def _capture_state(self) -> dict: ...
    def _restore_state(self, state: dict) -> None: ...
    def _set_baseline(self) -> None: ...
    def can_reset(self) -> bool: ...
    def _template_angle(self, template: str) -> float | None: ...

    def _arm_rotation_clamp(
        self, start: int, end: int, pivot: tuple[float, float], loop: Loop | None
    ) -> None: ...

    # Intra-mixin self-calls (e.g. `select_at` -> `self._select_helix`) --
    # loosely typed (`Any`/`set[int]`) since only their EXISTENCE matters here.
    def _select_helix(self, index: int) -> Any: ...
    def _select_residue(self, index: int) -> Any: ...
    def _select_motif(self, index: int) -> Any: ...
    def _helix_indices(self, index: int) -> set[int]: ...
    def _adopt_document(self, doc: Any) -> str: ...
    def clear_reactivity(self) -> None: ...
    def _overlay_data(self) -> Any: ...
    def _valid_reactivity(self) -> list[float | None] | None: ...

    @classmethod
    def from_ss(cls, ss: str, seq: str | None = None, engine: str = "auto") -> "ModelState": ...
