"""Typing-only shared shape for the `StylePanel` mixins (never runtime-imported).

Mypy's documented mixin self-typing trick (``self: <Shape>``) requires the
self-type to have NO inheritance relationship with the mixin being typed
(mypy: "the erased type of self must be a supertype of its class"). Since
`StyleGroupsMixin`/`StyleSyncMixin`/`StyleWidgetsMixin` are each an actual
base of `StylePanel`, typing self as the concrete `StylePanel` fails that
check -- exactly the problem `rna_draw.gui.model._typing.ModelState` solves
for the model mixins. `StylePanelState` is the same structural `Protocol`
trick: `StylePanel` satisfies it without a nominal inheritance edge, so it
carries no such conflict. Every mixin imports this ONLY under
``if TYPE_CHECKING:`` -- it adds no runtime dependency and no import cycle.
"""

from __future__ import annotations

from typing import Any, Protocol

from rna_draw.style import StylePreset


class StylePanelState(Protocol):  # pragma: no cover
    """Structural shape of every private attribute/method the mixins share.

    Mirrors `StylePanel.__init__` field-for-field (see `style_panel.py`)
    plus every private helper one mixin calls on `self` that another mixin
    (or the SAME mixin, e.g. a fold builder calling its own sub-helper)
    defines. ``# pragma: no cover``: a `Protocol` is a pure typing
    construct -- it is never instantiated and its stub bodies never
    execute, so there is nothing here for the test suite to exercise.
    """

    _preset: StylePreset
    _loading: bool
    _active_style: str | None
    _sections: dict[str, Any]
    _pct_sliders: dict[str, Any]
    _pct_readouts: dict[str, Any]
    _segments: list[tuple[Any, dict[Any, Any], Any]]
    _form: Any
    _gallery: Any
    _color_by_section: Any
    _default_fill_btn: Any
    _edge_color_btn: Any
    _letter_color_btn: Any
    _pair_color_btn: Any
    _pk_conn_btn: Any
    _pk_line_btn: Any
    _backbone_color_btn: Any
    _bg_btn: Any
    _show_spheres_cb: Any
    _show_backbone_cb: Any
    _show_letters_cb: Any
    _show_pairs_cb: Any
    _routed_style_cb: Any
    _backbone_style_cb: Any
    _pair_style_line_cb: Any
    _pair_style_section: Any
    _numbers_cb: Any
    _number_interval_sp: Any
    _number_start_sp: Any
    _spacing_slider: Any

    visualChanged: Any
    lwRequested: Any
    exportRequested: Any

    def _view(self) -> dict[str, Any]: ...
    def _full_view(self) -> dict[str, Any]: ...
    def _set_view(self, key: str, value: Any) -> None: ...
    def _set_connector(self, key: str, hex_color: str) -> None: ...
    def _on_default_fill(self, hex_color: str) -> None: ...
    def _on_pair_style(self, name: str) -> None: ...
    def set_show_letters(self, on: bool) -> None: ...
    def reset(self) -> None: ...
    def _load_dialog(self) -> None: ...
    def _save_dialog(self) -> None: ...
    def _sync_colors(self) -> None: ...
    def _sync_sliders(self) -> None: ...
    def _sync_segments(self) -> None: ...
    def _sync_toggles(self) -> None: ...

    # `StyleWidgetsMixin`'s widget factories -- consumed by `StyleGroupsMixin`'s
    # fold builders (cross-mixin self-calls, same reason as `ModelState`'s).
    def _group(self, title: str, expanded: bool = False) -> Any: ...
    def _color_row(self, on_change: Any) -> Any: ...
    def _vset(self, key: str) -> Any: ...
    def _pct_slider(self, key: str, lo: int, hi: int) -> Any: ...
    def _combo(self, items: list[str]) -> Any: ...
    def _segmented(self, options: list[tuple[str, Any]], on_change: Any, read_fn: Any) -> Any: ...

    # `StyleGroupsMixin`'s own intra-mixin self-calls (a fold builder calling
    # its own sub-helper / the moved button row).
    def _build_pk_subgroup(self, f: Any) -> None: ...
    def _build_button_row(self) -> Any: ...


__all__ = ["StylePanelState"]
