"""Per-pair symbol overrides: `PairStyleMixin` + the scene decoration helper.

Mirrors `style.py`'s per-nt `_color_overrides` pattern one level up (per PAIR
instead of per nucleotide): a dict keyed by the normalized ``(min, max)``
index tuple, persisted through the Document `extra` band, captured by undo,
and pruned whenever a pair stops existing (never-silent spirit -- an
annotation must never silently survive onto a pair that is no longer there).
Display-only: nothing here ever touches a coordinate.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from rna_draw.document import Document

from .basepair import PairStyleContext, PairSymbol, parse_pair_key, resolve_pair_symbol
from .style import _bond_type

if TYPE_CHECKING:
    # Typing-only: lets mypy resolve `self: ModelState` on mixin methods
    # below (the standard mypy "mixin classes" pattern) without a runtime
    # import -- `core` imports this module, not the reverse.
    from ._typing import ModelState


class PairStyleMixin:
    """`EditorModel` mixin: per-pair LW symbol overrides (display-only)."""

    def set_pair_symbol(self: ModelState, i: int, j: int, key: str) -> bool:
        """Assign symbol `key` to pair ``(i, j)``.

        Args:
            i: One index of the pair.
            j: The other index of the pair.
            key: A `PairSymbol` value.

        Returns:
            True if written; False (no write) when ``(i, j)`` is not an
            actual pair in `_pair_map`, or `key` is not a recognized
            `PairSymbol`.
        """
        try:
            PairSymbol(key)
        except ValueError:
            return False
        lo, hi = (i, j) if i < j else (j, i)
        if not (0 <= lo < len(self._pair_map)) or self._pair_map[lo] != hi:
            return False
        self._pair_symbols[(lo, hi)] = key
        return True

    def clear_pair_symbol(self: ModelState, i: int, j: int) -> None:
        """Remove any symbol override on pair ``(i, j)`` (no-op if none set)."""
        lo, hi = (i, j) if i < j else (j, i)
        self._pair_symbols.pop((lo, hi), None)

    def pairs_in_selection(self: ModelState) -> list[tuple[int, int]]:
        """Every actual base pair with BOTH ends inside `sel_indices`."""
        sel = self._sel_indices
        pairs = []
        for lo in sorted(sel):
            hi = self._pair_map[lo] if 0 <= lo < len(self._pair_map) else -1
            if lo < hi and hi in sel:
                pairs.append((lo, hi))
        return pairs

    def set_pair_symbol_on_selection(self: ModelState, key: str) -> int:
        """Assign `key` to the selected pair, or to every pair inside a wider selection.

        With a single pair selected (`sel_pair` set), that ONE pair is
        annotated. Otherwise every pair with both ends inside a broader
        selection (a helix/motif/range) is annotated.

        Args:
            key: A `PairSymbol` value.

        Returns:
            The number of pairs actually written.
        """
        if self._sel_pair is not None:
            return int(self.set_pair_symbol(*self._sel_pair, key))
        written = 0
        for lo, hi in self.pairs_in_selection():
            if self.set_pair_symbol(lo, hi, key):
                written += 1
        return written

    def clear_pair_symbols(self: ModelState) -> None:
        """Remove every per-pair symbol override (whole structure)."""
        self._pair_symbols: dict[tuple[int, int], str] = {}

    @property
    def pair_symbols(self: ModelState) -> dict[tuple[int, int], str]:
        """A copy of the per-pair symbol overrides (``(min, max)`` -> key)."""
        return dict(self._pair_symbols)

    def _prune_pair_symbols(self: ModelState) -> None:
        """Drop overrides whose indices are out of range or no longer paired.

        Called after `_pair_map` is (re)established (`io._adopt_document`,
        `io.relayout`) so an annotation never silently survives onto a pair
        that no longer exists.
        """
        n = len(self._pair_map)
        self._pair_symbols = {
            (lo, hi): key
            for (lo, hi), key in self._pair_symbols.items()
            if 0 <= lo < n and 0 <= hi < n and self._pair_map[lo] == hi
        }

    def _restore_pair_symbols(self: ModelState, doc: Document) -> None:
        """Restore per-pair symbol overrides from a Document's `extra` band.

        Mirrors `style._restore_region_styling`'s tolerance: a malformed key
        or an unrecognized symbol value is skipped, never raised.
        """
        self._pair_symbols = {}
        for raw_key, value in (doc.extra.get("pair_symbols") or {}).items():
            pair = parse_pair_key(str(raw_key))
            if pair is None:
                continue
            try:
                PairSymbol(str(value))
            except ValueError:
                continue
            self._pair_symbols[pair] = str(value)


def decorate_pairs(
    pairs: list[dict],
    seq: str | None,
    overrides: dict[tuple[int, int], str],
    ctx: PairStyleContext,
) -> None:
    """Tag every scene pair dict with its ``bond`` + resolved ``symbol``, in place.

    Moves the `bond`-tagging loop that used to live in `core.scene()` here
    (no duplication) and adds the symbol resolution alongside it in the same
    pass.

    Args:
        pairs: The scene's ``pairs`` list (`build_scene` output; mutated).
        seq: The structure's sequence, or None (bond falls back to "other").
        overrides: Per-pair symbol overrides, keyed by normalized ``(min, max)``.
        ctx: The 3 style knobs `resolve_pair_symbol` needs.
    """
    for pair in pairs:
        i, j = pair["i"], pair["j"]
        a = seq[i] if seq is not None and i < len(seq) else ""
        b = seq[j] if seq is not None and j < len(seq) else ""
        bond = _bond_type(a, b) if seq is not None else "other"
        pair["bond"] = bond
        lo, hi = (i, j) if i < j else (j, i)
        override = overrides.get((lo, hi))
        pair["symbol"] = resolve_pair_symbol(bond, override, ctx).value


__all__ = ["PairStyleMixin", "decorate_pairs"]
