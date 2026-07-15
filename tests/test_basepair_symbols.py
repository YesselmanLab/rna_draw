"""Headless tests for the base-pair symbol taxonomy + model-level plumbing.

Covers `rna_draw.gui.model.basepair` (the taxonomy table, `LW_GROUPS`, the
`resolve_pair_symbol` precedence rule, and THE HONEST LIMIT -- AUTO can never
invent an edge or cis/trans) and `EditorModel`'s per-pair overrides, pair
selection, and their persistence/undo. No Qt import anywhere in this file.
"""

from __future__ import annotations

from rna_draw.document import Document
from rna_draw.gui.model import DEMO_SEQ, DEMO_SS, EditorModel
from rna_draw.gui.model.basepair import (
    AUTO_BY_BOND,
    LW_GROUPS,
    PAIR_SYMBOLS,
    PairStyleContext,
    PairSymbol,
    pair_key,
    parse_pair_key,
    resolve_pair_symbol,
)

# A hairpin whose four pairs are, from outside in, GC / AU / GU / non-canonical
# (mirrors `tests/test_render_style.py`'s `_BOND_SS`/`_BOND_SEQ`).
_BOND_SS = "((((....))))"
_BOND_SEQ = "GAGGAAAAAUUC"


def _ctx(pair_style: str = "auto", lw_default: str = "ww_cis", render_style: str = "spheres"):
    return PairStyleContext(pair_style=pair_style, lw_default=lw_default, render_style=render_style)


# -- T-1: taxonomy completeness + exact mockup LW_GROUPS ---------------------


def test_every_pair_symbol_has_a_table_entry():
    for symbol in PairSymbol:
        assert symbol in PAIR_SYMBOLS


def test_lw_groups_members_exist_and_are_unique():
    seen: set[PairSymbol] = set()
    for _title, symbols in LW_GROUPS:
        for symbol in symbols:
            assert symbol in PAIR_SYMBOLS
            assert symbol not in seen
            seen.add(symbol)


def test_lw_groups_is_exactly_the_mockups_4_plus_12_rows():
    assert [title for title, _ in LW_GROUPS] == [
        "Canonical & wobble",
        "Edge-to-edge  ○ WC · □ Hoogsteen · ▷ Sugar  (● cis / ○ trans)",
    ]
    canonical, edge = (symbols for _title, symbols in LW_GROUPS)
    assert canonical == (
        PairSymbol.AU_CIS_WC,
        PairSymbol.GC_CIS_WC,
        PairSymbol.GU_WOBBLE,
        PairSymbol.GU_WOBBLE_TRANS,
    )
    assert len(edge) == 12
    assert sum(len(symbols) for _title, symbols in LW_GROUPS) == 16


def test_lw_groups_has_no_bifurcated_water_or_single_h_bond_row():
    all_keys = {s.value for _title, symbols in LW_GROUPS for s in symbols}
    forbidden = {"bifurcated", "water", "water_mediated", "single_h_bond"}
    assert all_keys.isdisjoint(forbidden)
    all_labels = " ".join(PAIR_SYMBOLS[s].label.lower() for _t, syms in LW_GROUPS for s in syms)
    for word in ("bifurcat", "water", "single h-bond", "single hydrogen"):
        assert word not in all_labels


# -- T-2: pair_key / parse_pair_key -------------------------------------------


def test_pair_key_normalizes_min_max():
    assert pair_key(17, 8) == "8-17"
    assert pair_key(8, 17) == "8-17"


def test_parse_pair_key_round_trips_and_rejects_garbage():
    assert parse_pair_key(pair_key(8, 17)) == (8, 17)
    assert parse_pair_key("") is None
    assert parse_pair_key("x-1") is None
    assert parse_pair_key("1") is None
    assert parse_pair_key("1-2-3") is None


# -- T-3: the 5 precedence rules ----------------------------------------------


def test_resolve_precedence_override_beats_everything():
    ctx = _ctx(pair_style="circle")
    assert resolve_pair_symbol("gc", "wh_cis", ctx) == PairSymbol.WH_CIS


def test_resolve_precedence_lw_default():
    ctx = _ctx(pair_style="lw", lw_default="ss_trans")
    assert resolve_pair_symbol("au", None, ctx) == PairSymbol.SS_TRANS


def test_resolve_precedence_large_and_circle_quick_picks():
    assert resolve_pair_symbol("gc", None, _ctx(pair_style="large")) == PairSymbol.LARGE
    assert resolve_pair_symbol("au", None, _ctx(pair_style="circle")) == PairSymbol.CIRCLE


def test_resolve_precedence_line_quick_pick():
    """Style 1's ``"line"`` pick resolves to `PairSymbol.LINE` for every bond
    type -- one plain rung, never the typed =/-/o composition symbols."""
    for bond in ("gc", "au", "gu", "other"):
        assert resolve_pair_symbol(bond, None, _ctx(pair_style="line")) == PairSymbol.LINE
    # A per-pair override still wins over the "line" quick pick.
    assert resolve_pair_symbol("gc", "circle", _ctx(pair_style="line")) == PairSymbol.CIRCLE


# -- T-4: THE HONEST-LIMIT TEST -----------------------------------------------


def test_auto_never_invents_an_edge_or_orientation():
    for bond in ("gc", "au", "gu", "other"):
        for render_style in ("spheres", "letters"):
            ctx = _ctx(pair_style="auto", render_style=render_style)
            symbol = resolve_pair_symbol(bond, None, ctx)
            entry = PAIR_SYMBOLS[symbol]
            assert entry.edge_i is None
            assert entry.edge_j is None
            assert entry.orientation is None
            assert entry.inferable is True


def test_auto_by_bond_is_the_entire_inferable_set():
    inferable = {s for s, entry in PAIR_SYMBOLS.items() if entry.inferable}
    assert inferable == {
        PairSymbol.LARGE,
        PairSymbol.CIRCLE,
        PairSymbol.LINE,
        PairSymbol.UNKNOWN,
        PairSymbol.AU_CIS_WC,
        PairSymbol.GC_CIS_WC,
        PairSymbol.GU_WOBBLE,
    }
    assert set(AUTO_BY_BOND.values()) <= inferable


# -- T-5: zero-regression default ---------------------------------------------


def test_auto_resolution_is_render_style_aware():
    ctx_spheres = _ctx(pair_style="auto", render_style="spheres")
    for bond in ("gc", "au", "gu", "other"):
        # spheres AUTO -> LINE (a gapped rung that honors "Pair gap"), not the
        # old full-length LARGE; pixel-identical at the default gap.
        assert resolve_pair_symbol(bond, None, ctx_spheres) == PairSymbol.LINE
    ctx_letters = _ctx(pair_style="auto", render_style="letters")
    for bond, expected in AUTO_BY_BOND.items():
        assert resolve_pair_symbol(bond, None, ctx_letters) == expected


# -- T-6: set_pair_symbol validity --------------------------------------------


def test_set_pair_symbol_on_real_pair_writes():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    assert model.set_pair_symbol(0, 11, "gc_cis_wc") is True
    assert model.pair_symbols == {(0, 11): "gc_cis_wc"}


def test_set_pair_symbol_rejects_unpaired_or_bad_key():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    assert model.set_pair_symbol(4, 5, "gc_cis_wc") is False  # not a pair
    assert model.set_pair_symbol(0, 11, "not-a-real-symbol") is False
    assert model.set_pair_symbol(0, 999, "gc_cis_wc") is False  # out of range
    assert model.pair_symbols == {}


def test_clear_pair_symbol_and_clear_all():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "gc_cis_wc")
    model.set_pair_symbol(1, 10, "au_cis_wc")
    model.clear_pair_symbol(11, 0)  # order-independent
    assert model.pair_symbols == {(1, 10): "au_cis_wc"}
    model.clear_pair_symbols()
    assert model.pair_symbols == {}


def test_pairs_in_selection_finds_every_pair_in_a_helix_selection():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.select_at(0, "helix")  # the whole 4-bp stem, incl. the unpaired loop
    assert model.pairs_in_selection() == [(0, 11), (1, 10), (2, 9), (3, 8)]


def test_pairs_in_selection_empty_when_nothing_selected():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    assert model.pairs_in_selection() == []


def test_set_pair_symbol_on_selection_writes_every_pair_in_a_helix():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.select_at(0, "helix")
    written = model.set_pair_symbol_on_selection("wh_cis")
    assert written == 4
    assert model.pair_symbols == {
        (0, 11): "wh_cis",
        (1, 10): "wh_cis",
        (2, 9): "wh_cis",
        (3, 8): "wh_cis",
    }


def test_set_pair_symbol_on_selection_no_op_when_nothing_selected():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    assert model.set_pair_symbol_on_selection("wh_cis") == 0
    assert model.pair_symbols == {}


# -- T-7: scene()["pairs"] carries symbol; bond unchanged ---------------------


def test_scene_pairs_carry_symbol_and_unchanged_bond():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "wh_cis")
    pairs = {(p["i"], p["j"]): p for p in model.scene()["pairs"]}
    assert pairs[(0, 11)]["bond"] == "gc"
    assert pairs[(0, 11)]["symbol"] == "wh_cis"  # override wins
    # a neighbour with no override keeps the AUTO value (spheres -> "line").
    assert pairs[(1, 10)]["symbol"] == "line"
    assert pairs[(1, 10)]["bond"] == "au"


# -- T-8/T-9: pair selection ---------------------------------------------------


def test_select_pair_sets_indices_kind_and_not_rotatable():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    sel = model.select_pair(0, 11)
    assert sel is not None
    assert sel.kind == "pair"
    assert model.sel_indices == [0, 11]
    assert model.sel_kind == "pair"
    assert model.selection is None  # not rotatable
    assert model.pivot is None  # no handle armed
    assert model.sel_pair == (0, 11)
    scene = model.scene()
    assert scene["selected"] == [0, 11]
    assert scene["selected_pair"] == [0, 11]


def test_select_pair_on_non_pair_clears_and_returns_none():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.select_pair(0, 11)
    assert model.select_pair(4, 5) is None
    assert model.sel_pair is None
    assert model.sel_indices == []


def test_subsequent_select_or_deselect_clears_sel_pair():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.select_pair(0, 11)
    model.select_at(1, "residue")
    assert model.sel_pair is None
    model.select_pair(0, 11)
    model.deselect()
    assert model.sel_pair is None
    assert model.scene()["selected_pair"] is None


# -- T-10: persistence round trip ---------------------------------------------


def test_pair_symbol_survives_save_load():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(1, 10, "wh_cis")
    doc = model.to_document()
    assert doc.extra["pair_symbols"] == {"1-10": "wh_cis"}
    restored = EditorModel.from_document(doc)
    assert restored.pair_symbols == {(1, 10): "wh_cis"}
    pairs = {(p["i"], p["j"]): p for p in restored.scene()["pairs"]}
    assert pairs[(1, 10)]["symbol"] == "wh_cis"


def test_pair_style_and_lw_default_survive_save_load():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.preset.extra.setdefault("view", {})
    model.preset.extra["view"]["pair_style"] = "lw"
    model.preset.extra["view"]["pair_lw_default"] = "ss_cis"
    doc = model.to_document()
    restored = EditorModel.from_document(doc)
    resolved = restored.scene()["style"]
    assert resolved["pair_style"] == "lw"
    assert resolved["pair_lw_default"] == "ss_cis"


def test_malformed_pair_symbols_extra_is_skipped_not_raised():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    doc = model.to_document()
    doc.extra["pair_symbols"] = {"x-y": "wh_cis", "0-11": "not-a-symbol", "1-10": "au_cis_wc"}
    restored = EditorModel.from_document(doc)
    assert restored.pair_symbols == {(1, 10): "au_cis_wc"}


# -- T-11: undo/redo -----------------------------------------------------------


def test_pair_symbol_assignment_is_undoable():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.push_undo()
    model.set_pair_symbol(0, 11, "gc_cis_wc")
    assert model.pair_symbols == {(0, 11): "gc_cis_wc"}
    assert model.undo() is True
    assert model.pair_symbols == {}
    assert model.redo() is True
    assert model.pair_symbols == {(0, 11): "gc_cis_wc"}


# -- T-12: prune on relayout / adopt onto a different structure --------------


def test_prune_keeps_annotation_when_relayout_structure_unchanged():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "gc_cis_wc")
    model.relayout()  # same `_ss` -> the (0, 11) pair still exists
    assert model.pair_symbols == {(0, 11): "gc_cis_wc"}


def test_prune_drops_annotation_on_adopt_document_onto_different_structure():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "gc_cis_wc")
    fresh = EditorModel.from_ss(DEMO_SS, seq=DEMO_SEQ)
    doc = fresh.to_document()
    model._adopt_document(doc)  # a wholly different structure
    assert (0, 11) not in model.pair_symbols


def test_prune_drops_annotation_on_adopt_document_onto_smaller_structure():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "gc_cis_wc")
    small = EditorModel.from_ss("(())", seq="GGCC")
    doc = small.to_document()
    model._adopt_document(doc)
    assert model.pair_symbols == {}


def test_document_roundtrip_of_document_class_preserves_pair_symbols_dict():
    model = EditorModel.from_ss(_BOND_SS, seq=_BOND_SEQ)
    model.set_pair_symbol(0, 11, "wh_cis")
    doc = model.to_document()
    raw = doc.to_dict()
    reloaded = Document.from_dict(raw)
    assert reloaded.extra["pair_symbols"] == {"0-11": "wh_cis"}
