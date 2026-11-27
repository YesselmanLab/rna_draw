# Plan — Base-pair STYLE (quick picks + Leontis–Westhof picker + per-pair symbols)

Mode: **Stylize**. Spec of record: `.claude/mockups/modes_interactive.html`
(the `stylize` entry's "Base-pair style" group + the `lwmenu` popover markup).
Read it before coding; the copy and the row order below are transcribed from it.

## Goal

Let the user choose how base pairs are drawn — a quick-pick segmented control
(`Large | −/= | ○ | LW…`) plus the full Leontis–Westhof symbol set — and assign
an LW symbol to ONE base pair by clicking it on the canvas (both partners
highlight), persisted through save/load and undo, honored by BOTH render styles
(spheres and letters) and by SVG export.

---

## THE HONEST LIMIT (read this first; it shapes the whole design)

A true Leontis–Westhof type is `(edge_i, edge_j, cis|trans)`. Those come from
**3D structure analysis (DSSR / FR3D) or an annotation file**. They are **NOT
inferable from a dot-bracket**. rna_draw has only the dot-bracket + the sequence.

Therefore:

* **AUTO can only ever use base COMPOSITION** — GC `═`, AU `—`, GU `○` (wobble,
  orientation unknown), anything else `•` (non-canonical, type unknown). That is
  exactly today's `_bond_type` in `rna_draw/gui/model/style.py`, which the letters
  render style already consumes.
* **Everything beyond that is MANUAL** (this feature: the user annotates a pair)
  **or IMPORTED** (a later RNA-2D-JSON `basePairType` stage — out of scope here).
* **The UI must never imply it knows an edge or an orientation it cannot know.**
  Today's `_pair_symbol` docstring calls the "other" marker "a Leontis-Westhof
  cis-WC-style placeholder" — that is precisely the false claim. It is renamed to
  `PairSymbol.UNKNOWN` ("non-canonical, type unknown"); **the drawn glyph is
  unchanged** (single line + filled dot) so no existing test or look regresses.

This limit is surfaced in FIVE concrete places (all required, all testable):

1. Panel hint under the quick picks (mockup text) + one added sentence:
   *"Auto uses base composition only (GC ═ · AU — · GU ○). The edge (WC /
   Hoogsteen / Sugar) and cis/trans are not inferable from a dot-bracket —
   assign them here, or import them from 3D annotation later."*
2. Tooltip on the `−/=` segment: *"From base composition only — no edge or
   cis/trans is inferred."*
3. A muted, wrapped notice at the top of the LW popover: *"rna_draw cannot infer
   the edge or cis/trans from a dot-bracket. What you pick here is YOUR
   annotation, not a prediction."*
4. Status-bar message on every assignment: `Pair 8·17 → WC/Hoogsteen · cis
   (manual annotation)`.
5. **In the data model:** `LWSymbol.inferable: bool` is True only for the
   composition symbols, and `resolve_pair_symbol()` in AUTO mode is *structurally
   incapable* of returning a symbol with `edge_i`/`edge_j`/`orientation` set.
   A test asserts this over every bond value (see Tests, T-4).

---

## Design

### A. The taxonomy, as data — `rna_draw/gui/model/basepair.py` (NEW, ~180 lines, Qt-free)

```
class Edge(enum.Enum):        WC | HOOGSTEEN | SUGAR
class Orientation(enum.Enum): CIS | TRANS
class Marker(enum.Enum):      NONE | CIRCLE | SQUARE | TRIANGLE
```

```
@dataclass(frozen=True)
class DrawSpec:
    lines: int                      # 1 (—) or 2 (═) parallel rung lines
    markers: tuple[Marker, ...]     # () | (m,) symmetric | (m_i, m_j) asymmetric
    filled: bool                    # cis -> filled, trans -> open

@dataclass(frozen=True)
class LWSymbol:
    key: str                        # STABLE persisted id (never rename)
    label: str                      # "WC / Hoogsteen · cis"
    glyph: str                      # picker glyph, verbatim from the mockup
    group: str                      # "quick" | "canonical" | "edge"
    edge_i: Edge | None             # None => no edge claim
    edge_j: Edge | None
    orientation: Orientation | None # None => no orientation claim
    inferable: bool                 # True only for composition-derived symbols
    draw: DrawSpec
```

`class PairSymbol(str, enum.Enum)` — the persisted key of every symbol:

| key | label | glyph | group | edges / orient | draw |
|-----|-------|-------|-------|----------------|------|
| `large` | Large (plain rung) | `—` | quick | none | 1 line, no marker |
| `circle` | Circle | `○` | quick | none | 1 line + open circle |
| `unknown` | Non-canonical · type unknown | `•` | quick | none | 1 line + filled dot |
| `au_cis_wc` | AU · cis Watson–Crick | `—` | canonical | WC/WC cis | 1 line |
| `gc_cis_wc` | GC · cis Watson–Crick | `═` | canonical | WC/WC cis | 2 lines |
| `gu_wobble` | GU wobble | `●` | canonical | none* | 1 line + filled circle |
| `gu_wobble_trans` | GU wobble · trans | `○` | canonical | trans | 1 line + open circle |
| `ww_cis` | WC / WC · cis | `●` | edge | WC,WC cis | 1 line + filled circle |
| `ww_trans` | WC / WC · trans | `○` | edge | WC,WC trans | 1 line + open circle |
| `wh_cis` | WC / Hoogsteen · cis | `●■` | edge | WC,H cis | 1 line + filled circle + filled square |
| `wh_trans` | WC / Hoogsteen · trans | `○□` | edge | WC,H trans | 1 line + open circle + open square |
| `ws_cis` | WC / Sugar · cis | `●▶` | edge | WC,S cis | 1 line + filled circle + filled triangle |
| `ws_trans` | WC / Sugar · trans | `○▷` | edge | WC,S trans | 1 line + open circle + open triangle |
| `hh_cis` | Hoogsteen / Hoog · cis | `■` | edge | H,H cis | 1 line + filled square |
| `hh_trans` | Hoogsteen / Hoog · trans | `□` | edge | H,H trans | 1 line + open square |
| `hs_cis` | Hoog / Sugar · cis | `■▶` | edge | H,S cis | 1 line + filled square + filled triangle |
| `hs_trans` | Hoog / Sugar · trans | `□▷` | edge | H,S trans | 1 line + open square + open triangle |
| `ss_cis` | Sugar / Sugar · cis | `▶` | edge | S,S cis | 1 line + filled triangle |
| `ss_trans` | Sugar / Sugar · trans | `▷` | edge | S,S trans | 1 line + open triangle |

\* `gu_wobble` deliberately carries **no** orientation: AUTO uses it and AUTO may
not claim cis/trans. `gu_wobble_trans` is a MANUAL pick and does claim trans.
The mockup's `●` (filled) is the standard wobble glyph; keep the drawn AUTO GU
marker an **open** circle (today's look — see Migration note M-2).

`inferable = True` for exactly: `large`, `circle`, `unknown`, `au_cis_wc`,
`gc_cis_wc`, `gu_wobble`. Everything in the `edge` group and `gu_wobble_trans`
is `inferable = False` (manual annotation only).

Also in this module:

* `PAIR_SYMBOLS: dict[PairSymbol, LWSymbol]` — the table above.
* `LW_GROUPS: tuple[tuple[str, tuple[PairSymbol, ...]], ...]` — the picker's
  section order/copy, verbatim from the mockup:
  `("Canonical & wobble", (au_cis_wc, gc_cis_wc, gu_wobble, gu_wobble_trans))`
  and `("Edge-to-edge   ○ WC · □ Hoogsteen · ▷ Sugar   (● cis / ○ trans)",
  (ww_cis, ww_trans, wh_cis, wh_trans, ws_cis, ws_trans, hh_cis, hh_trans,
  hs_cis, hs_trans, ss_cis, ss_trans))`.
  **Do NOT add a bifurcated / water-mediated / single-H-bond section** — the user
  removed it from the mockup on purpose.
* `AUTO_BY_BOND: dict[str, PairSymbol]` = `{"gc": GC_CIS_WC, "au": AU_CIS_WC,
  "gu": GU_WOBBLE, "other": UNKNOWN}` (keys are `style._bond_type` outputs).
* `@dataclass(frozen=True) class PairStyleContext: pair_style: str;
  lw_default: str; render_style: str` — groups the 3 resolution knobs so
  `resolve_pair_symbol` stays at ≤4 params.
* `def resolve_pair_symbol(bond: str, override: str | None, ctx: PairStyleContext) -> PairSymbol`
  — the ONE precedence rule (see B).
* `def pair_key(i: int, j: int) -> str` -> `"8-17"` (normalized `min-max`) and
  `def parse_pair_key(key: str) -> tuple[int, int] | None` (returns None on
  anything malformed; callers skip). Used ONLY for JSON persistence; in memory
  the dict is keyed by the `(min, max)` int tuple.

### B. Precedence — the only rule, stated once

```
resolve_pair_symbol(bond, override, ctx):
    1. override is not None            -> PairSymbol(override)      # per-pair, wins over everything
    2. ctx.pair_style == "lw"          -> PairSymbol(ctx.lw_default) # document default symbol
    3. ctx.pair_style == "large"       -> LARGE
    4. ctx.pair_style == "circle"      -> CIRCLE
    5. ctx.pair_style == "auto"        -> LARGE            if ctx.render_style != "letters"
                                          AUTO_BY_BOND[bond] otherwise
```

Rule 5 is what makes this a **zero-regression default**: `pair_style` defaults to
`"auto"`, which in the spheres style is today's plain rung and in the letters
style is today's typed composition symbol — byte-identical output to what the
editor draws right now. Document it in the enum docstring and in the panel:
*"Auto — the render style's natural pair look, from base composition only."*

An explicit per-pair override survives a later quick-pick change (rule 1 above
rule 2/5) — the user annotated that pair; a global style switch must not silently
erase the annotation.

### C. Model state — `rna_draw/gui/model/pairs.py` (NEW, ~140 lines)

`class PairStyleMixin` (mixed into `EditorModel` in `core.py`, alongside
`StyleMixin`):

* State (declared in `EditorModel.__init__` in `core.py`, mirrored in
  `_typing.ModelState`): `_pair_symbols: dict[tuple[int, int], str]`.
* `set_pair_symbol(i, j, key) -> bool` — normalize `(min,max)`; return False (no
  write) when the two are not actually paired in `_pair_map` or `key` is not a
  `PairSymbol` value.
* `clear_pair_symbol(i, j) -> None`.
* `set_pair_symbol_on_selection(key) -> int` — assigns to the selected pair if
  one is selected, else to every pair with BOTH ends inside `_sel_indices`
  (a helix/motif/range selection); returns the number of pairs written.
* `pairs_in_selection() -> list[tuple[int, int]]` (helper for the above and for
  the popover's "Assigning to:" readout).
* `clear_pair_symbols() -> None` (whole structure).
* `pair_symbols` property -> a copy (`dict[tuple[int,int], str]`).
* `_prune_pair_symbols() -> None` — drop entries whose indices are out of range
  or no longer paired. Called from `io._adopt_document` and `io.relayout` after
  `_pair_map` is set: an annotation must never survive onto a pair that no longer
  exists (never-silent spirit).
* `_restore_pair_symbols(doc) -> None` — read `doc.extra["pair_symbols"]`
  (`{"8-17": "wh_cis"}`), skipping malformed keys/values exactly like
  `style._restore_region_styling` does for `color_overrides`.
* `decorate_pairs(pairs, seq, overrides, ctx) -> None` (module-level function,
  not a method) — for each pair dict from `build_scene`: set `pair["bond"]`
  (**move** the existing `_bond_type` loop out of `core.scene()` — do not
  duplicate it) and set `pair["symbol"] = resolve_pair_symbol(...).value`.
  `core.scene()` then calls this one function and gains no net length.

`core.scene()` also emits `data["selected_pair"] = list(self._sel_pair)` (or
omits the key when None), so a view can tint the selected pair's RUNG.

### D. Pair selection — `rna_draw/gui/model/selection.py` (+~30 lines)

A pair selection is **a new `sel_kind`, not a new concept**: it reuses the
existing highlighted-set machinery, so BOTH partners highlight for free.

* New state `_sel_pair: tuple[int, int] | None` (init in `core.py`, cleared in
  `_clear_selection`, added to `_typing.ModelState`).
* `select_pair(i, j) -> Selection | None` — returns None (and clears) when the two
  are not paired. Otherwise: `_clear_selection()`, then
  `_sel_indices = {i, j}`, `_sel_kind = "pair"`, `_sel_pair = (min, max)`.
  `_sel_start/_sel_end/_pivot` stay None -> **not rotatable, no handle armed**, so
  it cannot interact with Arrange's rotate/drag paths.
* `sel_pair` property.
* Every existing selection path (`select_at`, `select_indices`, `deselect`) calls
  `_clear_selection()` already, so they clear the pair selection automatically.
* Interaction with the STYLIZE `select_for_style_only` gate: a pair click is a
  SELECT, never a geometry gesture, so it is allowed under that gate by
  construction. Pair clicks are enabled ONLY in Stylize (see F).

### E. View band + persistence

`style.DEFAULT_VIEW` gains two keys (they ride the `StylePreset.extra["view"]`
band, so they round-trip through BOTH `.rnastyle.json` AND the document's inlined
preset, with no schema change):

* `"pair_style": "auto"` — `"large" | "auto" | "circle" | "lw"`.
* `"pair_lw_default": "ww_cis"` — the document-default LW symbol, used only when
  `pair_style == "lw"`.

`style.view_style()` passes both through into the scene's `style` block (so a
test can assert the round trip through `scene()`).

Per-pair overrides persist in the Document `extra` band, exactly mirroring
`color_overrides` (`io.to_document`): `doc.extra["pair_symbols"] = {"8-17":
"wh_cis", ...}` (sorted keys), restored in `io._adopt_document` by one added call
to `self._restore_pair_symbols(doc)` next to the existing
`self._restore_region_styling(doc)`.

Undo/redo: `history._capture_state` adds `"pair_symbols": dict(self._pair_symbols)`;
`_restore_state` restores it. (The quick-pick / LW default ride the preset, which
is already deep-copied by the snapshot.)

### F. Renderer — `rna_draw/gui/desktop/pair_symbols.py` (NEW, ~170 lines)

`scene_view.py` is already 984 lines and `RnaScene.build` is a ~190-line function
— it is **over the standard and must not grow**. All new drawing goes in this new
module; `RnaScene._pair_symbol`'s current body is **deleted** and replaced by a
delegation (leanness: no parallel implementation).

```
@dataclass(frozen=True) class Rung:  p_i: QPointF; p_j: QPointF; gap_i: float; gap_j: float
@dataclass(frozen=True) class RungStyle: color: QColor; width: float; node_r: float; z: float

def draw_pair_symbol(scene, rung: Rung, symbol: str, style: RungStyle) -> None
def _marker_item(kind: Marker, cx, cy, r, pen, filled) -> QGraphicsItem   # circle/square/triangle
def nearest_pair(segments, point: QPointF, threshold: float) -> tuple[int, int] | None
```

* `draw_pair_symbol` is fully table-driven off `PAIR_SYMBOLS[symbol].draw`:
  shorten the rung by the gaps; draw `lines` (1, or 2 parallel lines offset
  perpendicular by `max(1.2, node_r*0.16)` — today's `gc` code); then place
  markers: **1 marker -> midpoint; 2 markers -> at 1/3 and 2/3 along the drawn
  segment, `markers[0]` on the `i` side.** Filled vs open from `draw.filled`.
  Triangle points along the rung toward `j`. Marker radius `max(1.6, node_r*0.22)`
  (today's value).
* `RnaScene.build` changes (keep them SMALL and extracted):
  * cache `self._pair_segments: list[tuple[int, int, QPointF, QPointF]]` (raw nt
    centers) for every pair, in BOTH render branches, incl. crossing pairs —
    this is the hit-test index; expose `pair_segments()`.
  * spheres branch: `symbol == "large"` -> today's exact full-length line
    (unchanged code path, so the classic look and its tests are untouched);
    anything else -> `draw_pair_symbol` with `gap = draw_r` when spheres are shown,
    `0.0` when hidden.
  * letters branch: always `draw_pair_symbol` with the existing glyph gaps.
  * selected-pair emphasis: when `(i, j) == scene["selected_pair"]`, draw the rung
    in `SELECT_TEAL` at `width * 1.6` (both branches; one small helper
    `_rung_color(...)` to avoid an inline conditional in two places).
  Extract the pair loop from `build` into `RnaScene._build_pair_rungs(...)` so
  `build` gets SHORTER, not longer.
* `svg_export.export_scene_svg`: the tint-suppression dict becomes
  `{**scene, "selected": [], "selected_pair": None}` — one-line change, else an
  exported figure would carry the teal selected rung.

### G. Canvas interaction — `scene_view.py` + `modes.py` + `options_panel.py`

* `ModeMeta` gains `allow_pair_select: bool` — **True for STYLIZE only**
  (Arrange/Build False, so helix drags near a rung are untouched). `EditorOptions`
  gains the same flag; `MainWindow._apply_mode` pushes it (one line each).
* `RnaGraphicsView.mousePressEvent` order becomes:
  1. nearest nucleotide (existing `_nearest_nt`, threshold `node_r*1.6`) — a click
     ON a base still selects the base;
  2. **NEW:** if `options.allow_pair_select`, `nearest_pair(self._scene.pair_segments(),
     spos, node_r * 0.9)` — a click on the rung between two bases selects the PAIR;
  3. existing empty-space behavior (marquee / deselect).
* `_select_pair_at(i, j)`: clears `_pivot` and `_drag_residue`, calls
  `model.select_pair(i, j)`, `_rebuild()`, emits `selectionChanged`.
* New signal `pairSelected = QtCore.Signal(object)` (emits `(i, j)` or `None`) so
  the MainWindow can retarget the LW popover without reaching into the model.
* `floating_selection._readout_text` gains a `"pair"` case: `Pair 8·17 (GU)` —
  the base pair's 1-based positions.

### H. Panel UI (mockup-faithful, mode-accent-aware)

`style_panel.py` is 569 lines — already over the standard. It gains only ~6 lines
(instantiate + `addRow`); the widgets live in two new modules.

**`rna_draw/gui/desktop/pair_style_section.py` (NEW, ~160 lines)**
`class PairStyleSection(QWidget)` — the mockup's `segmini` + hint:
* 4 exclusive checkable `QToolButton`s in a `QButtonGroup`: `Large` | `−/=` | `○` |
  `LW…`, styled with the Stylize accent (`#3aa0ff`, from `modes.MODE_META` /
  `modes.soft_rgba` for the translucent active fill — reuse, do not re-derive).
* Signals: `styleSelected(str)` (`"large" | "auto" | "circle"`), `lwRequested()`
  (the `LW…` button, a toggle that shows/hides the popover).
* `set_style(name)` — programmatic sync without emitting (the `_loading` guard
  pattern from `StylePanel`); `LW…` shows as active whenever `pair_style == "lw"`.
* The mockup's hint label (wrapped, muted) + the honest-limit sentence (see §1
  above) + the `−/=` tooltip.
* The **Width slider is the EXISTING `_pct_slider("pair_pct", 0, 300)` row** in the
  "Base-pair style" group — do not add a second width control.
* Mounted at the TOP of `StylePanel._build_pair_style_group` as `f.addRow("Symbol",
  self._pair_style_section)`, above the existing color/width rows.

**`rna_draw/gui/desktop/lw_picker.py` (NEW, ~210 lines)**
`class LwPickerPopover(QFrame)` — the mockup's `lwmenu`. Modeled on
`FloatingSelectionPanel` (frameless themed card, child of `RnaGraphicsView.viewport()`,
`WA_ShowWithoutActivating`, `apply_theme(name)` from `theme.THEMES`):
* Pinned TOP-RIGHT of the canvas (mockup: `top:20px; right:16px; width:214px;
  max-height:400px; overflow:auto`) -> fixed width 214, a `QScrollArea` body,
  `place_top_right(viewport_rect)` (pure geometry, headless-testable).
* Header: `Base-pair symbol · Leontis–Westhof` / sub `Assign per pair (click a
  pair) or as the default` / the honest-limit notice (§3) / a live **target line**:
  `Assigning to: Pair 8·17` | `Helix 7–18 (6 pairs)` | `Default (all pairs)`.
* Body: built by looping `LW_GROUPS` — a section header per group, then one row per
  symbol = `glyph  label`, each a flat clickable row (`QToolButton`, left-aligned,
  hover = accent).
* Footer row: `Clear → back to Auto`.
* Signals: `symbolChosen(str key)`, `clearRequested()`, `closed()`.
* `set_target(kind, text)` updates the target line; `sync_default(key)` marks the
  current default row.

**`main_window.py` wiring (+~50 lines, in the existing Stylize page section):**
* `_build_lw_picker()` — construct as a child of `self._view.viewport()`, wire
  `symbolChosen` / `clearRequested` / `closed`, reposition on view resize +
  scrollbar moves (reuse the `_reposition_floating` pattern), hide on any mode
  switch away from Stylize (`_apply_mode`).
* `_on_pair_style(name)` -> `self._panel.set_view_values({"pair_style": name})`
  (the EXISTING bulk view-band path -> `visualChanged` -> `set_style` -> restyle;
  no new signal plumbing).
* `_on_lw_symbol(key)`:
  ```
  push_undo()
  if model.sel_pair:            n = model.set_pair_symbol(*model.sel_pair, key)   -> "Pair 8·17 → …"
  elif model.pairs_in_selection(): n = model.set_pair_symbol_on_selection(key)    -> "6 pairs → …"
  else: panel.set_view_values({"pair_style": "lw", "pair_lw_default": key})       -> "Default → …"
  view.restyle(); statusBar().showMessage(f"… (manual annotation)", 6000); _sync_edit_actions()
  ```
* `_on_selection` / a new `pairSelected` handler updates the popover's target line.

---

## Style Notes

* `RnaScene.build` (≈190 lines) and `style_panel.py` (569 lines) are **already
  over the standard**. This plan must make `build` *shorter* (extract
  `_build_pair_rungs`) and add ~6 lines to `style_panel`. Every genuinely new
  chunk of code goes into one of the 5 new ≤300-line modules.
* `draw_pair_symbol` is the one function at risk of exceeding 30 lines / complexity
  10. Keep it flat: it is `shorten -> draw lines -> place markers`, with
  `_marker_item` doing the shape switch. If it still runs long, split
  `_draw_rung_lines` from `_place_markers`. **No per-type `if/elif` chain anywhere
  in the renderer** — everything reads `PAIR_SYMBOLS[symbol].draw`.
* `resolve_pair_symbol` takes `(bond, override, ctx)` — 3 params, because the 3
  style knobs are grouped in `PairStyleContext` (≤4-param rule).
* `PairSymbol` values are a **persisted format**. Never rename a key; add new ones.
* Full type hints + Args/Returns/Raises docstrings on everything. `ruff check`,
  `ruff format`, `mypy`, `pytest` must all pass; new modules ≥90% coverage.

## Migration notes (green at every step)

* **M-1 (zero-regression default):** `pair_style="auto"` + resolution rule 5 makes
  the DEFAULT rendering byte-identical to today in both render styles. No existing
  test's expectations change.
* **M-2 (`tests/test_render_style.py::test_letters_mode_pair_symbols_present`
  asserts exactly 2 marker ellipses)** for the `_BOND_SS`/`_BOND_SEQ` hairpin
  (gu + other). Keep it green: AUTO's GU -> **open** circle (1 ellipse) and AUTO's
  `other` -> `UNKNOWN` = line + **filled dot** (1 ellipse). Same shapes, same
  counts; only the NAME and the docstring's false "LW cis-WC placeholder" claim
  change. Square/triangle markers are `QGraphicsRectItem`/`QGraphicsPolygonItem`
  and can only appear on a manual assignment, so no existing ellipse count moves.
* **M-3:** `rna_draw.overlap*` is FROZEN and untouched — this feature is
  display-only: no coordinate, no `node_r`, no checker call changes.
* **M-4:** export `PairSymbol`, `PAIR_SYMBOLS`, `LW_GROUPS`, `resolve_pair_symbol`
  from `rna_draw/gui/model/__init__.py` (tests + desktop import from there).

## Files

| File | Action | Lines Est. | What |
|------|--------|-----------|------|
| `rna_draw/gui/model/basepair.py` | create | ~180 | Enums, `LWSymbol`/`DrawSpec` tables, `LW_GROUPS`, `AUTO_BY_BOND`, `resolve_pair_symbol`, `pair_key`/`parse_pair_key` |
| `rna_draw/gui/model/pairs.py` | create | ~140 | `PairStyleMixin` (overrides, prune, restore) + `decorate_pairs` |
| `rna_draw/gui/model/core.py` | edit | +8/−12 | `_pair_symbols`/`_sel_pair` init; mix in `PairStyleMixin`; `scene()` calls `decorate_pairs` (existing bond loop MOVES out) + emits `selected_pair` |
| `rna_draw/gui/model/selection.py` | edit | +30 | `select_pair`, `sel_pair`, `_sel_pair` in `_clear_selection`, `"pair"` kind |
| `rna_draw/gui/model/style.py` | edit | +6 | `DEFAULT_VIEW["pair_style"]`, `["pair_lw_default"]`; pass through `view_style` |
| `rna_draw/gui/model/io.py` | edit | +6 | `to_document` writes `extra["pair_symbols"]`; `_adopt_document`/`relayout` restore + prune |
| `rna_draw/gui/model/history.py` | edit | +2 | capture/restore `pair_symbols` |
| `rna_draw/gui/model/_typing.py` | edit | +6 | `_pair_symbols`, `_sel_pair`, `_restore_pair_symbols`, `_prune_pair_symbols` |
| `rna_draw/gui/model/__init__.py` | edit | +4 | re-export the taxonomy |
| `rna_draw/gui/desktop/pair_symbols.py` | create | ~170 | `Rung`/`RungStyle`, `draw_pair_symbol`, `_marker_item`, `nearest_pair` |
| `rna_draw/gui/desktop/scene_view.py` | edit | +40/−45 | `_pair_segments` cache + `pair_segments()`, `_build_pair_rungs` extraction, `_pair_symbol` deleted → delegate, `_nearest_pair`, `_select_pair_at`, `pairSelected` signal |
| `rna_draw/gui/desktop/pair_style_section.py` | create | ~160 | Quick-pick segmented control + honest-limit hint |
| `rna_draw/gui/desktop/lw_picker.py` | create | ~210 | The `lwmenu` popover (canvas-anchored, themed, scrollable) |
| `rna_draw/gui/desktop/style_panel.py` | edit | +6 | mount `PairStyleSection` in the "Base-pair style" group |
| `rna_draw/gui/desktop/modes.py` | edit | +4 | `ModeMeta.allow_pair_select` (STYLIZE only) |
| `rna_draw/gui/desktop/options_panel.py` | edit | +3 | `EditorOptions.allow_pair_select` |
| `rna_draw/gui/desktop/main_window.py` | edit | +50 | popover build/wire/position, `_on_pair_style`, `_on_lw_symbol`, status messages, `_apply_mode` flag |
| `rna_draw/gui/desktop/floating_selection.py` | edit | +3 | `"pair"` readout case |
| `rna_draw/gui/desktop/svg_export.py` | edit | +1 | blank `selected_pair` on export |
| `tests/test_basepair_symbols.py` | create | ~220 | taxonomy, resolution, model, persistence, undo (no Qt) |
| `tests/test_editor_pair_style.py` | create | ~220 | renderer, hit-test/selection, panel, popover, SVG (offscreen Qt) |

## Steps

1. [ ] **Taxonomy** — `basepair.py` + re-exports.
   - Test (T-1): every `PairSymbol` has a `PAIR_SYMBOLS` entry; every `LW_GROUPS`
     member exists; keys are unique; `LW_GROUPS` has EXACTLY the mockup's 4+12 rows
     and **no bifurcated/water/single-H-bond entries**.
   - Test (T-2): `pair_key(17, 8) == "8-17"`; `parse_pair_key` round-trips and
     returns `None` for `""`, `"x-1"`, `"1"`, `"1-2-3"`.
   - Verify: `mypy` clean, `ruff` complexity ≤10.

2. [ ] **Resolution rule** — `resolve_pair_symbol` + `PairStyleContext`.
   - Test (T-3): the 5 precedence rules, incl. an override beating `pair_style`.
   - Test (T-4, THE HONEST-LIMIT TEST): for every bond in `{gc, au, gu, other}` and
     both render styles, `resolve_pair_symbol(bond, None, ctx(pair_style="auto"))`
     returns a symbol with `edge_i is None and edge_j is None and orientation is
     None and inferable is True`. **AUTO can never invent an edge or a cis/trans.**
   - Test (T-5): `pair_style="auto"` + `render_style="spheres"` -> `LARGE`;
     `+ "letters"` -> `AUTO_BY_BOND[bond]` (the zero-regression default).

3. [ ] **Model state + scene** — `pairs.py`, `core.py`, `style.py` view keys.
   - Test (T-6): `set_pair_symbol` on a real pair writes; on an unpaired /
     out-of-range / non-existent pair returns False and writes nothing.
   - Test (T-7): `scene()["pairs"]` carries `symbol` per pair; an assigned pair
     shows its key while its neighbours keep the AUTO value; `bond` is unchanged
     from today (the existing `test_render_style` bond tests must still pass).
   - Verify: full suite green (1590 tests) — nothing rendered differently yet.

4. [ ] **Selection** — `select_pair` / `sel_pair` / `"pair"` kind.
   - Test (T-8): `select_pair(8, 17)` -> `sel_indices == [8, 17]`,
     `sel_kind == "pair"`, `selection is None` (not rotatable), `pivot is None`;
     `scene()["selected"] == [8, 17]` and `scene()["selected_pair"] == [8, 17]`.
   - Test (T-9): a subsequent `select_at(...)` / `deselect()` clears `sel_pair`.

5. [ ] **Persistence + undo** — `io.py`, `history.py`, `_typing.py`.
   - Test (T-10, REQUIRED): assign `wh_cis` to pair (8,17) -> `to_document()` ->
     `from_document()` -> the symbol is still on (8,17) and `scene()` still resolves
     it; a `pair_style="lw"` + `pair_lw_default` also survives (they ride the preset).
   - Test (T-11): `push_undo(); set_pair_symbol(...); undo()` removes it; `redo()`
     restores it.
   - Test (T-12): `_prune_pair_symbols` drops an annotation whose pair no longer
     exists after a `relayout`/`_adopt_document` onto a different structure.

6. [ ] **Renderer** — `pair_symbols.py`, `scene_view` delegation + `_build_pair_rungs`.
   - Test (T-13): letters style, default view -> STILL exactly 2 marker ellipses on
     the `_BOND_SS` hairpin (M-2 guard; the existing test must pass untouched).
   - Test (T-14): assign `hh_cis` -> a `QGraphicsRectItem` (square) appears; `ss_trans`
     -> a `QGraphicsPolygonItem` (triangle), unfilled; `gc_cis_wc` -> 2 parallel lines.
   - Test (T-15): the SPHERES style honors an assigned symbol (markers appear) while
     an unassigned scene draws exactly today's plain rungs.
   - Verify: `RnaScene.build` is SHORTER than before; `ruff` complexity ≤10.

7. [ ] **Hit-test + canvas interaction** — `nearest_pair`, `_select_pair_at`,
   `allow_pair_select` (Stylize only).
   - Test (T-16): a scene-space point on the midpoint of the (8,17) rung resolves to
     `(8, 17)`; a point on a nucleotide resolves to the NT (nt wins); a point far
     from everything -> `None`.
   - Test (T-17): with `allow_pair_select=False` (Arrange), a rung click does NOT
     select a pair (existing Arrange interaction tests stay green).
   - Test (T-18): after a pair click in Stylize, the selected pair's rung draws in
     teal and BOTH partners are in `scene()["selected"]`.

8. [ ] **Panel quick picks** — `pair_style_section.py` + `style_panel` mount.
   - Test (T-19): clicking `−/=` writes `pair_style="auto"` into the view band and
     emits `visualChanged`; `Large`/`○` likewise; the section syncs from a loaded
     preset without re-emitting.
   - Test (T-20): the honest-limit hint text is present and mentions "composition"
     and "not inferable" (guard against someone quietly deleting it).

9. [ ] **LW popover + MainWindow wiring** — `lw_picker.py`.
   - Test (T-21): the popover lists exactly the 16 mockup rows in the mockup's order
     and shows NO bifurcated/water/single-H-bond row.
   - Test (T-22): with a pair selected, `symbolChosen("wh_cis")` assigns to THAT pair
     only, is undoable in ONE step, and the status bar says "manual annotation".
   - Test (T-23): with nothing selected, `symbolChosen("ww_trans")` sets the DOCUMENT
     DEFAULT (`pair_style="lw"`, `pair_lw_default="ww_trans"`) and every unassigned
     pair adopts it — while an already-assigned pair KEEPS its own symbol.
   - Test (T-24): the popover is hidden when the mode leaves Stylize.

10. [ ] **SVG export** — blank `selected_pair`.
    - Test (T-25): an exported SVG of a scene with an assigned `hh_cis` contains the
      extra marker geometry and NO teal selection tint.
    - Verify: `pytest --cov` ≥90% on the 5 new modules; full 1590-test suite green.

## Risks

* **The 2-ellipse letters test (M-2)** is the tightest constraint. If the coder
  "fixes" the UNKNOWN marker by removing it, `test_letters_mode_pair_symbols_present`
  goes red. Keep the glyph; change only the name/docstring/tooltip.
* **Rung hit-test vs. helix drag.** Gated to Stylize via `allow_pair_select`, so
  Arrange is untouched — but if a later mode enables it, re-check that a rung click
  cannot arm a rotate (it cannot today: `select_pair` leaves `_pivot` None).
* **Two-marker placement (1/3, 2/3)** is a rendering CHOICE, not the literal LW
  convention (which uses one half-and-half glyph). It is unambiguous, matches the
  mockup's two-glyph rows, and is trivially swappable later — call it out in the
  `DrawSpec` docstring.
* **`pair_style` naming is persisted.** `"auto" | "large" | "circle" | "lw"` and the
  16 symbol keys enter `.rnastyle.json` / `.rnadoc.json` the moment this ships.
* **Out of scope (say so in the PR):** importing real LW types from DSSR/FR3D or an
  RNA-2D-JSON `basePairType` field. The `LWSymbol` table + the per-pair override dict
  are exactly the landing zone for that later stage — an importer just writes the
  same `_pair_symbols` dict.
