# Stylize redesign — IMPLEMENTATION PLAN (3 independently-committable stages)

**Authoritative spec:** `.claude/plans/stylize-redesign-spec.md` (read it).
**Visual truth:** `.claude/mockups/stylize_redesign.html` (read it).
This file is the coder's handoff: what to build, where, and every test that must change.

## Goal

Stylize gets (1) a teal RING selection + outer RED overlap HALO that compose instead of
overwriting the fill, (2) one unified click-then-widen selection with a scope breadcrumb
(the "Click selects" combo is deleted from Stylize only), and (3) a 3-pinned / 4-folded /
Advanced menu — with all new logic in NEW modules so `main_window.py` and `scene_view.py`
both SHRINK.

## Non-negotiables (verify each before you call a stage done)

- **STYLIZE ONLY.** Arrange and Build keep `select_at(index, granularity)` and
  `ArrangePanel.gran_combo` exactly as they are. `EditorOptions.granularity` still exists and
  still drives Arrange/Build.
- **Display-only.** Do not touch `rna_draw.overlap*`, `rna_draw.layout*`, or any coordinate.
  No new geometry, no re-layout, no change to the never-silent overlap COMPUTATION (only to
  how it is DRAWN).
- **New render invariant (assert it):** a selected residue's FILL is byte-identical to its
  unselected fill. Same for its outline pen. The ring is the ONLY difference.
- **Mode gates need REAL mouse-event tests.** A test that asserts a flag got copied onto
  `EditorOptions` is worthless (mutation-proved twice). Every gate below has a
  `QMouseEvent`-driven test that FAILS if the gate line is deleted.
- **Reuse the landed base-pair work** (`gui/model/basepair.py`, `pairs.py`,
  `desktop/pair_symbols.py`, `lw_picker.py`, `pair_style_section.py`, `select_pair`,
  `sel_kind == "pair"`, `allow_pair_select`, the rung hit-test). The card's "pair" branch IS
  `PairStyleSection` + `LwPickerPopover`, relocated — do not re-implement either.
- All 1649 tests stay green except the ones listed under "Test updates" (update, don't delete).

---

# Stage 1 — Ring highlight + outer red halo (render only)

## Design

New module **`rna_draw/gui/desktop/highlight.py`** (~90 lines) — the single home for the
selection/overlap marks and their colors:

```
SELECT_TEAL: QColor   # from theme.SELECT_TEAL ("#1fb6a6") — ONE definition, not two
OVERLAP_RED: QColor   # "#e5484d"

RING_GAP_FRAC   = 0.19   # ring radius = r + max(1.5, r*RING_GAP_FRAC)
RING_WIDTH_FRAC = 0.26   # ring pen width = max(1.6, r*RING_WIDTH_FRAC)
HALO_GAP_FRAC   = 0.45   # halo radius > ring radius (they must never coincide)
HALO_WIDTH_FRAC = 0.24
HALO_ALPHA      = 140

def add_selection_ring(scene, center: QPointF, radius: float) -> QGraphicsEllipseItem
def add_overlap_halo(scene, center: QPointF, radius: float) -> QGraphicsEllipseItem
```

Both draw a **stroked, unfilled** ellipse (`QBrush(Qt.NoBrush)`), carry **no** `_NT_INDEX_KEY`
(so they never enter the nt hit-test), ring `zValue = 3`, halo `zValue = -1`.

`scene_view.py` changes:
- `from .highlight import OVERLAP_RED, SELECT_TEAL, add_overlap_halo, add_selection_ring` and
  **re-export both colors** (`SELECT_TEAL`/`OVERLAP_RED` stay importable from `scene_view` —
  existing tests import them from there). Delete the local `QColor` literals.
- Spheres branch (`build`, currently lines ~239-269): the fill is **always**
  `QColor(n.get("fill", default_fill))`; the pen is **always** `QPen(edge_col, edge_w)`.
  Delete the `if idx in overlaps: fill = OVERLAP_RED / elif selected: fill = SELECT_TEAL`
  ladder and the `edge = SELECT_TEAL if selected` line. Then, per nt:
  `if idx in overlaps: add_overlap_halo(...)` and `if selected: add_selection_ring(...)`,
  both at `draw_r` (they draw even when `show_spheres` is False — a hidden disk must still
  be selectable-and-visible).
- Letters branch (`_build_letters`, lines ~353-387): the glyph color is **always** its own
  `fill`. Delete the `OVERLAP_RED`/`SELECT_TEAL` ladder. After the glyph loop (so `glyph_r[i]`
  is measured), add a second pass: for each selected/overlapping index, ring/halo at
  `max(glyph_r[idx], node_r * 0.6)` — the glyph's circular footprint (spec §1).
- Selected PAIR rung stays exactly as-is (`_rung_color` → teal + 1.6x width). Do not touch it.
- `show_overlaps=False` must still suppress the halo (the flag already gates the `overlaps`
  set — keep that single choke point).
- **Extract** the nt-disk loop out of `build()` into a new private
  `RnaScene._build_disks(nts, pos, scene, selected_set, overlaps, style_bits)`. `build()` is
  already ~175 lines; this stage must not grow it.

`svg_export.py`: no code change needed — it already builds with `selected=[]`,
`selected_pair=None`, `show_overlaps=False`, so no ring and no halo are exported. Add the
assertion (below) that proves it.

## Files (Stage 1)

| File | Action | Lines | What |
|---|---|---|---|
| `rna_draw/gui/desktop/highlight.py` | create | ~90 | ring + halo drawing, the two colors |
| `rna_draw/gui/desktop/scene_view.py` | edit | -25 net | use highlight.py; `_build_disks` extraction |
| `tests/test_stylize_highlight.py` | create | ~150 | the new invariants |
| `tests/test_editor_options.py` | edit | ~10 | `_red_disk_count` → halo counter |
| `tests/test_render_style.py` | edit | ~15 | letters selection test |
| `tests/test_editor_svg_export.py` | edit | ~3 | also assert no halo red |
| `tests/test_editor_styling.py` | edit | ~4 | drop the stale "teal tint masks fill" comments |

## Steps (Stage 1)

1. [ ] Create `highlight.py`; make `theme.SELECT_TEAL` its only source of the teal hex.
   - Test: `test_ring_and_halo_radii_never_coincide` (halo r > ring r at r=6, 10, 30).
2. [ ] Rewrite the spheres branch + extract `_build_disks`.
   - Test: **`test_selected_disk_fill_is_identical_to_unselected`** — build the scene twice
     (with and without `scene["selected"]`), compare `brush().color().rgb()` AND
     `pen().color().rgb()` for EVERY disk. This is the whole point of the change.
   - Test: `test_selected_disk_gets_exactly_one_ring` (ellipse, `NoBrush`, teal pen, no nt key).
   - Test: `test_selection_and_overlap_compose` — an index that is BOTH selected and
     overlapping yields a teal ring AND a red halo AND its original fill.
   - Test: `test_ring_drawn_even_when_show_spheres_off`.
3. [ ] Rewrite the letters branch (second pass after `glyph_r` is measured).
   - Test: `test_letters_selected_glyph_keeps_its_own_color` + ring count == len(selected).
4. [ ] Update the 4 existing test files (see "Test updates — Stage 1").
   - Verify: `ruff` complexity ≤10 on `_build_disks`, `pytest -q` fully green.

## Test updates — Stage 1 (exhaustive)

| Test | Why it breaks | Update |
|---|---|---|
| `tests/test_editor_options.py::_red_disk_count` (line 42, used at 118/144/158/163/167/179/181/212) | overlap is no longer a red **brush fill** | rename to `_overlap_marks(qscene)`; count ellipse items whose **pen** color == `OVERLAP_RED` and `data(_NT_INDEX_KEY) is None`. All 8 call-site assertions (`== 0` / `> 0`) stay as they are. |
| `tests/test_render_style.py::test_letters_mode_selection_and_overlap_tint` (line 163) | letters are no longer tinted teal | rename `test_letters_mode_selection_rings_the_glyph`; assert the selected glyphs' text brush == their own fill (NOT `SELECT_TEAL`) and that exactly `len(selected)` teal ring ellipses exist. |
| `tests/test_editor_styling.py` (lines 41, 58-ish) | the `model.deselect()  # so the transient teal tint does not mask the fill` comments are now false | delete the misleading comments (the assertions read `model.scene()["nucleotides"][i]["fill"]`, which was never teal — they stay green either way). |
| `tests/test_editor_svg_export.py::(line 64-72)` | still green | ADD: `assert OVERLAP_RED.name() not in text.lower()` after driving the model into an overlap, proving the halo is not exported either. |
| `tests/test_editor_pair_style.py::test_stylize_pair_click_selects_pair_and_tints_teal` (232) | **stays green** — it counts `QGraphicsLineItem`s; rings are ellipses | no change (re-run to confirm). |

**Nothing else in the suite asserts a teal selected fill** — grep for `SELECT_TEAL` /
`OVERLAP_RED` / `brush().color()` was exhaustive. Re-run the grep before you start; if a new
hit appeared, add it to this table.

---

# Stage 2 — Unified selection + scope breadcrumb (Stylize only)

## Scope / breadcrumb data model

New module **`rna_draw/gui/model/scope.py`** (~200 lines) — frontend-agnostic, headlessly
testable, added as a 9th mixin on `EditorModel` (same pattern as `SelectionMixin`):

```python
@dataclass(frozen=True)
class Scope:
    key: str      # "residue" | "pair" | "helix" | "loop" | "all"
    label: str    # "Residue 20" | "Pair 8·17" | "Helix" | "Junction" | "All"
    active: bool  # is this the CURRENT selection's scope

class ScopeMixin:
    def click_select(self, index: int, additive: bool = False) -> Selection | None
    def select_scope(self, key: str) -> Selection | None      # breadcrumb chip jump
    def scope_path(self) -> list[Scope]                       # [] when no anchor
    @property
    def sel_anchor(self) -> int | None
```

**New state:** `_sel_anchor: int | None` — the residue the current selection was resolved
FROM. Add it to `core.EditorModel.__init__`, to `_typing.ModelState`, and reset it in
`selection._clear_selection` (that method is the one choke point — do not add a second).
Not captured by undo (selection never is).

**Selection kinds after this stage:** `residue` | `pair` | `helix` | `loop` | `all` (Stylize
scopes) + `motif` | `range` (Arrange's granularity path + box select — untouched).

- `helix` here = the WHOLE PHYSICAL helix (both strands of the maximal stacked run) via the
  EXISTING `SelectionMixin._helix_indices` — **reuse it, do not write a second walker**.
  It sets NO `_pivot`/`_sel_start`/`_sel_end`, so `model.selection is None`,
  `can_flip()` is False, and no rotate can ever arm off a Stylize helix scope.
  **Regression test required:** `test_stylize_helix_scope_arms_no_rotation`.
- `loop` = the enclosing `Loop`'s `members` + the endpoints of its child branches (same set
  `_select_motif` builds for an unpaired nt — factor that set-building into one shared
  private helper rather than copying it).
- `all` = every index.

**Widen ladder** (exactly the mockup's `clickNt`):

| current kind | clicked index is in the selection → widen to |
|---|---|
| `residue` | `helix` if `pair_map[i] != -1`, else `loop` |
| `pair` | `helix` |
| `helix` | `all` |
| `loop` | `all` |
| `all` | **deselect** (the cycle ends) |
| `range` (hand-picked / box) | not a widen — plain click REPLACES with `residue` |

Plain click on an index NOT in the current selection → always `residue` (replace).

**Breadcrumb** (`scope_path()`, built from the anchor, only scopes that EXIST there):
1. `Residue N` (always; N is 1-based)
2. `Pair` — only if `pair_map[anchor] != -1`
3. `Helix` — only if `pair_map[anchor] != -1`
4. loop label — only if `pair_map[anchor] == -1`; label from the `Loop`'s shape:
   `closing_pair is None` → `"Exterior"`; `len(children) == 0` → `"Hairpin"`;
   `== 1` → `"Interior loop"`; `>= 2` → `"Junction"`
5. `All` (always)

A paired residue is in a helix and NOT on a loop, and vice-versa — so a breadcrumb never
offers both (matches the mockup). `scope_path()` returns `[]` when `_sel_anchor is None`
(a hand-picked set has no scope path — spec §2).

**Multi-select:** `click_select(i, additive=True)` toggles membership and delegates to the
EXISTING `select_indices` (kind `"range"`, `_sel_anchor = None`):
- nothing selected → plain `residue` select;
- `i` not in the set → set ∪ {i};
- `i` in the set → set \ {i} (shift-click removes);
- result empty → `deselect()`; result of size 1 → `residue` select (so the breadcrumb + full
  residue verbs come back, as in the mockup's `addToSel`).

**Deliberate deviation from the spec's letter (flag this in review):** the spec names a new
kind `"multi"`. We REUSE the existing `"range"` kind instead — a shift-clicked set and a
box-selected set are behaviorally identical (no scope path, common verbs only, no pivot), so a
second kind would be a duplicate concept. Everything the spec asks of `"multi"` (no
breadcrumb, common verbs only) is satisfied by `"range"` + `sel_anchor is None`.

## View wiring

- `EditorOptions` gains **`unified_select: bool = False`**; `ModeMeta` gains
  **`unified_select: bool = False`**, True for `STYLIZE` only. `_apply_mode` copies it like
  the other flags. (It keeps copying `granularity` from `ArrangePanel` — Arrange still needs it.)
- `MODE_META[STYLIZE].allow_box_select` → **True** (spec §2: "Drag on empty → box select").
  See the gate-test swap below.
- `RnaGraphicsView.mousePressEvent`: on a nucleotide hit, branch —
  `self._select_unified(idx, additive=shift)` when `self._options.unified_select`, else the
  existing `self._select_at(idx)` + `self._arm_rotate(spos)`. `_select_at` is UNCHANGED
  (Arrange/Build own it).
- New `RnaGraphicsView._select_unified(idx, additive)` (~15 lines): clears pivot + residue
  drag (a Stylize click can never arm a geometry gesture), calls
  `model.click_select(idx, additive)`, rebuilds, emits `selectionChanged`.
- **Bug fix inside `_finish_box`:** when the marquee encloses nothing, call `model.deselect()`
  instead of `select_indices(set())` (which leaves `sel_kind == "range"` with an empty set and
  a card that thinks something is selected). One line, benefits Arrange too.
- **Shrink `scene_view.py`:** move the marquee (`_box_begin` / `_box_update` / `_box_finish` /
  the `_sel_rect` + `_box_origin_scene` + `_box_additive` state) into a new
  **`rna_draw/gui/desktop/marquee.py`** (~80 lines, class `Marquee` holding the
  `QGraphicsRectItem`; `RnaGraphicsView` keeps `_finish_box` because it touches the model).
  Keep `view._sel_rect` as a read-only property delegating to `marquee.item` — `test_mode_shell`
  and `test_editor_theme` assert on it.

## Files (Stage 2)

| File | Action | Lines | What |
|---|---|---|---|
| `rna_draw/gui/model/scope.py` | create | ~200 | `Scope`, `ScopeMixin` (click_select / select_scope / scope_path) |
| `rna_draw/gui/model/core.py` | edit | +5 | mixin + `_sel_anchor` init |
| `rna_draw/gui/model/selection.py` | edit | +2 | reset `_sel_anchor` in `_clear_selection`; share the loop-member helper |
| `rna_draw/gui/model/_typing.py` | edit | +1 | `_sel_anchor` |
| `rna_draw/gui/model/__init__.py` | edit | +2 | export `Scope` |
| `rna_draw/gui/desktop/marquee.py` | create | ~80 | the box-select rect item (moved out of scene_view) |
| `rna_draw/gui/desktop/scene_view.py` | edit | -55 net | `_select_unified`, marquee extraction, empty-box fix |
| `rna_draw/gui/desktop/modes.py` | edit | +4 | `unified_select`; Stylize `allow_box_select=True` |
| `rna_draw/gui/desktop/options_panel.py` | edit | +3 | `unified_select` field + docstring |
| `rna_draw/gui/desktop/main_window.py` | edit | +1 | copy the flag in `_apply_mode` |
| `tests/test_stylize_select.py` | create | ~230 | scope model + REAL mouse gate tests |

## Steps (Stage 2)

1. [ ] `scope.py`: `Scope`, the loop-label classifier, `scope_path`, `_apply_scope`,
   `_widen_from`, `click_select`, `select_scope`. Keep each ≤30 lines / complexity ≤10 —
   `click_select` must delegate (`if additive: return self._toggle_index(i)`).
   - Test (headless, no Qt): `test_scope_path_for_paired_residue_offers_pair_and_helix_not_loop`,
     `test_scope_path_for_unpaired_residue_offers_the_loop_not_a_pair`,
     `test_scope_path_labels_hairpin_vs_junction_vs_interior`,
     `test_scope_path_is_empty_for_a_hand_picked_set`.
2. [ ] The widen ladder + multi toggle.
   - Test: `test_second_click_on_a_paired_residue_widens_to_the_whole_helix`,
     `test_second_click_on_an_unpaired_residue_widens_to_its_loop`,
     `test_third_click_widens_to_all_and_a_fourth_deselects`,
     `test_click_elsewhere_replaces_rather_than_widens`,
     `test_shift_click_adds_then_removes_and_collapses_back_to_residue`,
     **`test_stylize_helix_scope_arms_no_rotation`** (`model.selection is None`,
     `can_flip() is False`, `pivot is None`).
3. [ ] `marquee.py` extraction (pure move; no behavior change) + the empty-box deselect fix.
   - Test: `test_empty_marquee_deselects_instead_of_selecting_an_empty_range`.
   - Verify: `tests/test_editor_select_io.py` and `tests/test_editor_theme.py` still green.
4. [ ] View/mode wiring + the gates.
   - **Gate test A (real mouse):** `test_arrange_click_twice_never_widens` — in ARRANGE, two
     real `QMouseEvent` clicks on the same nt leave `sel_kind` at the granularity's answer
     (`"helix"` by default) and NEVER `"all"`. Deleting the `unified_select` branch makes this
     fail.
   - **Gate test B (real mouse):** `test_stylize_ignores_the_arrange_granularity_combo` — set
     `gran_combo` to `"Motif"`, switch to STYLIZE, one real click on an unpaired nt →
     `sel_kind == "residue"` (not `"motif"`). Proves Stylize does not read `granularity`.
   - **Gate test C (real mouse):** `test_stylize_shift_click_adds_a_second_residue` — real
     click, then a real Shift-click on another nt → `sel_kind == "range"`, 2 indices.
   - **Gate test D (real mouse):** `test_stylize_click_never_arms_a_drag_or_rotate`
     (`_drag_residue is None`, `_rotating is False`) — replaces the old
     `test_stylize_click_selects_but_never_arms_a_drag`.
   - Reuse the `_click(view, scene_pt)` helper and the `win_stylize` fixture from
     `tests/test_editor_pair_style.py` (copy them into the new file's header — they are 20
     lines; do NOT add a conftest just for this).

## Test updates — Stage 2 (exhaustive)

| Test | Why | Update |
|---|---|---|
| `tests/test_mode_shell.py::test_stylize_click_selects_but_never_arms_a_drag` (~177) | drives `_select_at` + the gran combo, which Stylize no longer uses | rewrite as a REAL mouse click in Stylize asserting `sel_kind == "residue"`, `_drag_residue is None`, `_rotating is False` (== Gate test D; move it to `test_stylize_select.py` and delete it here). |
| `tests/test_mode_shell.py::(the "empty-space drag in Stylize starts no marquee" gate, ~294-312)` | Stylize now HAS box select | **Do not delete the gate — move it to BUILD** (`allow_box_select=False` there): "an empty-space drag in Build starts no marquee; `view._sel_rect is None`; fails if the `allow_box_select` gate is deleted". Then add the Stylize-positive counterpart in `test_stylize_select.py`. Net: the gate stays mutation-proved. |
| `tests/test_mode_shell.py::(the flags tuple assertions, ~“(opts.allow_rotate, opts.allow_box_select, opts.allow_residue_drag) == …”)` | Stylize's `allow_box_select` flips to True | update the expected tuple for STYLIZE only. |
| `tests/test_mode_shell.py::test_stylize_selection_styling_widgets_refresh_on_mode_show` | uses `win._sel_readout` / `_sel_apply_widgets` | leave it green in Stage 2; it is rewritten in **Stage 3** against the card. |
| `tests/test_editor_interaction.py` (b)/(d), `tests/test_arrange_panel.py`, `tests/test_arrange_ops.py`, `tests/test_editor_select_io.py` | Arrange path | **must stay green untouched** — if any of these need editing, you broke Arrange. |

---

# Stage 3 — Contextual card + menu restructure

## Design

**`rna_draw/gui/desktop/breadcrumb.py`** (~70 lines) — `ScopeBreadcrumb(QWidget)`: renders
`list[Scope]` as `Residue 20 › Junction › All` chips (reuse the `#segButton` QSS objectName
the theme already styles); `set_path(scopes)`; emits `scopeChosen(str)`. Hidden when the path
is empty.

**`rna_draw/gui/desktop/selection_card.py`** (~220 lines) — `SelectionCard(QWidget)`: the
pinned card at the TOP of the Stylize panel (NOT a `CollapsibleSection`).
`refresh(kind: str | None, count: int, label: str, path: list[Scope])` swaps a
`QStackedWidget`/show-hide of verb rows:

| `sel_kind` | verbs |
|---|---|
| `None` (empty) | dashed empty-state label: "Nothing selected. Click a base — or a pair rung." |
| `residue` | Fill swatch+apply · Highlight swatch+apply · Clear color · Clear highlights |
| `pair` | **a second `PairStyleSection` instance** (Large · −/= · ○ · LW…) wired PER-PAIR |
| `helix` | Fill all · Highlight · the same `PairStyleSection` (applies to every pair in the helix) |
| `loop` / `all` | Fill · Highlight · Clear |
| `range` | Fill · Highlight only (the verbs common to every member) |

Signals: `colorRequested(str)`, `highlightRequested(str)`, `clearColorRequested()`,
`clearHighlightsRequested()`, `pairSymbolRequested(str)`, `lwRequested()`, `scopeChosen(str)`.

Per-pair quick-pick mapping (**no new model API needed**):
`"large"` → `set_pair_symbol_on_selection("large")`; `"circle"` → `..."circle"`;
`"auto"` → `clear_pair_symbol(...)` on the selected pair / every pair in the selection
(reverting to the document default resolution); `LW…` → show `LwPickerPopover`.
Give `PairStyleSection.__init__` an optional `show_hint: bool = True` so the card's instance
can hide the long honest-limit paragraph (the popover still carries the notice).

**`rna_draw/gui/desktop/stylize_actions.py`** (~200 lines) — `StylizeActions`, mirroring the
EXISTING `ArrangeActions` pattern. Owns the `SelectionCard`, the `FloatingSelectionPanel`, and
the `LwPickerPopover`, and holds every model mutation that `MainWindow` currently carries:
`apply_color`, `apply_highlight`, `clear_styling`, `on_pair_symbol`, `on_lw_symbol`,
`on_lw_clear`, `sync_lw_picker`, `refresh(model)` (card + floating + breadcrumb),
`on_scope_chosen(key)` → `model.select_scope(key)` → `view.restyle()`.
Every mutation keeps today's `push_undo()` → mutate → `view.restyle()` → `_sync_edit_actions()`
shape (one undo entry per action).

**DELETE `rna_draw/gui/desktop/selection_styling.py`** and its `CollapsibleSection`
("Selection styling" stops being a section — spec §3). Its widgets are absorbed by the card.

**Floating popover shrinks to 3 chips** (spec §3): color · highlight · clear. Strip the extra
rows from `FloatingSelectionPanel`; keep its signals, `place_near`, and theming.

**LW picker anchoring fix** (spec: it currently covers the left panel): new
**`rna_draw/gui/desktop/popover.py`** (~55 lines) with
`clamp_near(size: QSize, anchor: QRect, viewport: QRect, gap: int, edge: int) -> QPoint` —
extracted from `FloatingSelectionPanel.place_near`. `FloatingSelectionPanel` AND
`LwPickerPopover` both call it; `LwPickerPopover` gains
`place_near(anchor_rect, viewport_rect)` and is anchored to the SELECTED PAIR's
`view.selection_view_rect()` (falling back to a clamped top-right when nothing is selected).
Delete the unclamped `place_top_right` math.
- Test: `test_lw_picker_stays_inside_the_viewport` (tiny viewport → x ≥ 0, fully inside);
  `test_lw_picker_anchors_next_to_the_selected_pair`.

**Menu restructure in `StylePanel`** (spec §4). `style_panel.py` is 583 lines and must come
down; split the two pinned blocks out:
- **`rna_draw/gui/desktop/render_section.py`** (~90) — `RenderSection`: segmented
  `Spheres | Letters` (the "beautiful buttons", `#segButton` QSS) + Show spheres / Show
  letters toggles. Emits `viewChanged(dict)`. **Keep the attribute `_render_style_cb`
  working**: expose `panel.set_render_style(value)` (already public and used by tests) and
  keep a `render_style()` getter; `tests/test_render_style.py` uses `panel._render_style_cb`
  in 4 places — update those to the segmented control's API (listed below).
- **`rna_draw/gui/desktop/color_by_section.py`** (~110) — `ColorBySection`: segmented
  `None | Base | Paired | Data` mapping to
  `render_type = none|res_type|paired` and `data_overlay = True` for **Data**; it HOSTS the
  existing `DataOverlaySection` inline and shows it ONLY while Data is active. Emits
  `viewChanged(dict)`; `MainWindow` keeps `self._data_overlay` pointing at the same
  `DataOverlaySection` instance (so the reactivity wiring and tests keep working).

Panel layout after the restructure:
```
[SelectionCard]                  pinned, top, no accordion (hidden verbs when empty)
[RenderSection]                  pinned
[ColorBySection]                 pinned (unfolds the SHAPE/DMS loader inline on "Data")
▸ Nucleotides   (folded)  default fill, sphere size, outline color/width,
                          letter size, letter color, the palette swatch grid
▸ Base pairs    (folded)  the GLOBAL PairStyleSection, pair color/width, PK colors/width/style
▸ Backbone & numbering (folded)  backbone color/width, show numbers + interval
▸ Canvas        (folded)  background, node_r / primary / pair space, Relayout
▸ Advanced      (folded)  Reset / Load… / Save… (presets)
```
Sections DELETED: "Render style", "Letters", "Color scheme", "Selection styling",
"Numbering", "Data / SHAPE overlay". Sections RENAMED: "Base-pair style" → "Base pairs";
"Backbone" → "Backbone & numbering".

`main_window.py` shrinks by ~250 lines: delete `_build_selection_styling_section`,
`_update_selection_styling`, `_apply_selection_color`, `_apply_selection_highlight`,
`_clear_selection_styling`, `_on_color_selection`, `_on_highlight_selection`,
`_on_clear_color`, `_on_clear_highlights`, `_build_floating_panel`, `_update_floating_panel`,
`_reposition_floating`, `_build_lw_picker`, `_toggle_lw_picker`, `_reposition_lw_picker`,
`_on_pair_selected`, `_sync_lw_picker`, `_on_lw_symbol`, `_on_lw_clear` → all become
`StylizeActions`. Keep `self._floating` / `self._lw_picker` as thin attribute aliases onto the
`StylizeActions`-owned widgets so `tests/test_editor_floating.py` (7 refs) and the LW tests
keep working. `_build_numbering_section` / `_build_data_overlay_section` disappear (their
widgets move into `StylePanel` / `ColorBySection`), but `self._numbers_cb`,
`self._number_interval_sp` and `self._data_overlay` must remain reachable from `MainWindow`
(tests use them) — assign them from the panel after construction.

## Files (Stage 3)

| File | Action | Lines | What |
|---|---|---|---|
| `rna_draw/gui/desktop/breadcrumb.py` | create | ~70 | scope chips |
| `rna_draw/gui/desktop/selection_card.py` | create | ~220 | the contextual card |
| `rna_draw/gui/desktop/stylize_actions.py` | create | ~200 | card/floating/LW controller (ArrangeActions twin) |
| `rna_draw/gui/desktop/render_section.py` | create | ~90 | pinned Render |
| `rna_draw/gui/desktop/color_by_section.py` | create | ~110 | pinned Color by + inline data loader |
| `rna_draw/gui/desktop/popover.py` | create | ~55 | shared `clamp_near` anchoring |
| `rna_draw/gui/desktop/selection_styling.py` | **delete** | -121 | absorbed by the card |
| `rna_draw/gui/desktop/style_panel.py` | edit | ~-180 | 3 pinned + 4 folded + Advanced |
| `rna_draw/gui/desktop/floating_selection.py` | edit | ~-60 | 3 chips only; use `popover.clamp_near` |
| `rna_draw/gui/desktop/lw_picker.py` | edit | ~-10 | `place_near` via `clamp_near` |
| `rna_draw/gui/desktop/pair_style_section.py` | edit | +4 | `show_hint` flag |
| `rna_draw/gui/desktop/main_window.py` | edit | ~-250 | delegate to `StylizeActions` |
| `tests/test_stylize_panel.py` | create | ~200 | card branches, menu shape, LW anchoring |

## Steps (Stage 3)

1. [ ] `popover.clamp_near` + rewire both popovers; fix the LW anchoring.
   - Test: `test_lw_picker_stays_inside_the_viewport`, `test_lw_picker_anchors_next_to_the_selected_pair`.
2. [ ] `breadcrumb.py` + `selection_card.py` (verbs per kind, empty state).
   - Test: `test_card_shows_symbol_picker_for_a_pair_and_not_for_a_loop`,
     `test_card_shows_only_common_verbs_for_a_hand_picked_range`,
     `test_card_empty_state_when_nothing_selected`,
     `test_breadcrumb_chip_click_jumps_scope` (click "All" → `sel_kind == "all"`).
3. [ ] `stylize_actions.py`; strip `MainWindow`; delete `selection_styling.py`.
   - Test: `test_card_color_is_one_undo_step` (parity with the old section's behavior),
     `test_pair_quick_pick_auto_clears_the_per_pair_override`.
4. [ ] `render_section.py` + `color_by_section.py` + the `StylePanel` restructure.
   - Test: `test_panel_has_three_pinned_blocks_and_four_folded_sections`,
     `test_data_loader_is_hidden_until_color_by_data`,
     `test_no_selection_styling_section_exists`.
   - Verify: `style_panel.py` ≤ 300 lines; `main_window.py` and `scene_view.py` BOTH strictly
     smaller than they are today (report the numbers in the commit body).

## Test updates — Stage 3 (exhaustive)

| Test | Update |
|---|---|
| `tests/test_editor_ui.py::_SECTION_PANELS` (line 26) | drop `Render style`, `Letters`, `Color scheme`, `Numbering`, `Selection styling`; rename `Base-pair style` → `Base pairs`, `Backbone` → `Backbone & numbering`; add `Advanced`. |
| `tests/test_editor_ui.py::test_default_fold_state` (75) | Stylize's `open_by_default` list becomes `("Structure & Sequence", "Selection scope")` only — every Stylize section now starts FOLDED (the pinned blocks are not sections). |
| `tests/test_editor_ui.py::test_multiple_sections_open_at_once` (105) | `"Letters"` is gone → use `"Base pairs"`. |
| `tests/test_editor_ui.py::test_render_combo_has_full_items` (157) | the `render_type` combo (`win._panel._render_cb`) is now the Color-by segmented control → rewrite as `test_color_by_has_four_segments` (None/Base/Paired/Data). |
| `tests/test_editor_ui.py` numbering tests (168-198) | keep `win._numbers_cb` / `win._number_interval_sp` reachable → assertions unchanged. |
| `tests/test_editor_styling.py::test_window_has_selection_styling_section` (142) | → `test_window_has_a_pinned_selection_card`: `win._stylize.card` exists and is NOT a `CollapsibleSection`. |
| `tests/test_editor_styling.py::test_window_apply_color_and_highlight_updates_scene` (151) | `win._sel_color_btn` / `win._on_color_selection()` → `win._stylize.card.color_btn` + `card.colorRequested.emit(...)`. Assertions unchanged. |
| `tests/test_editor_styling.py::test_selection_styling_enabled_only_with_selection` (171) | → assert the card's empty state vs. its residue verbs (`card.refresh(...)`). |
| `tests/test_editor_undo.py::(`win._on_color_selection()` call)` | → `win._stylize.apply_color("#ff0000")`. Undo-count assertions unchanged. |
| `tests/test_mode_shell.py::test_stylize_selection_styling_widgets_refresh_on_mode_show` | `win._sel_readout` / `_sel_apply_widgets` → the card's readout + enabled verbs. |
| `tests/test_reactivity_gui.py::test_stylize_page_has_data_overlay_section` (211) | `win._panel.section("Data / SHAPE overlay")` is gone → assert `win._data_overlay` is the `DataOverlaySection` hosted by `win._color_by_section`, hidden until Color by = Data. |
| `tests/test_render_style.py` (`panel._render_style_cb` ×4: currentText / itemText / setCurrentText) | → `RenderSection`'s API: `panel.set_render_style("letters")` and `panel.render_style()`; the "items" check becomes "the segmented control has Spheres + Letters". |
| `tests/test_editor_pair_style.py::test_lw_symbol_assigns_to_selected_pair_in_one_undo_step` (341) and `::test_lw_symbol_with_nothing_selected_sets_document_default…` (353) | `win._on_lw_symbol(...)` → `win._stylize.on_lw_symbol(...)`; `win._panel._pair_style_section` stays valid (the GLOBAL instance, now in "Base pairs"). |
| `tests/test_editor_floating.py` (7 refs to `win._floating`) | keep green via the `MainWindow._floating` alias; only the "3 chips" content assertions (if any) need touching. |
| `tests/test_editor_sliders.py` (`panel._pct_sliders[...]`) | unchanged — keep the `_pct_slider` registry when the rows move between sections. |

---

## Style notes

- `~/.claude/standards/python-style.md` applies to everything new: ≤30-line functions, ≤3
  indent levels, complexity ≤10, full type hints + docstrings, ruff + mypy clean, ≥90% coverage.
- **Known deviations to declare, not hide:**
  - `RnaScene.build` is ALREADY ~175 lines. Stage 1 extracts `_build_disks` and the highlight
    marks, which brings it down but NOT to 30. Do not attempt a full `build()` rewrite in this
    plan — say so in the commit body.
  - `main_window.py` (1232) and `scene_view.py` (1014) end this work at roughly ~950 and ~880.
    Both still exceed 300. The requirement here is **strictly smaller**, with every new
    concern in a new module — a full split is a separate refactor (like the `model/` split).
  - `SelectionCard.refresh` will want to grow past 30 lines: keep it a dispatch
    (`_VERB_ROWS: dict[str, Callable]`) and put each branch in its own ≤20-line builder.
- `Scope` is `@dataclass(frozen=True)`. `ScopeMixin` methods take `self: ModelState` (the
  established mixin/mypy pattern in `selection.py` — copy the TYPE_CHECKING import block).
- Nothing new to mock: every test drives a real `EditorModel` and a real `RnaScene` /
  `QMouseEvent` under `QT_QPA_PLATFORM=offscreen`, exactly as the suite does today.
- No new dependencies.

## Risks

1. **Ring blast radius.** Mitigated by the exhaustive Stage-1 table above; re-run
   `grep -rn "SELECT_TEAL\|OVERLAP_RED\|brush().color()" tests/` before you start and add any
   new hit to the table.
2. **Stylize `sel_kind == "helix"` colliding with Arrange's rotatable helix.** `can_flip`
   (transform.py:181) and `reset_selection` (transform.py:252) both already require
   `_pivot`/`_sel_start` alongside the kind, so a pivot-less Stylize helix cannot arm them —
   but this is a load-bearing assumption. `test_stylize_helix_scope_arms_no_rotation` exists
   precisely to pin it. If it fails, use a distinct kind (`"helix_all"`) instead.
3. **Enabling box-select in Stylize deletes an existing mutation-proved gate test.** The plan
   MOVES that gate to Build rather than dropping it. If the reviewer disagrees, the fallback is
   to leave `allow_box_select=False` in Stylize (the mockup does not implement box select
   either) — but then say so explicitly, don't just drop the gate.
4. **Spec verbs that have no model behind them.** The spec's residue card lists "show letter",
   "size", "number it" per residue, and the pair card lists "rung color / rung width" per pair.
   **None of these exist in `EditorModel`** (there is no per-nt letter/number override and no
   per-pair color/width band). Do **NOT** invent them here. The card offers the verbs that
   exist (fill, highlight, clear, per-pair symbol); the global size/letter/rung controls stay in
   the folded sections. Flag this to the user as the one place the mockup outruns the model.
5. **`"multi"` vs `"range"`** — see the deviation note in Stage 2. Behavior matches the spec;
   the kind string does not.
6. **Two `PairStyleSection` instances** (global + in-card) must not fight: the card's instance
   writes PER-PAIR overrides, the global one writes `view["pair_style"]`. Keep the wiring in
   `StylizeActions` (card) vs `StylePanel` (global) — never cross them.
