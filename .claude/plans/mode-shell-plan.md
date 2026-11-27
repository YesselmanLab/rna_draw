# Plan: Three-Mode Editor Shell (P1 structural UX)

> **STATUS: APPROVED TO BUILD.** User signed off (2026-07-13) and answered the UX decisions.
> Apply the mechanical fixes below AND the user's decisions; then code.
>
> ## USER DECISIONS (authoritative — override any conflicting text later in this plan)
> - **D1. Default landing mode = ARRANGE.** (Preserves today's rotate-first behavior.)
> - **D2. Structure & Sequence + the Draw button live in BUILD, hidden on launch.** Confirmed.
> - **D3. ⚠️ CHANGED FROM THE PLAN — "Selection styling" (Color/Highlight the selection) goes in
>   STYLIZE, *not* Arrange.** Consequences the coder MUST handle:
>   - The selection must SURVIVE a mode switch (it lives on the model, so it does — but do not
>     clear it in `_on_mode_changed`). Flow: select in Arrange → switch to Stylize → color it.
>   - STYLIZE must therefore also allow **click-to-select** (select-for-style, see D5), so the
>     user can select and color without bouncing modes.
>   - The selection-styling widgets (`_sel_readout`, `_sel_apply_widgets`, `_sel_color_btn`,
>     `_sel_highlight_btn`) move into the **Stylize** panel, and `_update_selection_styling`
>     must refresh/enable them **when the Stylize page is shown** (on `modeChanged`), not only
>     on `_on_selection` — otherwise entering Stylize with a live selection shows a stale readout.
>   - Numbering → Stylize (as planned). Overlap-highlight toggle → Arrange "Editing" (as planned).
> - **D4. Arrange gestures (plan default, confirmed by silence):** residue-drag only at
>   scope=Residue, mutually exclusive with helix-rotate; box-select on empty space is orthogonal.
> - **D5. Stylize/Build select at whatever granularity Arrange last used (default helix)** — no
>   scope combo in those panels. Stylize's click is SELECT-FOR-STYLE ONLY (must not arm a
>   geometry drag — see mechanical fix 2).
> - **D6. Drop the old "Edit" placeholder mode** (subsumed by the Build stub).
>
> **Mechanical fixes (plan-critic REVISE — apply before coding, UX-independent):**
> 1. **Steps 4, 5, 7 are not green as written** — they relocate controls but defer the
>    corresponding test edits to step 8. Fold each step's test updates INTO that step:
>    section-title edits (`test_editor_ui.py` `_SECTION_TITLES`/`test_all_sections_present`/
>    `test_default_fold_state`) into steps 4 & 5; the mode-toolbar test
>    (`test_editor_interaction.py::test_mode_toolbar_present_with_move_select_edit`) into step 7.
> 2. **Specify the `_select_at` two-path collapse:** always call
>    `select_at(idx, self._options.granularity)` (behavior-preserving — `select()` ==
>    `select_at(...,"helix")`, both hit `_select_helix`), AND add a `select_for_style_only`
>    guard so a Stylize/Build click does NOT set `_drag_residue` (else a residue-scope click
>    arms a geometry drag in `mouseMoveEvent`, which only checks `_drag_residue is not None`).
> 3. Enumerate ALL window-attr aliases tests reach, not just the listed six: also
>    `_versions_list`, `_sel_readout`, `_sel_apply_widgets`, `_sel_color_btn`, `_sel_highlight_btn`,
>    `_numbers_cb`, `_number_interval_sp` — keep reachable as window attrs. Specify how
>    `_update_selection_styling` refreshes the (moved) readout/apply widgets.
> 4. Clarify the gesture merge: rotate and residue-drag are scope-EXCLUSIVE (helix→rotate,
>    residue→drag); only box-select (empty space) is truly orthogonal. Don't imply all three
>    fire at once.
>
> plan-critic confirmed sound: the QStackedWidget-in-one-dock (preserves `len(docks)==1`),
> never-silent/zoom/undo untouched, disjoint drag-arm targets (no ambiguous gesture),
> `_arm_rotate` extraction + Versions-split for the 300-line budget.

## Goal
Reorganize the existing rna_draw desktop editor into three non-interchangeable
top-level modes (Stylize / Arrange / Build), each showing only its own tools in
a single swapping left dock, with canvas interactions gated by the active mode —
scaffolding only, NO new mode features.

## Scope guardrails (read before coding)
- SHELL ONLY. Route TODAY'S controls into their mode's panel, add the mode
  switch + state, gate canvas interactions by mode. Do NOT build new Arrange or
  Build features. Build's panel is a labeled STUB.
- Out of scope (note as later phases, do NOT implement): ⌘K command palette,
  right-click context menus, Leontis–Westhof pair-symbol menu, "bring together"/
  constraints, layout templates, junction styles, sequence-structure split view.
- CONSTRAINTS: PySide6 only. Never-silent-overlap contract UNTOUCHED. Do NOT
  touch the frozen overlap checker. Every NEW file ≤300 lines. Follow
  `~/.claude/standards/python-style.md` (≤30-line funcs, ≤3 indent, complexity
  ≤10, full type hints + docstrings, ruff/mypy/pytest ≥90%).
- `main_window.py` is already 1067 lines (over the 300 budget). This change must
  NET-REDUCE it by extracting panel construction into new modules. Do not add
  net lines to it.

## Key facts discovered (so the coder needn't re-derive)
- One left `QDockWidget` (`_dock`, objectName `controlsDock`), its widget is
  `_panel: StylePanel`. `StylePanel` is a scroll of `CollapsibleSection`s;
  MainWindow injects extra sections via `StylePanel.add_section_top/_bottom`
  and looks them up via `StylePanel.section(title)`.
- Current sections (via `_panel.section(title)`):
  "Structure & Sequence" (top), "Nucleotides", "Connectors", "Colors / scheme",
  "Canvas" (StylePanel's own), plus injected bottom: "Selection styling",
  "Versions", "Editing" (holds `OptionsPanel` + residue numbering).
- There is ALREADY a low-level "mode" notion: a Mode toolbar built by
  `MainWindow._build_mode_toolbar` with `_move_act`/`_select_act`/`_edit_act`
  (exclusive `_mode_group`) + `_gran_combo` (Residue/Helix/Motif). It sets
  `EditorOptions.mode` ("move"|"select"|"edit") and `.granularity` on the view.
- `scene_view.RnaGraphicsView` gates canvas gestures off `self._options.mode`:
  * `mode != "select"` (i.e. "move") → click a helix selects it AND arms
    drag-to-rotate about its junction pivot (`_select_at`, `mousePressEvent`
    lines ~731-751).
  * `mode == "select"` → granular select via `_select_at`; empty-space drag =
    box/marquee (`_box_begin/_update/_finish`); single residue is free-dragged
    (`move_residue`, geometry change) — currently rotate XOR box-select.
- Zoom (Fit / − / + / Zoom-to-selection) lives on the MAIN toolbar and works
  independent of mode. Undo/redo on Edit menu + main toolbar.
- `model/` package (core/selection/transform/style/history/io) is already
  mode-aligned and is the stable boundary — DO NOT change model APIs.
  View helpers to preserve: `_select_at`, `_finish_box`, `_box_begin/_update/
  _finish`, `_pivot`, `rotate_selection`, `move_residue`, `select_indices`.
- Theme: `theme.py` builds QSS from a token dict per theme; `MainWindow.set_theme`
  swaps the app stylesheet live and pushes canvas colors. Accent teal `#1fb6a6`.

## Locked UX (from the user's mockups)
- Top 3-segment mode SWITCH. Active segment SUBTLY accented in its mode color
  (accent text + ~55% accent border + ~12% accent background) — NOT a full-chrome
  recolor. Inactive segments read `muted`.
- Mode colors: Stylize `#3aa0ff`, Arrange `#2bd4c2`, Build `#f0a94c`.
- Menus/panels on the LEFT; the single left dock SWAPS contents per mode.
- Exactly one mode active; switching changes visible tools AND live canvas
  interactions.

## Design

### (a) Mode-state model — NEW `rna_draw/gui/desktop/modes.py` (~110 lines)
- `class EditorMode(enum.Enum)`: `STYLIZE`, `ARRANGE`, `BUILD`.
- `@dataclass(frozen=True) ModeMeta`: `key: str`, `title: str`, `role: str`,
  `accent: str` (hex), and the canvas interaction spec flags:
  `allow_rotate: bool`, `allow_box_select: bool`, `allow_residue_drag: bool`,
  `select_for_style_only: bool`.
  * STYLIZE: rotate=False, box=False, residue_drag=False, style_only=True
    (click selects for styling; no geometry gestures).
  * ARRANGE: rotate=True, box=True, residue_drag=True, style_only=False.
  * BUILD: rotate=False, box=False, residue_drag=False, style_only=False
    (stub — inspect-only for now; editing gestures are a later phase).
- `MODE_META: dict[EditorMode, ModeMeta]` with the three entries + colors above.
- `class ModeController(QtCore.QObject)`: holds `current: EditorMode`
  (default `ARRANGE`, matching the mockup's default), `set_mode(mode)` (no-op if
  unchanged, else store + emit), signal `modeChanged = Signal(object)` (emits the
  `EditorMode`). Keep it Qt-only, no model/view imports (testable in isolation).
- `soft_rgba(hex_color, alpha)` helper → `rgba(r,g,b,a)` string, so the subtle
  active-segment fill is theme-agnostic (translucent over any panel color).

### (b) Mode switch widget — NEW `rna_draw/gui/desktop/mode_switch.py` (~140 lines)
- `class ModeSwitch(QtWidgets.QWidget)`: a horizontal row of three checkable
  `QToolButton`s in an exclusive `QButtonGroup`, one per `EditorMode` (label =
  `ModeMeta.title`, a small colored dot optional). Signal
  `modeSelected = Signal(object)` (emits `EditorMode`).
- Public API: `set_mode(mode)` (checks the matching button WITHOUT emitting, via
  `blockSignals`, for programmatic/controller-driven sync); `apply_theme(name)`
  (restyle for dark/light).
- Styling: per-button stylesheet computed from `ModeMeta.accent` + the active
  theme tokens. Active button → accent text, `1.5px` accent border,
  `soft_rgba(accent, ~0.12)` background. Inactive → `muted` text, transparent.
  Compute in a small `_restyle()` that loops the buttons (keep ≤30 lines; if it
  grows, extract `_button_qss(meta, active, theme) -> str`).
- MOUNT: on the MAIN toolbar, centered. Add a stretch `QWidget`
  (Expanding size policy) before it so it sits mid-bar per the mockup. This
  REPLACES the old Move/Select/Edit mode toolbar (see migration).

### (c) Left-dock panel swap — QStackedWidget (RECOMMENDED)
Recommend a single `QStackedWidget` set as the dock's widget, holding three page
widgets (Stylize / Arrange / Build), switched with `setCurrentIndex`.
- WHY over rebuild-on-switch: (1) keeps exactly ONE `QDockWidget`
  (`test_single_left_dock_no_right_options_dock` asserts `len(docks) == 1`);
  (2) preserves each panel's widget STATE across switches (undo history untouched,
  selection-styling readout, slider positions) — rebuilding would thrash state
  and risk regressions; (3) O(1) switch, no layout recompute cost.
- The dock keeps `objectName="controlsDock"`, `minimumWidth >= 300`, LEFT area,
  and its `toggleViewAction` in the View menu — all unchanged.
- Wiring: `ModeController.modeChanged` → `stack.setCurrentIndex(mode)` AND push
  the mode's interaction spec into the view (see (e)) AND
  `ModeSwitch.set_mode(mode)` (keep the switch visually in sync when the mode is
  set programmatically).

### Panel modules (extract OUT of main_window to de-bloat it)
- STYLIZE page = the EXISTING `StylePanel` (`_panel`). Keep it as-is; it already
  holds Nucleotides / Connectors / Colors-scheme / Canvas. MOVE residue
  numbering INTO it as a new "Numbering" `CollapsibleSection` (numbering is
  presentation). Keep `win._panel` pointing at this StylePanel (many style tests
  depend on `win._panel`); also expose alias `win._stylize_panel = win._panel`.
- NEW `rna_draw/gui/desktop/arrange_panel.py` (~200 lines) `class ArrangePanel(
  QtWidgets.QWidget)`: hosts, as `CollapsibleSection`s built here (moved out of
  main_window verbatim, re-wired via signals):
  * "Selection scope" — the granularity combo (Residue/Helix/Motif), moved from
    the old mode toolbar. Exposes `granularity()` / signal `granularityChanged`.
  * "Selection styling" — Color / Highlight / Clear (moved from
    `_build_selection_styling_section`). Emits the same signals MainWindow already
    wires (`_apply_selection_color/_highlight/_clear_selection_styling`).
  * "Editing" — the `OptionsPanel` (highlight-overlaps toggles). KEEP the section
    titled exactly "Editing" and keep `win._options_panel` referencing the same
    `OptionsPanel` instance (tests depend on both).
  * "Versions" — snapshot/restore list (moved from `_build_versions_section`).
  Keep `ArrangePanel.section(title)` delegating to an internal dict like
  StylePanel does, so tests can look up sections on `win._arrange_panel`.
  If this file trends >300 lines, split "Versions" into its own
  `versions_section.py` helper — flag in Risks.
- NEW `rna_draw/gui/desktop/build_panel.py` (~120 lines) `class BuildPanel(
  QtWidgets.QWidget)`: 
  * REAL control: "Structure & Sequence" section (ss/seq `QLineEdit`s + Draw
    button), moved from `_build_structure_section`. Keep exposing
    `win._ss_edit`, `win._seq_edit`, `win._draw_btn` on the window (thin
    accessors after construction) — many tests + `_draw_from_edit` use them.
    Emit a `drawRequested(threaded: bool)` signal MainWindow wires to
    `load_ss`/`_draw_from_edit`.
  * STUBS (disabled `QPushButton`s / labels, clearly "coming soon"): Sequence
    edit (insert/delete/replace), Add/remove pairs, Refold now. No behavior.

### (e) Canvas interaction gating by mode
Reconcile the existing binary `_options.mode` with the new high-level EditorMode
by having the mode drive the view's interaction spec directly, WITHOUT deleting
the low-level fields the model/tests rely on.
- ADD to `EditorOptions` (options_panel.py) four spec flags mirroring `ModeMeta`:
  `allow_rotate: bool = True`, `allow_box_select: bool = True`,
  `allow_residue_drag: bool = True`, `select_for_style_only: bool = False`.
  KEEP existing `mode` and `granularity` fields (do NOT remove — model paths +
  `_select_at` granularity + several tests read them). `granularity` is now fed
  by the Arrange "Selection scope" combo.
- MainWindow gains `_apply_mode(mode: EditorMode)`: reads `MODE_META[mode]`,
  copies the four flags + sets `granularity` onto the live `EditorOptions`, calls
  `view.set_options(opts)`. Also `stack.setCurrentIndex`, `switch.set_mode`.
- scene_view: change the gates in `_select_at` + `mousePressEvent` +
  `mouseMoveEvent` to key off the new flags instead of the `mode == "select"`
  string:
  * arm drag-to-rotate only when `self._options.allow_rotate` (and a helix pivot
    resolved). Extract a helper `_arm_rotate(spos)` so `mousePressEvent` stays
    ≤30 lines (it is already ~44 — MUST extract; see Risks).
  * begin a marquee on empty-space drag only when `self._options.allow_box_select`
    (else deselect, as today for non-select).
  * begin a residue free-drag only when `self._options.allow_residue_drag`.
  * `select_for_style_only`: click still selects (for styling) at granularity but
    arms neither rotate nor residue-drag.
  Keep every existing selection helper + model call intact — this is pure gating.
- ARRANGE unifies today's split: rotate (grab a helix) AND box-select
  (empty-space drag) AND granular selection are all live at once — exactly the
  mockup's "drag-to-rotate + box-select active". This is the one genuine
  behavior merge; it falls out of the flag-based gating (rotate and box arm on
  different targets: nt vs empty space, so no conflict).

## Files
| File | Action | Lines Est. | What |
|------|--------|-----------|------|
| gui/desktop/modes.py | create | ~110 | EditorMode enum, ModeMeta, MODE_META, ModeController, soft_rgba |
| gui/desktop/mode_switch.py | create | ~140 | ModeSwitch 3-segment widget, theme-aware accent |
| gui/desktop/arrange_panel.py | create | ~200 | Selection-scope + selection-styling + editing + versions sections |
| gui/desktop/build_panel.py | create | ~120 | Structure&Sequence (real) + disabled stubs |
| gui/desktop/options_panel.py | edit | +6 | add 4 interaction-spec flags to EditorOptions |
| gui/desktop/style_panel.py | edit | +25 | add "Numbering" section into StylePanel (Stylize) |
| gui/desktop/scene_view.py | edit | ~+15/-10 | flag-based gating; extract `_arm_rotate` helper |
| gui/desktop/main_window.py | edit | NET − | build ModeController+switch+stack; delete old mode toolbar + 4 section builders (moved out); add `_apply_mode`; keep alias attrs |
| tests/test_mode_shell.py | create | ~150 | new mode-shell tests (switch, stack, gating) |
| tests/test_editor_interaction.py | edit | ~ | rewrite section (d) mode-toolbar tests → mode switch + scope |
| tests/test_editor_ui.py | edit | ~ | update `_SECTION_TITLES` / section-location asserts |
| tests/test_editor_options.py | edit | ~ | `section("Editing")` now on `_arrange_panel` |
| tests/test_editor_styling.py | edit | ~ | `section("Selection styling")` → `_arrange_panel` |
| tests/test_editor_persistence.py | edit | ~ | `section("Versions")` → `_arrange_panel` |
| tests/test_editor_rotate_drag.py | edit | ~ | `options().mode == "move"` → Arrange assertion |
| tests/test_editor_theme.py | edit | ~ | `view._options.mode = "select"` → set flags/mode |

## Existing test surface — what STAYS vs UPDATES
STAYS UNCHANGED (do not break — they hit the model/view API, not the mode chrome):
- All `win._panel.*` STYLE tests (test_style_panel.py, test_editor_sliders.py,
  test_editor_styling.py style ops) — `_panel` still = the StylePanel.
- All `win._view._select_at(...)`, `_finish_box`, rotate/undo, zoom, threading,
  svg-export, floating-panel, persistence round-trip tests — helpers untouched.
- `win._options_panel` identity + `highlight_overlaps` default False.
- Single-left-dock assertion (QStackedWidget lives INSIDE the one dock).

MUST BE UPDATED (enumerated — controls moved or the low-level mode toolbar
subsumed):
- test_editor_interaction.py (d): `test_mode_toolbar_present_with_move_select_edit`,
  `test_granularity_control_defaults_to_helix`,
  `test_switching_mode_and_granularity_updates_options`,
  `test_select_mode_residue_click_changes_selection_behavior`,
  `test_select_mode_helix_stores_pivot`, and the two PNG tests that call
  `_move_act.trigger()` / `_select_act.trigger()` → drive the new
  `win._mode_switch` + `win._arrange_panel` scope combo instead. `_gran_combo`
  moves onto the Arrange panel (keep attribute reachable, e.g. `win._gran_combo`
  aliased to the Arrange scope combo to minimize edits).
- test_editor_ui.py: `_SECTION_TITLES` — "Structure & Sequence" now on Build,
  "Editing" on Arrange; split the section-presence asserts across
  `win._stylize_panel` / `win._arrange_panel` / `win._build_panel`.
- test_editor_options.py: `win._panel.section("Editing")` →
  `win._arrange_panel.section("Editing")`.
- test_editor_styling.py: `win._panel.section("Selection styling")` →
  `win._arrange_panel.section("Selection styling")`.
- test_editor_persistence.py: `win._panel.section("Versions")` →
  `win._arrange_panel.section("Versions")`.
- test_editor_rotate_drag.py:86 + test_editor_theme.py:97 — replace the raw
  `_options.mode` string expectations with the new mode/flag model.

## Style notes / limit risks
- `scene_view.mousePressEvent` is already ~44 lines; adding flag gating WILL
  push it over 30 lines and complexity. MUST extract `_arm_rotate(spos) -> None`
  and possibly `_begin_marquee(event)`.
- `arrange_panel.py` risks >300 lines because it absorbs four sections. Keep each
  section builder ≤30 lines; if the file approaches the cap, split "Versions"
  into `versions_section.py`.
- `main_window.__init__` calls a sequence of `_build_*`; after the refactor it
  should call `_build_mode_switch()` + `_build_dock_stack()` and construct the
  three panels — keep each builder ≤30 lines.
- `ModeSwitch._restyle` must stay ≤30 lines / complexity ≤10 — extract
  `_button_qss(meta, active, theme)`.

## Steps (each ends green; run `pytest -q` + `ruff` + `mypy` per step)
1. [ ] Add `modes.py` (EditorMode, ModeMeta, MODE_META, ModeController,
       soft_rgba). Pure Qt, no view imports.
   - Test (new): controller default = ARRANGE; `set_mode` emits once, no-op on
     unchanged; MODE_META has all three with correct accents/flags. mypy clean.
2. [ ] Add `mode_switch.py` (ModeSwitch). Standalone.
   - Test (new): three buttons, exclusive; `modeSelected` emits the EditorMode;
     `set_mode` syncs check state WITHOUT emitting; `apply_theme` runs for
     dark+light without error.
3. [ ] Add the four interaction-spec flags to `EditorOptions` (defaults keep
       today's Arrange-like behavior). Update scene_view gating to read the flags;
       extract `_arm_rotate` (+ `_begin_marquee` if needed).
   - Test: existing interaction/rotate/box tests still green with default flags;
     ruff complexity ≤10 on the touched methods.
4. [ ] Extract Structure&Sequence into `build_panel.py` (real + disabled stubs).
       Wire `drawRequested`; keep `win._ss_edit/_seq_edit/_draw_btn` accessors.
   - Test: `test_structure_and_sequence_apply_via_draw`,
     `test_returnpressed_triggers_draw` green; `_ss_edit` reachable.
5. [ ] Extract Selection-scope + Selection-styling + Editing + Versions into
       `arrange_panel.py` with `section()` lookup; move `_gran_combo` here; keep
       `win._options_panel`, `win._gran_combo`, `win._arrange_panel` on the window.
   - Test: styling/versions/options tests updated to `_arrange_panel`; green.
6. [ ] Add a "Numbering" section to `StylePanel` (Stylize); wire numbering signals
       as today.
   - Test: numbering tests still green from the Stylize panel.
7. [ ] Replace the left dock's widget with a `QStackedWidget` of the three panels
       (Stylize=StylePanel, Arrange, Build). Delete `_build_mode_toolbar`; build
       `ModeSwitch` on the main toolbar; instantiate `ModeController`; wire
       `modeChanged` → `_apply_mode` (stack index + `set_options` flags + switch
       sync). Default mode ARRANGE.
   - Test (new): switching to each mode changes `stack.currentIndex`, pushes the
     right flags to `view._options`, and subtly accents the active segment; still
     exactly ONE QDockWidget.
8. [ ] Update the enumerated existing tests (section-location + old mode-toolbar).
       Sweep the full suite.
   - Verify: `pytest -q` all green (1417+ new); `ruff check` + `mypy` clean;
     coverage ≥90% on new modules.

## Risks
- Behavior merge in ARRANGE (rotate + box-select + residue-drag simultaneously)
  is the only real interaction change; a mis-gate could regress rotate or box.
  Mitigate: rotate arms on nt-hit, marquee on empty-space — disjoint targets;
  cover both in step 3 tests before the panels move.
- Test churn from relocating sections (Structure&Sequence→Build,
  Editing/Versions/Selection-styling→Arrange). Enumerated above; keep alias
  attributes (`_panel`, `_stylize_panel`, `_options_panel`, `_gran_combo`,
  `_ss_edit`…) to minimize edits and avoid silent breakage.
- main_window line budget: the refactor must net-remove lines; verify with `wc`.
- arrange_panel.py may exceed 300 lines — split Versions if so.
- Do NOT regress zoom (main toolbar, mode-independent), undo/redo coalescing,
  or the never-silent overlap status — none of these are touched; assert they
  still pass after the panel move.
- Theme-aware accent: the subtle active fill uses `soft_rgba` (alpha over panel)
  so it reads on both dark and light; `apply_theme` must be called from
  `MainWindow.set_theme` alongside the existing floating-panel restyle.

## Deferred (note only — later phases)
⌘K command palette, right-click context menus, LW pair-symbol menu, Arrange
"bring together"/constraints/templates/junction styles, Build real editing
(insert/delete/mutate/add-pair/refold), sequence+structure split view.
