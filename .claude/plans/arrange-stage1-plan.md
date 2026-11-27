# ARRANGE mode — Stage 1 plan (Move & rotate + Layout template)

> ## USER DECISIONS (2026-07-13) — AUTHORITATIVE, override anything below that conflicts
>
> **F1. Flip = "disable where it cannot be clean."** The planner PROVED (against the real
> checker, on every helix of the demo) that mirroring an INTERIOR slice always drags its two
> flanking backbone bonds across the axis → a genuine CAPSULE_CAPSULE crossing, 4–6 overlaps,
> every time. So:
> - `flip_selection()` is ENABLED only where the mirror is provably clean: a **terminal** helix
>   (`start == 0` or `end == n-1`, one flanking bond) and the **whole drawing**
>   (`flip_drawing()`, zero flanking bonds — an exact isometry).
> - On an interior selection the button is **greyed out**, with a plain-language tooltip saying
>   the crossing is unavoidable. `can_flip()` drives that enablement.
> - Do NOT ship the "flip anyway, shown red" behavior — the user explicitly chose never to
>   produce a knowingly-dirty drawing here. (Auto-fixing the crossing by re-routing the flanking
>   bonds is a LATER stage, not this one.)
> - The honest never-silent test still belongs in the suite: if `flip_selection` is ever invoked
>   on a case that overlaps, it must report the flag — never silently "clean".
>
> **F2. Layout templates = rigid rotation of the WHOLE drawing.** The layout engines have NO
> orientation mode (`LayoutEngine` is exactly `layout(secstruct) -> (x, y)`; no template or
> start-angle parameter exists anywhere in pipeline/production/constructive/native/fallback/
> puzzler). So Horizontal/Vertical rotate the entire drawing onto its PCA principal axis and
> Radial = the engine's natural output. This is an ISOMETRY → it cannot create an overlap, but
> it is still re-checked through `_commit`. The panel tooltip must SAY this out loud (it
> re-orients; it does not re-lay-out). Do not fake a templated layout.

Handoff for `py-coder`. Self-contained: the coder does not see the planning conversation.
Mockup (authoritative visual spec): `.claude/mockups/modes_interactive.html` (the `arrange` entry
in the `M` object). Style standard: `~/.claude/standards/python-style.md`.

## Goal

Fill in ARRANGE mode's two Stage-1 sections — **"Move & rotate"** (Flip / Nudge / Reset on the
current selection) and **"Layout template"** (Radial | Horizontal | Vertical + Fit + Relayout) —
with model ops that are rigid, undoable, and re-checked by the existing never-silent commit path.

## HARD CONSTRAINTS (restated — these are non-negotiable)

1. **NEVER a silent overlap.** Every geometry mutation goes through
   `rna_draw/gui/model/transform.py::TransformMixin._commit` (→ `check_overlaps_native` at the
   layout's scaled `node_r`), which returns a `Result(flagged, overlaps)`. Flip / Nudge / Reset /
   Orient / Relayout must all re-check and the view + status bar must reflect the verdict. An op
   that creates an overlap is reported honestly — never "cleaned up", never silently clean.
2. **Do NOT touch the frozen checker** (`rna_draw/overlap*.py`) and do NOT weaken
   `transform.py`'s `_commit` / `_scaled_params` / `_overlap_indices`.
3. **Undo/redo:** every committed op pushes exactly one undo entry via `HistoryMixin.push_undo()`,
   pushed by the *frontend* before calling the model op (the existing pattern — see
   `MainWindow._on_style_relayout`, `RnaGraphicsView.mouseMoveEvent`). Model ops never push.
4. Model = the `rna_draw/gui/model/` package (mixins + `core.py` facade). New rigid ops go on
   `TransformMixin`, next to `rotate_selection` / `translate_selection` / `move_residue`. Reuse
   `_commit`, `_scaled_params`, `_clamp_rotation`, `_centroid`, `redistribute_loop`,
   `postpass.rotate_range` / `translate_range` — do not duplicate them.
5. UI in `rna_draw/gui/desktop/arrange_panel.py`, styled like the mockup (mono uppercase section
   headers via the existing `CollapsibleSection`; controls take the ACTIVE MODE's accent via
   `theme.mode_accent_qss`). Files ≤300 lines — extract when needed.
6. All 1431 existing tests stay green. New tests for each op, including one per op proving an
   overlap-creating variant is reported flagged.

---

## The honest truth, up front (read this before designing anything)

### A. Flip: mirroring a sub-branch is *topologically forced* to cross the backbone

A reflection reverses orientation. If a slice `[s, e]` is mirrored while its neighbours stay put,
each flanking backbone bond (`s-1 → s` and `e → e+1`) is dragged to the opposite side of the
mirror axis, and the two bonds provably cross exactly once. This codebase's checker catches that:
`overlap.py::is_excluded` excludes capsule pairs only when they *share a nucleotide endpoint*, so
the two crossing backbone capsules are a real `CAPSULE_CAPSULE` overlap.

Measured (mirror of the helix slice about the pivot→base-midpoint axis, demo structure
`((((...((((....))))...((((....))))...))))` and terminal-helix structures):

| selection | flanking backbone bonds | result of the mirror |
|---|---|---|
| any interior helix (every click 1..39) | 2 | **always flagged**, 4–6 overlaps |
| terminal helix (`start == 0` or `end == n-1`) | 1 | clean (0 overlaps) |
| whole drawing (all indices) | 0 | clean, and an exact isometry |

So a per-selection "Flip" implemented as a pure mirror would hand the user a permanently red
drawing for the common (interior) case. **We do not fake it and we do not hide it.** Design:

- `flip_selection()` performs the true mirror and reports the checker's verdict honestly (it is
  *never* silently clean — this is the tested never-silent case).
- `can_flip()` is a UI-level advisory: True only when the mirror is not topologically forced to
  cross, i.e. a **helix** selection (a pivot exists) whose slice touches a chain end
  (`sel_start == 0 or sel_end == n-1`). Elsewhere the panel **disables** the Flip button with a
  tooltip stating the reason in plain language.
- `flip_drawing()` — mirror the WHOLE drawing across the vertical line through the centroid. An
  exact isometry: provably overlap-neutral (verified 0 → 0). Always available. This is the
  everyday "mirror my figure" action and it is what the Flip control offers when a flip of the
  selection is not possible.

### B. Layout templates: the engines do NOT support orientations. Do not invent engine features.

`rna_draw/layout/base.py::LayoutEngine` is a Protocol with a single method
`layout(secstruct) -> tuple[list[float], list[float]]`. There is **no** template / orientation /
start-angle parameter anywhere in `pipeline.py`, `production.py`, `constructive/`, `native.py`,
`fallback.py` or `puzzler.py`, and none of them expose a seeding direction. Every engine is a
radial/circular-loop layout.

**Honest minimum (what we ship):** the template selector applies a *post-layout rigid rotation of
the whole drawing* about its centroid, aligning the drawing's principal axis (PCA of the
nucleotide coordinates):

- **Radial** — the engine's own orientation: rotate so the principal axis matches the *baseline*
  (as-laid-out) principal axis. No-op on a fresh layout.
- **Horizontal** — principal axis → 0 rad (x-axis).
- **Vertical** — principal axis → π/2 (y-axis).

A global rotation is an isometry, so it can never create an overlap; we still re-check through
`_commit` (contract). Say this in the docstring and in the panel tooltip: *"Templates rotate the
finished drawing onto an axis; the layout engines have no orientation mode."*

### C. Reset: the model does NOT currently retain the original coordinates

`EditorModel` keeps `_x`/`_y` only. `_ss` is retained, but re-running layout produces a whole new
global frame, so you cannot splice a re-laid-out slice back into an edited drawing.

**Fix:** add a baseline snapshot `_base_x` / `_base_y`, captured at every point where geometry is
authored wholesale — `DocumentIOMixin.from_ss`, `DocumentIOMixin.relayout`,
`DocumentIOMixin._adopt_document` (both branches) — and carried through
`HistoryMixin._capture_state` / `_restore_state` so undo/redo cannot desync it. It is **not**
persisted in the `Document` (out of scope): on load the baseline *is* the loaded pose, i.e.
Reset restores "the pose as last laid out / as loaded". Document that semantic in the docstring
and the panel tooltip.

`reset_selection()` then restores baseline coordinates for exactly the selected indices — nothing
else moves. (Decision: it deliberately does **not** re-run `redistribute_loop` on the parent loop.
Least surprise — an op in Arrange must never move geometry the user did not select. Consequence:
after reset the parent loop keeps its redistributed spacing; that is fine and stays overlap-checked.)

### D. The mockup's hint text over-promises — trim it

Mockup hint: *"Drag a helix to rotate about its junction — or drag any element to move it freely.
Grab it at any point to pivot from there. Flip mirrors it; Nudge fine-moves; Reset restores its
angle."* Today only **residue** granularity arms a free drag (`ModeMeta.allow_residue_drag` →
`scene_view._may_drag_residue`); a helix drag rotates, a motif drag does nothing. There is an
existing test (`tests/test_mode_shell.py::test_hint_never_advertises_a_gesture_the_mode_forbids`)
enforcing that we do not advertise gestures we do not have. Ship this hint instead:

> Drag a helix to **rotate** it about its junction; drag a residue to **move** it. **Flip** mirrors
> a terminal helix (or the whole drawing); **Nudge** fine-moves the selection (arrow keys);
> **Reset** restores it to its laid-out pose.

Free-dragging a *motif/range* is a Stage 2 item (needs `allow_motif_drag` + a set-drag path).

---

## Design

### New model geometry helpers — `rna_draw/gui/model/geometry.py` (NEW, ~90 lines)

Pure functions, no Qt, no model import (headlessly testable). `postpass.rotate_range` /
`translate_range` already cover contiguous ranges; these add the index-SET + PCA pieces.

```
def reflect_indices(x, y, indices, ax, ay, ux, uy) -> tuple[list[float], list[float]]
    """Mirror only `indices` across the line through (ax, ay) with unit direction (ux, uy)."""

def translate_indices(x, y, indices, dx, dy) -> tuple[list[float], list[float]]
    """Shift only `indices` by (dx, dy)."""

def principal_angle(x, y) -> float | None
    """PCA major-axis angle in [0, pi) — 0.5 * atan2(2*Sxy, Sxx - Syy).
    None when the point cloud is isotropic/degenerate (eigen-gap below tolerance),
    e.g. a perfect circle: the caller then treats orientation as a no-op."""
```
Use `postpass.rotate_range(x, y, 0, len(x) - 1, cx, cy, angle)` for the whole-drawing rotation —
do not add a `rotate_indices`.

### New ops on `TransformMixin` — `rna_draw/gui/model/transform.py` (EDIT, +~110 lines)

Every one of these ends in `return self._commit(nx, ny)`. None of them push undo. All return
`Result`. All are no-ops returning `Result(self._flagged, list(self._overlaps))` when their
precondition fails (matching `rotate_selection`'s existing guard style).

```
def _set_baseline(self) -> None
    """Snapshot the current coords as the 'as laid out' baseline `reset_selection` restores."""

def nudge_step(self) -> float
    """Fine-move distance in engine units: `self._node_r * NUDGE_FRACTION`."""

def can_flip(self) -> bool
    """True iff mirroring the selection cannot be forced to cross the backbone: a HELIX
    selection (pivot armed) whose slice touches a chain end (start == 0 or end == n-1)."""

def flip_selection(self) -> Result
    """Mirror the selected helix slice across its junction axis: the line through `_pivot`
    with direction pivot -> the slice's base-pair midpoint. Honest: for a doubly-attached
    (interior) helix this reflection necessarily crosses the two backbone bonds at the
    junction and the commit is FLAGGED. Callers should gate on `can_flip()`."""

def flip_drawing(self) -> Result
    """Mirror EVERY coordinate across the vertical line through the centroid (x -> 2cx - x).
    An exact isometry: the overlap verdict is unchanged by construction (still re-checked)."""

def nudge_selection(self, dx: float, dy: float) -> Result
    """Rigidly translate every index in `_sel_indices` (residue / helix / motif / range) by
    (dx, dy) in ENGINE space (y-up). No-op with nothing selected."""

def can_reset(self) -> bool
    """True iff a baseline exists, matches the current length, and something is selected."""

def reset_selection(self) -> Result
    """Restore the BASELINE coordinates for exactly the selected indices; nothing else moves.
    Re-arms the rotation clamp (`_arm_rotation_clamp`) when a helix is selected, so a
    subsequent drag measures its band from the restored pose."""

def orient_layout(self, template: str) -> Result
    """Rigidly rotate the WHOLE drawing about its centroid so its PCA principal axis lands on
    the template's axis: "horizontal" -> 0, "vertical" -> pi/2, "radial" -> the baseline's
    principal angle. Isometry (never creates an overlap; still re-checked). No-op when the
    cloud is isotropic (`principal_angle` returns None) or (radial) no baseline exists.
    Raises ValueError on an unknown template."""
```
`flip_selection` must NOT go through `_clamp_rotation` (it is a reflection, not a rotation).
`reset_selection` must NOT go through `_clamp_rotation` either (it restores an authored pose that
may sit outside the band armed at selection time) — but must re-arm the clamp afterwards.

### Constants — `rna_draw/gui/model/constants.py` (EDIT, +~8 lines)

```
NUDGE_FRACTION = 0.25          # nudge step = node_r * this (~2.5 engine units)
LAYOUT_TEMPLATES = ("radial", "horizontal", "vertical")
```

### Baseline plumbing

- `core.py` (EDIT, +~6): `self._base_x: list[float] = []`, `self._base_y: list[float] = []` in
  `__init__` with a comment pointing at `reset_selection`; export nothing new.
- `io.py` (EDIT, +~4): call `model._set_baseline()` / `self._set_baseline()` at the end of
  `from_ss`, `relayout`, and BOTH branches of `_adopt_document`.
- `history.py` (EDIT, +~4): add `"base_x"` / `"base_y"` to `_capture_state` and `_restore_state`.

### UI — `rna_draw/gui/desktop/arrange_panel.py` (EDIT, 109 → ~230 lines)

Two new `CollapsibleSection`s, inserted between "Selection scope" and "Editing" (mockup order):

**"Move & rotate"** (expanded by default)
- hint `QLabel` (word-wrapped, muted) with the corrected hint text from §D above;
- a row of three buttons: `flip_btn` ("Flip"), `nudge_btn` ("Nudge", checkable), `reset_btn` ("Reset");
- `nudge_btn` toggles an inline 4-way arrow pad (`QGridLayout`: ▲ ◀ ▶ ▼, hidden by default) —
  **RECOMMENDED nudge affordance**: arrow keys are the primary gesture (fast, precise, what users
  reach for); the pad exists for discoverability and mouse-only users. No popup/floating widget.
- when `can_flip()` is False, `flip_btn` is disabled and its tooltip reads:
  *"Mirroring a helix that is attached at both ends would cross the backbone at its junction —
  unavoidable in 2D. Available for a terminal helix, or use Flip drawing."* and a small secondary
  `flip_drawing_btn` ("Flip drawing") stays enabled next to it.

**"Layout template"** (collapsed by default)
- an exclusive row of three checkable `QPushButton`s (`QButtonGroup`, `objectName="segButton"`) —
  Radial / Horizontal / Vertical — the mockup's `segmini` segmented control; Radial checked;
- a row: `fit_btn` ("Fit") + `relayout_btn` ("Relayout", `objectName="primaryButton"`);
- tooltip on the segment row: *"Rotates the finished drawing onto an axis — the layout engines
  have no orientation mode."*

Panel API:
```
flipRequested, flipDrawingRequested, resetRequested, fitRequested, relayoutRequested  # Signal()
nudgeRequested = QtCore.Signal(str)      # "up" | "down" | "left" | "right"
templateChanged = QtCore.Signal(str)     # "radial" | "horizontal" | "vertical"
def template(self) -> str
def set_capabilities(self, can_flip: bool, can_move: bool, can_reset: bool) -> None
```
If the file lands >250 lines, extract the pad into `rna_draw/gui/desktop/nudge_pad.py`
(`class NudgePad(QWidget)` with `nudged = Signal(str)`, ~70 lines).

### UI wiring — `rna_draw/gui/desktop/arrange_actions.py` (NEW, ~110 lines)

`main_window.py` is already 1026 lines and `scene_view.py` 974 — both are pre-existing violations
of the ≤300-line standard. **Do not grow them.** Put the Arrange handlers in their own controller:

```
class ArrangeActions(QtCore.QObject):
    """Wires ArrangePanel's Move&rotate + Layout-template signals to EditorModel + the view.

    Owns the ONE undo push per user gesture, the view refresh, and the honest status readout."""

    def __init__(self, window, panel: ArrangePanel, view: RnaGraphicsView) -> None: ...
    def _model(self) -> EditorModel | None            # window._model, may be None
    def _apply(self, result: Result) -> None          # view.restyle(); window._on_overlap(...)
    def on_flip(self) -> None                         # push_undo -> flip_selection -> _apply
    def on_flip_drawing(self) -> None
    def on_nudge(self, direction: str) -> None        # dir -> (dx, dy) * model.nudge_step()
    def on_reset(self) -> None
    def on_template(self, name: str) -> None          # push_undo -> orient_layout -> _apply
    def on_fit(self) -> None                          # view.fit() only: no model, no undo
    def on_relayout(self) -> None                     # push_undo -> relayout(preset)
                                                      #   -> orient_layout(panel.template())
                                                      #   -> view.set_model() (refit) -> _apply
    def sync_capabilities(self) -> None               # panel.set_capabilities(model.can_flip(), ...)
```
- Direction → engine delta (engine y is UP; the view flips y for screen): `up=(0,+s)`,
  `down=(0,-s)`, `left=(-s,0)`, `right=(+s,0)` with `s = model.nudge_step()`.
- Geometry ops refresh with `view.restyle()` (rebuilds without refitting — keeps zoom/pan).
  Relayout uses `view.set_model()` (coords wholly replaced → refit), exactly as
  `MainWindow._on_style_relayout` already does, and then updates `_engine_label`.
- **Arrow-key nudge**: four `QShortcut`s on the MainWindow (`Qt.Key_Up/Down/Left/Right`),
  `setAutoRepeat(False)` so a held key cannot flood the 100-entry history — one press = one nudge =
  one undo entry. Each shortcut slot no-ops unless `window._modes.current is EditorMode.ARRANGE`
  and the model has a selection.

`main_window.py` (EDIT, +~10 lines only): construct `ArrangeActions` after `_arrange_panel` and
`_view` exist; connect the seven panel signals to it; call `self._arrange.sync_capabilities()` at
the end of the existing `_on_selection`.

### Theme — `rna_draw/gui/desktop/theme.py::mode_accent_qss` (EDIT, +~6 lines)

Today it only recolors sliders / checkboxes / the mode switch. Add the two rules so Arrange's
buttons follow the ACTIVE MODE accent (mockup: `.btn.primary` and `.segmini span.on`):
```
QPushButton#primaryButton { background: {accent}; border-color: {accent}; color: #0a0d0c; }
QPushButton#segButton:checked { border-color: {accent}; color: {accent}; }
```

---

## Style Notes

- Every new function is well under 30 lines; the largest is `orient_layout` (~20) and
  `ArrangePanel._build_move_section` (~25 — mostly widget construction; if it creeps past 30,
  split the button row into `_build_move_buttons`).
- Complexity ≤10 everywhere: `on_nudge` uses a module-level `_DIRECTIONS: dict[str, tuple[float, float]]`
  lookup, not an if-chain; `orient_layout` uses a `_TEMPLATE_TARGET` dict.
- Full type hints + Google-style docstrings (match the existing tone in `transform.py`: state the
  never-silent contract and the *honest* geometric caveat in the docstring, not just in a comment).
- Line budgets to watch (call these out if hit):
  - `transform.py` 163 → ~275. **Under 300 but tight.** If the edit lands >290, extract
    `flip_drawing` + `orient_layout` (the whole-drawing ops) into
    `rna_draw/gui/model/arrange.py` as `LayoutOpsMixin` and add it to `EditorModel`'s bases —
    they call `self._commit` just fine from a sibling mixin.
  - `io.py` 282 → ~288. Add ONLY the `_set_baseline()` calls; no new docstring paragraphs.
  - `arrange_panel.py` 109 → ~230 (extract `nudge_pad.py` if >250).

## Files

| File | Action | Lines Est. | What |
|------|--------|------------|------|
| `rna_draw/gui/model/geometry.py` | create | ~90 | `reflect_indices`, `translate_indices`, `principal_angle` |
| `rna_draw/gui/model/transform.py` | edit | +110 (→~275) | flip / nudge / reset / orient + `can_*` + `_set_baseline` |
| `rna_draw/gui/model/constants.py` | edit | +8 | `NUDGE_FRACTION`, `LAYOUT_TEMPLATES` |
| `rna_draw/gui/model/core.py` | edit | +6 | `_base_x` / `_base_y` fields |
| `rna_draw/gui/model/io.py` | edit | +4 | `_set_baseline()` at the 4 authoring points |
| `rna_draw/gui/model/history.py` | edit | +4 | baseline in `_capture_state` / `_restore_state` |
| `rna_draw/gui/desktop/arrange_panel.py` | edit | +120 (→~230) | "Move & rotate" + "Layout template" sections |
| `rna_draw/gui/desktop/arrange_actions.py` | create | ~110 | `ArrangeActions` controller + arrow-key shortcuts |
| `rna_draw/gui/desktop/main_window.py` | edit | +10 | construct + connect `ArrangeActions` |
| `rna_draw/gui/desktop/theme.py` | edit | +6 | accent rules for `#primaryButton` / `#segButton` |
| `tests/test_model_geometry.py` | create | ~70 | pure-math helpers |
| `tests/test_arrange_ops.py` | create | ~200 | model ops + never-silent + undo |
| `tests/test_arrange_panel.py` | create | ~150 | panel + wiring + accent + shortcuts |

## Steps (green at every step: `pytest -q && ruff check . && mypy rna_draw`)

1. [ ] **`geometry.py`** — `reflect_indices`, `translate_indices`, `principal_angle`.
   - Tests (`tests/test_model_geometry.py`): reflection is an involution and preserves pairwise
     distances within the reflected set; translate touches only the given indices;
     `principal_angle` returns ~0 for a horizontal bar, ~π/2 for a vertical bar, `None` for a
     circle. Verify: mypy clean, ruff complexity ≤10.
2. [ ] **Baseline retention** — `core.py` fields, `io.py` `_set_baseline()` calls, `history.py`
   capture/restore. Behaviour-neutral.
   - Tests: `from_ss` sets a baseline equal to the initial coords; a rotate does not change the
     baseline; `undo`/`redo` round-trips the baseline; `relayout` re-baselines.
3. [ ] **Nudge + Reset** on `TransformMixin` (+ `nudge_step`, `can_reset`).
   - Tests: `test_nudge_moves_only_selected_indices` (unselected coords bit-identical, selected
     shifted by exactly the step); `test_nudge_onto_a_neighbour_is_flagged` (nudge a residue into
     its neighbour → `result.flagged is True`, `result.overlaps` non-empty, `model.flagged` True —
     **the never-silent case**); `test_reset_restores_the_baseline_pose` (rotate → reset → coords
     equal baseline to 1e-9); `test_reset_touches_only_the_selection`; `test_reset_is_a_noop_without_a_baseline`.
4. [ ] **Flip** — `flip_selection`, `can_flip`, `flip_drawing`.
   - Tests: `test_flip_drawing_is_an_isometry` (all pairwise distances preserved; overlap count
     unchanged); `test_flip_terminal_helix_is_clean` (`((((....))))........`, click 0 → 0 overlaps);
     `test_flip_interior_helix_is_reported_flagged_never_silently_clean` (demo SS, click 8 →
     `flagged is True` and `len(overlaps) >= 4`) — the honest-verdict test; `test_can_flip_false_for_an_interior_helix`;
     `test_can_flip_false_without_a_helix_selection`.
5. [ ] **`orient_layout`** + `LAYOUT_TEMPLATES`.
   - Tests: horizontal → `principal_angle ≈ 0`; vertical → `≈ π/2`; radial after horizontal →
     back to the baseline angle; `test_orient_is_an_isometry_and_overlap_neutral`;
     `test_orient_noop_on_isotropic_cloud`; `test_orient_unknown_template_raises`.
6. [ ] **`ArrangePanel`** — the two sections, signals, `set_capabilities`, `template()`.
   - Tests (`tests/test_arrange_panel.py`, follow `tests/test_mode_shell.py` fixtures): sections
     exist and are titled exactly "Move & rotate" / "Layout template"; buttons emit their signals;
     the nudge pad emits `nudgeRequested("up")`; `set_capabilities(False, ...)` disables Flip and
     sets a non-empty tooltip; the checked template segment carries the Arrange accent
     (`#2bd4c2`), mirroring `test_active_segment_carries_its_mode_accent`.
7. [ ] **`ArrangeActions` + `main_window` wiring + theme accent rules.**
   - Tests: one undo entry per Flip / Nudge / Reset / Template / Relayout (push depth +1, and
     `undo()` restores the pre-op coords exactly); Fit pushes NO undo entry; a nudge updates the
     status bar via `_on_overlap` (assert the overlap label text after nudging into a neighbour);
     arrow-key shortcut nudges only in ARRANGE and only with a selection; Relayout re-applies the
     current template (principal angle ≈ 0 after Relayout with Horizontal selected).
8. [ ] **Full suite + coverage.** `pytest -q` (1431 existing + new, all green), `ruff check .`,
   `mypy rna_draw`, coverage ≥90% on every new/edited module.

## Risks

- **`transform.py` line cap.** 163 → ~275 with the four ops. If it exceeds 290, extract
  `flip_drawing` + `orient_layout` into `rna_draw/gui/model/arrange.py` (`LayoutOpsMixin`) rather
  than shrinking docstrings. `io.py` (282 → ~288) has almost no headroom — add only the four
  `_set_baseline()` calls.
- **Flip is a partially-disabled control by design.** For most selections the Flip button is
  disabled with an explanatory tooltip. This is the honest answer to a mathematically impossible
  request; if the user would rather have "flip anyway, shown red", that is a one-line policy
  change in `ArrangePanel.set_capabilities` — flag it for their decision, do not decide it silently.
- **"Radial" is approximate.** It restores the drawing's *principal axis* to the baseline's
  principal angle. After heavy hand-editing the principal axis has drifted, so Radial returns
  "the orientation the engine produced", not a byte-identical pose. Documented, not hidden.
- **PCA degeneracy.** Near-circular structures have no meaningful principal axis;
  `principal_angle` returns `None` and orientation is a no-op (tested). Do not silently rotate by
  a numerically-noisy angle.
- **Baseline is not persisted in the `Document`.** After save→load, Reset restores the *loaded*
  pose, not the original engine layout. Deliberate and documented; persisting it is a Stage 2
  question for the user.
- **`main_window.py` (1026) and `scene_view.py` (974) already violate the ≤300-line standard.**
  This plan does not worsen them (all new UI logic lands in `arrange_actions.py` /
  `arrange_panel.py`). Splitting them is a separate refactor.

## Deferred to Stage 2 (explicitly NOT in this plan)

"Junction / loop" (loop size, junction style), "Selection style", "Bring together / constrain",
free-dragging a motif/range, and the mockup's `segmini` styling retrofit for "Selection scope".
