# Plan: Productionize the M5 layout improvements into the real render pipeline

## Goal
Make `layout_guaranteed` (and therefore CLI/API `-engine auto`) actually use the
measured-best M5 pipeline (per-structure clearance escalation + monotone post-pass),
in-process and time-bounded, so real `rna_draw` output is overlap-free far more often —
not just the benchmark gate.

## Context the coder needs (verified against the tree on 2026-07-10)
- The best measured pipeline currently lives ONLY in `benchmarks/engines.py`:
  `EscalatingClearanceEngine` (clearance ladder, keep fewest-overlap) wrapped by
  `PostPassEngine` (runs `postpass.remove_overlaps` when dirty with ≤`POSTPASS_MAX_WITNESSES`=20
  overlaps at the floor radius r=8). On the 450 hard set: clean 30%→87%, monotone (0/435 worse).
- The real pipeline is `rna_draw/layout/pipeline.py::layout_guaranteed`. Its honest contract
  (`LayoutResult` in `rna_draw/layout/base.py`): result is checker-clean (`flagged=False`) OR
  the guaranteed-clean `SafeFallbackEngine` circle (`flagged=True`) — never a silent overlap.
  `default_engine()` today returns the SUBPROCESS `PuzzlerEngine`.
- `_vienna_layout` IS importable in this env (`abi_version()==(2,7,0)`, `sizeof==64`), so the
  production engine WILL become the default here — existing engine-selection tests must be updated.
- The clearance lever is only on the raw binding
  `_vienna_layout.plot_coords_puzzler_opts(structure, allow_flipping, max_config_changes, clearance)`,
  NOT on `ViennaPuzzlerEngine`'s `plot_coords_puzzler`. So the escalation engine must call the raw
  binding directly and therefore must replicate the input guards `ViennaPuzzlerEngine` gets for free
  (`vienna.py:121-128`: pseudoknot guard + `try/except (RuntimeError, ValueError) -> EngineError`).

## HANG ANALYSIS — RESOLVED: strategy A (in-process, cap clearance at 1.5) IS safe
A diagnosis of the 17 timeouts from the capped-ladder (1.0,1.25,1.5) Step-0 run settles the
question the earlier draft left open. There is NO uninterruptible C hang at ≤1.5:
- **14 of 17 are empty-loop structures.** Puzzler hangs unconditionally (any clearance) on a bare
  empty loop like `().()` (`has_empty_loop` in `base.py` detects the `"()"` substring). These reach
  the in-process engine because `layout_guaranteed`/`_try_primary` only guard pseudoknots. The
  **`has_empty_loop` guard** (raise `EngineError` BEFORE any C call) turns them into instant
  SafeFallback (`flagged=True`) — not a hang. REQUIRED, load-bearing for A.
- **3 of 17 are non-empty-loop, >900nt** (bpRNA_RFAM_43089 / 43161 / 9487). Their BASE C layout
  (`plot_coords_puzzler_opts` at clearance 1.0/1.25/1.5, no post-pass) runs in **~0.1s each — the C
  resolver does NOT hang at ≤1.5.** The entire timeout is in the **Python post-pass**
  (`remove_overlaps` at cap=20 / max_moves=40 grinding a large, many-overlap structure). Python is
  finite and interruptible — no uninterruptible C loop, no forever-freeze of the caller.

Conclusion: A stays — fully in-process, ladder capped at 1.5, zero per-render process overhead, NO
further vendored-C edits, and NO `max_config_changes` C budget needed for hang-safety (the C path is
fast). The only unbounded cost is the bounded-by-construction-but-large Python post-pass, fixed by
**Blocking Fix 1** below. Strategy B (subprocess) and C (in-C budget) are NOT needed and are dropped
from this task (note both as unused alternatives, not implemented).

### Blocking Fix 1 — bound the post-pass wall-time (replaces the C-budget idea)
Add `time_budget_s: float | None` to `PostPassConfig` (in `rna_draw/layout/postpass.py`). In
`remove_overlaps`, record `start = time.monotonic()` and, in the move loop
(`while cur_count > 0 and moves < config.max_moves`), also break when
`time_budget_s is not None and time.monotonic() - start >= time_budget_s`, returning the
best-so-far `(cur_x, cur_y)`. The **monotone / never-worse guarantee is PRESERVED**: every accepted
move strictly reduced the count, so best-so-far ≤ input overlaps regardless of when the loop exits.
- `PostPassConfig.time_budget_s` default `None` (unbounded) so the benchmark and existing
  `test_postpass.py` behavior are unchanged (the benchmark has the 30s hard-kill).
- The PRODUCTION path passes a finite budget (e.g. `PRODUCTION_POSTPASS_BUDGET_S = 2.0`; a value the
  coder may tune so the 3 large non-empty cases finish — 2-3s is the target). `PostPassEngine`
  forwards it into the `PostPassConfig` it builds for `remove_overlaps`.
- This bounds the ONLY slow production path without a subprocess.

### Blocking Fix 2 — wrap the raw binding call so C exceptions route to SafeFallback
`EscalatingClearanceEngine.layout` calls `_vienna_layout.plot_coords_puzzler_opts(...)` with no
error handling today. `pipeline._try_primary` catches ONLY `EngineError`, so a C-level
`RuntimeError`/`ValueError` would propagate uncaught out of `layout_guaranteed`, crashing the caller
and breaking the honest contract. Wrap the raw call in `try/except (RuntimeError, ValueError) as
exc: raise EngineError(...) from exc`, mirroring `vienna.py:124-128`, so any C failure routes to the
SafeFallback (`flagged=True`) instead of escaping.

## Design
- Move the shared composition OUT of `benchmarks/engines.py` INTO the library (leanness — one
  source of truth), and have the benchmark re-import it:
  - New module `rna_draw/layout/production.py` (~180 lines) holding `EscalatingClearanceEngine`,
    `PostPassEngine`, `POSTPASS_MAX_WITNESSES`, `PRODUCTION_CLEARANCE_LADDER`,
    `PRODUCTION_POSTPASS_BUDGET_S`, and a `production_engine()` factory.
  - `benchmarks/engines.py` deletes its copies and imports these names from
    `rna_draw.layout.production` (keeps `build_engine`, `PortfolioEngine`, `PuzzlerOptsEngine`,
    `_parse_opts`, and the full-ladder / unbounded-budget defaults so the benchmark is behaviorally
    unchanged).
- Consolidate the adaptive-radius min-witness ladder. It is currently duplicated 3×
  (`pipeline._largest_clean_node_r`, `benchmarks/engines._best_witnesses`,
  `hard_gate._min_witnesses`). Add ONE generator to `rna_draw/layout/base.py`:
  `iter_adaptive_params(params: OverlapParams) -> Iterator[OverlapParams]` yielding the r∈[floor,
  target] ladder (floor = 0.8·node_r, step 0.25, half-widths scaled by the same ratio, **and
  carrying `params.tol` through unchanged** — `_largest_clean_node_r` passes `tol=params.tol`, so
  dropping it would silently change the render gate). `base.py` is the bottom of the layout import
  DAG (imports nothing engine-y), so pipeline, production, and the benchmark can all import it with
  no cycle. `pipeline._largest_clean_node_r` and the new escalation/post-pass gate helpers must both
  use it. Leave `hard_gate._min_witnesses` untouched unless trivial (outside the shipped package).
- `production_engine() -> LayoutEngine`: returns
  `PostPassEngine(base=EscalatingClearanceEngine(PRODUCTION_CLEARANCE_LADDER),
  time_budget_s=PRODUCTION_POSTPASS_BUDGET_S, name="production")`. Add a `name` kwarg to
  `PostPassEngine.__init__` (default `"postpass"`) so `LayoutResult.engine_name` reads
  `"production"` — no new class needed. Add a `time_budget_s` kwarg (default `None`) forwarded into
  the `PostPassConfig`.
- `EscalatingClearanceEngine` gains, in `__init__`, the ABI guard (`_assert_vienna_abi`, imported
  from `rna_draw.layout.vienna`) so ABI drift fails loudly at construction like the other
  in-process engines; and in `layout()`, guards `is_pseudoknot_free`/`has_empty_loop` (from
  `base.py`) raising `EngineError` on either BEFORE the C call, plus Blocking Fix 2's
  `try/except (RuntimeError, ValueError) -> EngineError` around the raw binding call.

### Composition / adaptive-radius interaction (item #3)
No conflict — the two adaptive searches already agree (both r∈[8,10], step 0.25):
- `EscalatingClearanceEngine` ranks clearances by min-witnesses over the ladder and returns the
  fewest-overlap coords; `PostPassEngine` runs its gate/skip + post-pass at the floor radius
  `POSTPASS_PARAMS` (r=8, == the r=8 candidate `iter_adaptive_params` yields).
- `layout_guaranteed` then calls `_largest_clean_node_r` on the returned coords and renders at the
  largest clean radius. A structure the production engine makes clean at r=8 is therefore found
  clean at r=8 by the pipeline (gate radius == render radius, frozen checker untouched) — NOT
  needlessly sent to fallback. `_largest_clean_node_r` remains the unconditional gate and the
  monotone post-pass runs before the fallback decision, so the never-silent-overlap contract holds.

### Wiring (item #2)
- `pipeline.default_engine()` precedence becomes:
  1. `production_engine()` if `_production_available()` (extension imports AND ABI matches);
  2. else `PuzzlerEngine()` if `PuzzlerEngine.is_available()` (subprocess RNAplot);
  3. else `LegacyEngine()`.
  Add `_production_available() -> bool` (import `rna_draw._vienna_layout`; compare `abi_version()` /
  `sizeof_puzzler_options()` to `EXPECTED_*`; return False on ImportError or drift) so tests can
  monkeypatch it. Keep complexity ≤10 (three-branch early-return chain).
- `resolve_engine`: add `"production"` → `production_engine()`. `"auto"` still returns `None`
  (pipeline uses `default_engine()`), so the CLI default `-engine auto` now gets production when
  available — the intended "auto default when the extension is importable".
- `draw.py`: add `production` to the `-engine` help string. No other CLI change.
- `rna_draw/layout/__init__.py`: export `production_engine` (at minimum the factory).
- Back-compat: `layout_guaranteed`'s signature and the `LayoutResult` contract are unchanged.
  `benchmarks.engines.EscalatingClearanceEngine` / `PostPassEngine` must still be importable
  (re-exported) — `tests/test_postpass.py:282` imports `from benchmarks.engines import
  EscalatingClearanceEngine`.

## Style Notes
- Repo config: `ruff target-version = py39`, `from __future__ import annotations` everywhere, full
  type hints + docstrings, functions ≤30 lines / ≤3 indent / complexity ≤10.
- `EscalatingClearanceEngine.layout` (guards + ladder loop ranked by min-witnesses) stays ≤30 lines
  by pushing the min-witnesses scan into a helper that consumes `iter_adaptive_params`.
- `remove_overlaps`'s loop gains one `time.monotonic()` break condition — lift it into a named
  predicate (`_budget_exceeded(start, config)`) so the `while`/`break` stays readable and complexity
  stays ≤10.
- `default_engine()`'s 3-way availability chain stays well under complexity 10.

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| rna_draw/layout/production.py | create | ~185 | `EscalatingClearanceEngine`, `PostPassEngine`, `POSTPASS_MAX_WITNESSES`, `PRODUCTION_CLEARANCE_LADDER`, `PRODUCTION_POSTPASS_BUDGET_S`, `production_engine()` |
| rna_draw/layout/postpass.py | edit | +~10 | `PostPassConfig.time_budget_s`; `time.monotonic` break in `remove_overlaps` loop (monotone preserved) |
| rna_draw/layout/base.py | edit | +~25 | `iter_adaptive_params` (carries `tol`) + `MIN_NODE_R_FRACTION`/`NODE_R_STEP` moved from pipeline |
| rna_draw/layout/pipeline.py | edit | ~+15/-20 | `default_engine` precedence, `_production_available`, `resolve_engine "production"`, `_largest_clean_node_r` uses `iter_adaptive_params` |
| rna_draw/layout/__init__.py | edit | +~5 | export `production_engine` |
| rna_draw/draw.py | edit | +1 | `-engine` help string |
| benchmarks/engines.py | edit | ~-90 | delete moved classes, import from library, keep benchmark-only engines |
| tests/test_layout_pipeline.py | edit | +~40 | update `TestEngineSelection`; production property/finite/dirty→clean cases (`@pytest.mark.timeout`) |
| tests/test_postpass.py | edit | +~15 | `time_budget_s` bound test (still never-worse) |
| tests/test_production_engine.py | create | ~120 | escalation+postpass unit tests, empty-loop guard/no-hang, C-error→EngineError, ABI guard |

## Steps (each with a pass/fail check)

0. [ ] **MEASURE (already run — record the numbers in the commit).**
   - Full-ladder post-pass baseline: `python -m benchmarks.hard_gate run --engine postpass --set
     hard` (or existing `benchmarks/gate_result_postpass.json`) — ~87% clean, 395/450 clean-total.
   - Capped ladder: `python -m benchmarks.hard_gate run --engine postpass:1.0,1.25,1.5 --set hard`.
   - Diagnosis (done): 17 capped timeouts = 14 empty-loop (guard→fast fallback) + 3 large
     non-empty (post-pass-bound, fixed by budget). C base layout ≤0.1s at clearance ≤1.5.
   - Pass/fail: **A confirmed** (in-process, cap 1.5, post-pass time-budget). No B/C.

1. [ ] **Add `iter_adaptive_params` to `base.py`** (carrying `params.tol`) and move
   `MIN_NODE_R_FRACTION`/`NODE_R_STEP` there; refactor `pipeline._largest_clean_node_r` to consume
   it (identical values → identical behavior).
   - Test: existing `TestAdaptiveRenderRadius` still passes (node_r == 9.0); add an assertion that
     the params yielded carry the input `tol` (byte-identical gate). `mypy`/`ruff` clean.

2. [ ] **Bound the post-pass** (`postpass.py`): add `PostPassConfig.time_budget_s: float | None =
   None`; add the `time.monotonic` break in `remove_overlaps`'s move loop returning best-so-far.
   - Test (`tests/test_postpass.py`): a large/dirty case with a tiny `time_budget_s` (e.g. 0.0 or
     1e-6) returns with `report_after.num_overlaps <= report_before.num_overlaps` (monotone
     preserved) and does so quickly; `time_budget_s=None` reproduces prior behavior.

3. [ ] **Create `rna_draw/layout/production.py`**: move `EscalatingClearanceEngine` (full-ladder
   default `(1.0,1.25,1.5,1.75,2.0)` to keep benchmark identical) and `PostPassEngine` (`name` +
   `time_budget_s` kwargs) from the benchmark; add `_assert_vienna_abi` in
   `EscalatingClearanceEngine.__init__`; add `is_pseudoknot_free`/`has_empty_loop` guards + the
   `try/except (RuntimeError, ValueError) -> EngineError` around the raw binding call (Blocking Fix
   2); add `PRODUCTION_CLEARANCE_LADDER = (1.0,1.25,1.5)`, `PRODUCTION_POSTPASS_BUDGET_S = 2.0`, and
   `production_engine()`. Reuse `postpass.remove_overlaps`, `POSTPASS_PARAMS`, `iter_adaptive_params`.
   - Test (`tests/test_production_engine.py`, `@pytest.mark.skipif` on `_production_available`,
     `@pytest.mark.timeout(20)` on hang-prone cases):
     - `test_production_engine_finite_coords`: coords finite, len == n on a few structures.
     - `test_empty_loop_raises_engine_error_no_hang`: `EscalatingClearanceEngine().layout("(().())")`
       raises `EngineError`, returns within timeout (no hang).
     - `test_pseudoknot_raises_engine_error`.
     - `test_c_failure_becomes_engine_error`: monkeypatch the raw binding to raise `RuntimeError` →
       `layout()` raises `EngineError` (not `RuntimeError`).
     - Verify: `ruff` complexity ≤10 on every new function.

4. [ ] **Point the benchmark at the library**: `benchmarks/engines.py` imports
   `EscalatingClearanceEngine`, `PostPassEngine`, `POSTPASS_MAX_WITNESSES` from
   `rna_draw.layout.production`; delete local copies; keep `build_engine`, `PortfolioEngine`,
   `PuzzlerOptsEngine`, `_parse_opts`, `_best_witnesses` (or re-point it at `iter_adaptive_params`).
   - Test: `tests/test_postpass.py` (`from benchmarks.engines import EscalatingClearanceEngine`)
     still passes.
   - Reproducibility check: verify the **CLEAN-TOTAL is unchanged (395/450)**, NOT the timeout
     count — moving the guards into the shared class converts the 14 empty-loop inputs from
     30s-hard-kill timeouts into instant `EngineError`s, which `hard_gate` already records as
     `witnesses=-1` (an error, not a clean); clean rate is unchanged. Confirm `hard_gate` catches
     the `EngineError` gracefully (it wraps `engine.layout` in `try/except Exception`).

5. [ ] **Wire into the pipeline** (`pipeline.py`): add `_production_available()`; update
   `default_engine()` to the 3-way precedence; add `"production"` to `resolve_engine`; update
   `draw.py` help; export `production_engine` in `layout/__init__.py`.
   - Test (`tests/test_layout_pipeline.py`):
     - Update `TestEngineSelection`: monkeypatch `_production_available` → True asserts
       `default_engine()` is the production engine; → False with `PuzzlerEngine.is_available` True
       asserts `PuzzlerEngine`; both False asserts `LegacyEngine`.
     - `resolve_engine("production")` returns an engine with `name == "production"` (skipif).
     - `test_never_silent_overlap_property`: add the real production engine as a parametrize case
       (skipif unavailable, **`@pytest.mark.timeout(10)`** mirroring `test_vienna_binding.py:461`) —
       `flagged or report.passed` must hold.

6. [ ] **Dirty-stock → clean regression test.** Pick ONE concrete dot-bracket where plain in-process
   puzzler stays dirty over [8,10] (→ `layout_guaranteed(engine=ViennaPuzzlerEngine())` gives
   `flagged=True`) but production renders it clean (`flagged=False`). Selection: scan
   `benchmarks/worst_set.json` for the first such structure, embed its dot-bracket as a test
   constant.
   - Test: `test_production_cleans_a_stock_dirty_structure` asserts old-default flagged vs
     production `flagged is False and report.passed` (skipif + `@pytest.mark.timeout`).
   - Pass/fail: the two `LayoutResult`s differ as asserted; if NONE found in `worst_set.json`,
     report it (production adds nothing on that corpus — escalate).

7. [ ] **Full toolchain gate.** `ruff check`, `mypy`, `pytest` green; coverage ≥90% (the raw-binding
   call line may need a `# pragma: no cover` for the extension-absent CI path, matching
   `puzzler.py`).
   - Pass/fail: all three tools clean, coverage ≥90%.

8. [ ] **MANUAL end-to-end confirmation (needs the corpus; report numbers, do not gate CI).**
   - `python -m benchmarks.hard_gate run --engine <production spec> --set hard` clean% matches the
     benchmark PostPassEngine (~87%) within the (now zero-cost) hang-safety change.
   - `rna_draw -ss <a sample dirty structure> -engine auto -out /tmp/prod_sample` produces a PNG and
     `layout_guaranteed(...).flagged is False` for it (overlap-free real output).
   - Pass/fail: clean% within tolerance and the sample PNG is checker-clean.

## Risks / things to watch
- **`_production_available` making production the default in this env WILL break the current
  `test_default_engine_is_puzzler_when_available`** — Step 5 explicitly updates those tests via a
  monkeypatchable `_production_available`. Do not skip.
- **Empty-loop guard is load-bearing**: without it the in-process engine hangs the caller on
  `()`-containing structures regardless of clearance. REQUIRED (Step 3).
- **Post-pass time-budget must preserve monotonicity**: return best-so-far, never a partially
  applied worse layout (each accepted move already reduced the count). Step 2 test asserts this.
- **`iter_adaptive_params` must carry `params.tol`** and keep the 0.8 fraction / 0.25 step / 0.75
  half-width ratio byte-identical, or the render gate silently shifts. Step 1 test asserts `tol`.
- **Moving classes out of `benchmarks/engines.py`** must keep the exact public names re-exported or
  `tests/test_postpass.py` and `hard_gate.build_engine` break. Step 4 reproducibility check uses the
  CLEAN-TOTAL (395/450), not the timeout count.
- Do NOT modify `rna_draw/overlap.py` or `geometry.py` (frozen checker). Out of scope: deep-rRNA
  constructive engine, F2 aesthetic metric, the 15 empty-loop C-hang structures (guarded to
  fallback, not fixed), strategy B (subprocess) and C (in-C budget) — both unnecessary given the
  diagnosis.

## MACHINE-READABLE SUMMARY
```yaml
plan: productionize-m5-layout
revision: 2   # addresses plan-critic REVISE; hang question resolved by timeout diagnosis
hang_strategy: A                          # in-process, clearance ladder capped at 1.5; CONFIRMED SAFE
hang_diagnosis: "17 capped-ladder timeouts = 14 empty-loop (guard->fast fallback) + 3 large non-empty (post-pass-bound, not C). C base layout <=0.1s at clearance<=1.5"
hang_bound_mechanism: postpass_time_budget_s   # NOT a C max_config_changes budget; C does not hang at <=1.5
strategy_B_subprocess: dropped            # unnecessary; no forever-hang to escape
strategy_C_in_c_budget: dropped           # unnecessary; C path is fast
blocking_fix_1: "PostPassConfig.time_budget_s + time.monotonic break in remove_overlaps loop; monotone preserved (best-so-far <= input)"
blocking_fix_2: "wrap raw plot_coords_puzzler_opts in try/except (RuntimeError,ValueError)->EngineError (mirror vienna.py:124-128)"
folded_concerns:
  - "benchmark reproducibility check = clean-total 395/450, NOT timeout count (guards convert empty-loop timeouts to instant EngineError, clean rate unchanged; hard_gate records EngineError as witnesses=-1)"
  - "iter_adaptive_params must carry params.tol (not just scale node_r/half-widths)"
  - "production never-silent-overlap test needs @pytest.mark.timeout(10) (mirror test_vienna_binding.py:461)"
new_module: rna_draw/layout/production.py
new_public_api: [production_engine, EscalatingClearanceEngine, PostPassEngine, PRODUCTION_CLEARANCE_LADDER, PRODUCTION_POSTPASS_BUDGET_S]
edited_frozen_adjacent: postpass.py   # adds time_budget_s only; default None keeps benchmark/tests unchanged
shared_helper_added: rna_draw/layout/base.py::iter_adaptive_params   # dedupes 3 adaptive-radius ladders, carries tol
default_engine_precedence: [production_if_available, subprocess_puzzler, legacy]
cli_change: "-engine gains 'production'; 'auto' now selects production when _vienna_layout imports"
contract_preserved: [layout_guaranteed_signature, LayoutResult_clean_or_flagged, postpass_monotone]
frozen_untouched: [rna_draw/overlap.py, rna_draw/geometry.py]
required_guard: has_empty_loop -> EngineError -> SafeFallback   # prevents unconditional in-process C hang
tests: [adaptive_params_carries_tol, postpass_time_budget_monotone, production_finite_coords, empty_loop_no_hang, pseudoknot_error, c_failure_becomes_engine_error, engine_selection_updated, never_silent_overlap_prod_timeout10, stock_dirty_becomes_clean]
manual_verification: [hard_gate_clean_pct_~87, cli_auto_produces_overlap_free_png]
open_decisions:
  - "engine_name string: 'production' (via PostPassEngine name kwarg) vs reusing 'postpass'"
  - "PRODUCTION_POSTPASS_BUDGET_S value (2.0s proposed; tune so the 3 large non-empty cases finish)"
  - "if no worst_set.json structure shows dirty->clean, production's real-corpus value is questioned (escalate)"
status: READY_FOR_PLAN_CRITIC
```
