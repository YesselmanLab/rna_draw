# Runbook: Constructive overlap-free layout engine (M5.3)

## Status
- State: NOT_STARTED
- Updated: 2026-07-11 · Plan file: `.claude/plans/constructive-engine-runbook.md`
- Branch: `modernize-nonoverlap-layout`

## Resume protocol
Read this file top-to-bottom → find the first step whose box is not `[x]` → re-verify the
**previous** checkpoint's PASS check still holds (re-run its command) → continue from the first
unchecked step. Never mark a step `[x]` without running its PASS command and pasting the evidence
into its **Log** line. The engine is built **bottom-up**: each milestone is a shippable "build"
that leaves the tree green (ruff + mypy + pytest all pass) and, from M4 on, moves the published
status chart. If a PASS check regresses on a later step, STOP — do not paper over it.

## Goal & done-definition
Build a Python `LayoutEngine` named `"constructive"` that produces an overlap-free, conventional
(straight helices / round loops) layout **by construction** — bottom-up tree-DP on the loop/stem
tree with exact per-loop angular interval packing + monotone radius inflation — verified on every
output by the FROZEN M2 checker (`check_overlaps`).

The whole run is DONE when ALL hold:
1. `python -m benchmarks.hard_gate run --engine constructive --set hard --workers 10` reports
   **clean ≥ 428/450 (≥ 95%)** and **TOTAL OVERLAPS well below 945** (target < 300; the current
   production build is 393/450 = 87.3% / 945 overlaps). Every residual is flagged, never silent.
2. The constructive engine is wired into `rna_draw/layout/pipeline.py` as (a) the compact
   guaranteed-clean fallback **replacing** `SafeFallbackEngine`, and (b) primary on structures the
   production engine leaves dirty — with `layout_guaranteed`'s honest "clean-or-flagged, never a
   silent overlap" contract intact (verified by `test_layout_pipeline.py`).
3. Toolchain green: `ruff check .`, `mypy rna_draw`, and `pytest` all pass; new code ≥ 90% covered.

If target (1) proves unreachable because a real fraction of the deep-rRNA tail is genuinely
un-layoutable overlap-free at a conventional canvas (an acknowledged strategy risk), the honest
deliverable is **overlap-free + flagged low-compactness** for those, and this triggers the F3
escalation Global stop condition below (renegotiate scope with the human) rather than silently
eroding the target.

## Preconditions (check each before starting)
- [ ] On branch `modernize-nonoverlap-layout`, working tree committable (`git status` clean enough
      that new work is separable). If dirty with unrelated churn, branch or stash first.
- [ ] Compiled `rna_draw._vienna_layout` importable + ABI-matched: `python -c "from rna_draw.layout.production import production_engine; production_engine()"` exits 0. (Needed because
      `benchmarks/engines.build_engine` imports `production`, which imports `_vienna_layout`.)
- [ ] Baseline reproduces: `python -m benchmarks.hard_gate run --engine production --set worst --workers 10`
      runs to completion and prints a NON-CLEAN / TOTAL line (records the number we must beat).
- [ ] `benchmarks/worst_set.json` (40 structs: 36 in 1200-4000, 2+2 smaller) and
      `benchmarks/hard_set.json` (450) both present.
- [ ] Toolchain baseline green NOW: `ruff check . && mypy rna_draw && pytest -q` all pass
      (so any later red is attributable to this work).

## Protected resources (READ-ONLY — never edit in place)
- `rna_draw/overlap.py`, `rna_draw/geometry.py`, `rna_draw/spatial_hash.py` — the FROZEN M2
  checker (the arbiter) and its geometry. The engine IMPORTS `check_overlaps`/`OverlapParams`/
  the distance primitives; it must NEVER modify their semantics, tolerance, or exclusions. Any
  change here invalidates every prior benchmark and is a Global stop condition.
- `benchmarks/hard_set.json`, `benchmarks/worst_set.json` — frozen measurement sets. Read only;
  do not re-`select`/`worst` them (that would move the goalposts vs. the 393/450 baseline).
- `benchmarks/gate_result_*.json` — prior baselines. The gate WRITES `gate_result_constructive.json`
  (a NEW path); do not overwrite the existing production/puzzler result files.
- `/Users/jyesselman2/Downloads/dbnFiles/` (bpRNA corpus, `CORPUS`) — raw reference data. Read only.
- `tests/resources/layout_baseline.json`, existing `tests/**` — do not weaken existing assertions
  to make new code pass; add new tests instead.
- `rna_draw/parameters.py` (NODE_R=10, PRIMARY_SPACE=20, PAIR_SPACE=23) — read the target geometry
  from here; do not retune it for this engine.
Destructive ops on anything above require a backup + explicit human approval.

## Reuse (do NOT reinvent)
- `rna_draw/layout/structure_tree.py`: `build_structure_tree(pair_map) -> StructureTree` with
  `Loop(closing_pair, members, children)`, `Branch(closing_pair, start, end)`, `exterior`
  (`closing_pair is None`), `loop_center`, `lca_loop_and_branches`. BUILD ON THIS. Extend it only
  additively (new fields/functions) and keep `test_structure_tree.py` green.
- `rna_draw/overlap.py`: `check_overlaps(x, y, pair_map, params) -> OverlapReport` (`.passed`,
  `.num_overlaps`, `.witnesses`), `OverlapParams(node_r, backbone_half_width, pair_half_width, tol)`,
  `rescale_coords(x, y, target_backbone_step)`.
- `rna_draw/geometry.py`: `point_segment_distance`, `segment_segment_distance` for envelope math.
- `rna_draw/layout/base.py`: `LayoutEngine` Protocol (`name` + `layout(secstruct)->(x,y)`),
  `iter_adaptive_params`, `is_pseudoknot_free`, `has_empty_loop`.
- `rna_draw/layout/pipeline.py`: `layout_guaranteed`, `_largest_clean_node_r`, `_fallback_result`.
- `rna_draw/render_rna.get_pairmap_from_secstruct`.
- `benchmarks/engines.py` `build_engine(name)` + `benchmarks/hard_gate.py` (`--engine`, `--set`).

## Geometry contract (the invariants every step gates against)
- Output `(x, y)`: one entry per nucleotide, median consecutive-nucleotide step ≈ `PRIMARY_SPACE`
  (=20). Finish each layout with `rescale_coords(x, y, PRIMARY_SPACE)`.
- Gate metric = the frozen checker at the adaptive radius ladder `iter_adaptive_params(OverlapParams())`
  (node_r 10→8 step 0.25, half-widths 0.75·r). "Clean" = min witness count over the ladder is 0.
- **Minkowski inflation radius** `RHO = node_r + max(backbone_half_width, pair_half_width)` at the
  TARGET radius = `10 + 7.5 = 17.5`. Envelope disjointness must be defined so that two subtree
  envelopes separated by ≥ 0 in the RHO-inflated metric ⇒ their primitives clear the checker at
  node_r=10. (Belt-and-suspenders: the checker still verifies; RHO is the construction margin.)
- Straight helix: a stem is a rigid ladder — the two paired strands parallel, pair-partner disks
  `PAIR_SPACE`(=23) apart across the rung, consecutive pairs one backbone step along the axis.
- Round loop: unpaired members + child-branch attachment points placed on a circle of radius `r_loop`
  large enough that non-adjacent loop disks clear (center distance ≥ 2·node_r).

## Milestones (each a shippable build)

### M1 — Envelope + exact angular packing on ONE loop
Goal: a single multiloop (closing stem + k hairpin children) laid out clean **by construction**.

#### S1 — Scaffold the `constructive` subpackage + engine skeleton   `[ ]`
- **Action:** Create `rna_draw/layout/constructive/__init__.py` exporting `ConstructiveEngine`
  (class with `name = "constructive"` and `layout(secstruct)->(x,y)`). Initial `layout` may handle
  only the trivial cases (n==0 → `([],[])`; n<2 → zeros) and raise `EngineError` otherwise — a
  deliberate stub filled by later steps. Register `"constructive"` in `benchmarks/engines.build_engine`
  and in `rna_draw/layout/pipeline.resolve_engine`. Add `rna_draw/layout/constructive/geometry_helpers.py`
  (pure math: helix ladder placement, loop-circle placement, wedge envelope) with NO checker import
  in the pure-math module.
- **Success (PASS):** `python -c "from rna_draw.layout.constructive import ConstructiveEngine; e=ConstructiveEngine(); assert e.name=='constructive'; print(e.layout(''))"` prints `([], [])`;
  `python -c "from benchmarks.engines import build_engine; build_engine('constructive')"` exits 0;
  `ruff check rna_draw/layout/constructive && mypy rna_draw/layout/constructive` pass.
- **Failure (FAIL):** import error, name mismatch, `build_engine` KeyError/ValueError, or ruff/mypy red.
- **On failure:** retry ≤2 (fix import wiring) → else escalate.
- **Log:**

#### S2 — Straight-helix ladder placer (a stem in isolation)   `[ ]`
- **Action:** In `geometry_helpers.py`, `place_stem(depth, base_point, axis_dir) -> coords for the
  stem's paired indices` producing a rigid ladder: rungs `PAIR_SPACE` apart across, `PRIMARY_SPACE`
  rise along `axis_dir` per pair. Add `tests/test_constructive_geometry.py`.
- **Success (PASS):** new test builds an isolated stem of depths 2..10 into full coords + pair_map,
  runs `check_overlaps(...).passed is True` at `OverlapParams()` for every depth. `pytest tests/test_constructive_geometry.py -q` passes.
- **Failure (FAIL):** any depth reports ≥ 1 witness, or partner disks not `PAIR_SPACE` apart (±1e-6).
- **On failure:** retry ≤2 (adjust rung width / rise). If a stem alone cannot be made clean, the
  geometry contract is wrong — STOP and re-derive `PAIR_SPACE`/`PRIMARY_SPACE` relation, do not
  loosen the checker.
- **Log:**

#### S3 — Round-loop circle placer with EXACT angular interval packing   `[ ]`
- **Action:** `place_loop(loop, child_envelopes) -> (member_coords, per_child_anchor+angle)`.
  Children exit in fixed backbone order; each child subtends an angular interval sized from its
  envelope half-angle as seen from the loop center; reserve the parent-facing sector (for the
  closing pair / exterior gap); pack intervals exactly around the circle. If total required angle
  > 2π (minus reserved), **monotone-inflate** `r_loop` (which shrinks every child's subtended
  angle) and re-pack — a deterministic increasing search, no iterative solver. Place unpaired
  members on the residual arc.
- **Success (PASS):** unit test packs k=3..12 equal children: returned intervals are disjoint,
  ordered, sum ≤ 2π−reserved, and `r_loop` is the smallest on a fixed step-grid that fits. Assert
  monotonicity: larger children ⇒ `r_loop` non-decreasing.
- **Failure (FAIL):** overlapping/misordered intervals, sum > available angle, or non-monotone radius.
- **On failure:** retry ≤2 → else escalate (this is the algorithmic core; a genuine flaw here is a
  research decision point, see Risks R1).
- **Log:**

#### S4 — Compose S2+S3 into `layout` for a single multiloop; verify clean by construction   `[ ]`
- **Action:** Wire `ConstructiveEngine.layout` for the depth-1 case: exterior → one closing stem
  (`place_stem`) → one loop (`place_loop`) whose children are hairpins (each a `place_stem` + a tiny
  terminal loop). Rotate each child so its long axis points radially outward before packing. End
  with `rescale_coords(..., PRIMARY_SPACE)`. Add a synthetic generator
  `make_multiloop(degree, hairpin_depth)` in the test module.
- **Success (PASS):** `tests/test_constructive_geometry.py` lays out multiloops of degree 3..12 ×
  hairpin_depth 2..6 and asserts `check_overlaps(x, y, pair_map, OverlapParams()).passed` for ALL
  (≥ 40 synthetic structures, 0 witnesses each). Median backbone step within 5% of `PRIMARY_SPACE`.
- **Failure (FAIL):** any synthetic multiloop reports ≥ 1 witness, or backbone step off by > 5%.
- **On failure:** retry ≤2 (the near-universal cause is under-inflated `r_loop` or a child whose
  radial rotation is wrong). If a specific degree persistently fails, capture it as a regression
  fixture and narrow the interval math. Escalate after 2.
- **Log:**

### CHECKPOINT A (after M1)
- All M1 steps `[x]`; `ruff check . && mypy rna_draw && pytest -q` green; commit
  "feat: constructive engine — single-loop envelope + exact angular packing (clean by construction)".
- Verifier: **`test-adversary`** on `tests/test_constructive_geometry.py` (verdict ROBUST) — it must
  try degenerate loops (degree 3 with deep children, a loop that forces large inflation) and confirm
  none produce a silent checker-clean claim that the frozen checker actually flags.

### M2 — Bottom-up composition up the WHOLE tree
Goal: full recursive tree-DP; any pseudoknot-free structure clean by construction.

#### S5 — Subtree WEDGE/cone envelope in the RHO-inflated metric   `[ ]`
- **Action:** `subtree_envelope(branch, laid_out_local_coords) -> Envelope` (a cone/wedge anchored
  at the branch's parent-facing pair: apex, axis direction, half-angle, radial extent), computed as
  the RHO-inflated (=17.5) bounding wedge of every primitive in the subtree. Bottom-up: a loop's
  envelope is derived from its packed children's envelopes + its own ring. Pure geometry, no checker.
- **Success (PASS):** unit test: for random small subtrees, EVERY subtree primitive lies inside the
  reported envelope inflated by RHO (assert containment numerically). Two sibling envelopes returned
  by `place_loop` with disjoint angular intervals are separated by ≥ 0 in the RHO metric.
- **Failure (FAIL):** any primitive outside its envelope, or "disjoint" siblings whose RHO-inflated
  footprints actually intersect.
- **On failure:** retry ≤2. If envelope containment cannot be made to hold, the induction is broken —
  STOP (Risk R3); do not proceed to S6, because composition correctness depends on this invariant.
- **Log:**

#### S6 — Recursive `layout` over the full StructureTree (interior)   `[ ]`
- **Action:** Replace S4's depth-1 special case with a general post-order recursion over
  `build_structure_tree(pair_map)`: lay out each child subtree in its own local frame, compute its
  envelope (S5), pack children into the parent loop (S3) rotating each so its envelope axis points
  radially outward, translate/rotate each child rigidly into place, recurse up. Handle internal
  loops / bulges (degree-2 loops) and stacked stems as special cases of the same packer.
- **Success (PASS):** `tests/test_constructive_engine.py` (new) lays out a curated set of nested
  synthetics (nested multiloops, internal loops, bulges, long stems) — ≥ 20 structures — and asserts
  `check_overlaps(...).passed` for all at `OverlapParams()`.
- **Failure (FAIL):** any structure ≥ 1 witness, or a recursion error (e.g. exterior mishandled).
- **On failure:** retry ≤2 → capture the failing structure as a fixture, isolate whether the fault is
  packing (S3), envelope (S5), or composition (this step). Escalate after 2.
- **Log:**

#### S7 — Exterior loop (5'/3' tails, multiple top-level branches, no closing pair)   `[ ]`
- **Action:** Special-case `exterior` (`closing_pair is None`): lay its top-level branches along a
  line or open arc (no reserved parent sector), place leading/trailing single-stranded tails, ensure
  the open backbone does not collide with branch envelopes. This is the one loop with an OPEN boundary.
- **Success (PASS):** new tests: structures with (a) 5' tail + 3' tail, (b) 2–5 top-level stems,
  (c) all-unpaired string, (d) single hairpin with tails — every one `check_overlaps(...).passed`.
- **Failure (FAIL):** any exterior case reports a witness or raises.
- **On failure:** retry ≤2 → escalate. (Exterior handling is a known sharp edge — Risk R4.)
- **Log:**

#### S8 — Belt-and-suspenders: verify + honest self-flag inside the engine   `[ ]`
- **Action:** After building `(x, y)`, `ConstructiveEngine.layout` runs `check_overlaps` at the
  adaptive floor; if a residual slips through (float fragility), apply ONE bounded re-inflation of
  the offending loop(s) and re-check; if STILL dirty, the engine raises `EngineError` (so the honest
  pipeline can flag) rather than returning a silent-overlap layout. Use epsilon margins throughout
  (no exact predicates). Keep this internal to the engine; do not touch `overlap.py`.
- **Success (PASS):** a fault-injection test (temporarily shrink a loop radius via a seam) shows the
  engine either re-inflates to clean or raises `EngineError` — it NEVER returns coords the frozen
  checker flags. `pytest tests/test_constructive_engine.py -q` green.
- **Failure (FAIL):** engine returns coords with ≥ 1 witness without raising.
- **On failure:** retry ≤2 → escalate (this is the never-silent-overlap contract; non-negotiable).
- **Log:**

#### S9 — First real-data measurement on `worst_set.json`   `[ ]`
- **Action:** `python -m benchmarks.hard_gate run --engine constructive --set worst --workers 10`.
  (No code change — measurement only. Writes `gate_result_constructive.json`.)
- **Success (PASS):** every one of the 40 worst structures is either clean (witnesses 0) or a
  recorded error/timeout (never a silent dirty draw that the pipeline would ship unflagged); AND
  clean count on `worst_set` strictly exceeds production's clean count on the same set (record both).
  Target: ≥ 30/40 clean.
- **Failure (FAIL):** clean count ≤ production's on worst_set, OR > 10 errors/timeouts (points to a
  perf or correctness gap, see R1/R2).
- **On failure:** triage per structure. If errors are TIMEOUTS on the largest (3000–4000nt) → Risk R2
  (Python speed) decision point: proceed to M4 anyway to get the full picture, note the timeout count,
  defer to M6 C++ note. If DIRTY (should be impossible after S8) → correctness bug, back to S5–S8.
- **Log:**

### CHECKPOINT B (after M2)
- All M2 steps `[x]`; toolchain green; commit "feat: constructive engine — full-tree bottom-up
  composition, clean-by-construction on worst_set".
- Verifier: **`completeness-verifier`** on the constructive subpackage (verdict COMPLETE) — no stubs,
  no `raise NotImplementedError`, exterior + internal-loop + bulge cases all really handled.

### M3 — Compactness pass (downward radius minimization) + F2 aesthetic check
Goal: not just clean, but conventional/compact — not blown up by monotone inflation.

#### S10 — Downward per-loop radius-MINIMIZATION binary search   `[ ]`
- **Action:** After the bottom-up build, a top-down pass: for each loop, binary-search the SMALLEST
  `r_loop` (down to the S3 fit-floor) that keeps the subtree checker-clean, re-placing children on
  the tighter circle. Monotone/greedy per loop; re-verify with the checker after each shrink; never
  accept a shrink that introduces a witness.
- **Success (PASS):** on the M1/M2 synthetics, every structure stays clean AND total bbox area drops
  vs. the pre-minimization build (record median shrink). `pytest` green.
- **Failure (FAIL):** any structure becomes dirty after minimization, or bbox does not shrink on any.
- **On failure:** retry ≤2 (loosen the shrink step, add a clearance epsilon) → else keep the
  pre-minimization coords (correctness beats compactness) and note it.
- **Log:**

#### S11 — F2 per-loop inflation-factor aesthetic metric   `[ ]`
- **Action:** Add `constructive/metrics.py`: per-loop `inflation_factor = r_loop / minimal_radius_for_
  nucleotide_count` (topology-derived), plus bbox-area vs the production engine on a sample. Report
  max & mean inflation factor. Pre-commit a threshold (e.g. mean ≤ 1.5, max ≤ 3.0 on 300–1200nt;
  wider for 1200–4000nt) BEFORE measuring — write the threshold into this step's Log first.
- **Success (PASS):** on a 30-structure hard-set slice (10 per bucket), mean/max inflation factors
  are within the pre-committed thresholds for ≥ 90% of structures; bbox-area ratio vs production
  median ≤ ~1.3× on the two smaller buckets (the current production build is ~1.0×, so this bounds
  the compactness cost of construction).
- **Failure (FAIL):** > 10% of the slice exceeds the inflation threshold, or median bbox ratio > 1.5×.
- **On failure:** this is Risk R1 realized (angular packing + monotone inflation NOT compact on big
  multiloops). Decision point: (a) improve the packer (rotate-long-axis-radial harder, tighter
  reserved sector) and retry ≤2; (b) if still over, FLAG those structures low-compactness (honest,
  per F3) rather than claim conventional — and if the flagged fraction would exceed F3's bound,
  ESCALATE to human (Global stop). Do not silently ship blown-up layouts.
- **Log (write the pre-committed threshold here BEFORE measuring):**

### CHECKPOINT C (after M3)
- All M3 steps `[x]`; toolchain green; commit "feat: constructive engine — radius minimization +
  F2 compactness metric".
- Verifier: **`results-verifier`** on the F2 numbers (verdict SOUND) — confirm the reported inflation
  factors / bbox ratios are computed from the actual laid-out coords, not assumed.

### M4 — Full hard-set gate run (the build that updates the chart)
Goal: the headline number vs production 393/450 (87.3%) / 945 overlaps.

#### S12 — Full `--set hard` gate run of the constructive engine   `[ ]`
- **Action:** `python -m benchmarks.hard_gate run --engine constructive --set hard --workers 10`.
  Measurement only. Records `gate_result_constructive.json` + the per-bucket table.
- **Success (PASS):** report prints clean-rate + overlaps by size bucket. TARGET for DONE:
  clean ≥ 428/450 (≥ 95%) AND total overlaps < 300. INTERMEDIATE-OK (still a shippable build if it
  beats production): clean > 393/450 AND overlaps < 945 with 0 silent dirty draws.
- **Failure (FAIL):** clean ≤ 393/450 OR overlaps ≥ 945 OR a bucket regresses badly vs production,
  OR the run does not complete (mass timeouts).
- **On failure:** bucket-triage. If 1200–4000nt tail is where it falls short: is it correctness
  (dirty — back to M2) or perf (timeouts — Risk R2, size the C++ need in M6)? If 300–1200 regressed,
  the constructive layout is less compact than clearance+postpass there — that is EXPECTED and fine
  because integration (M5) uses constructive only where production is dirty; note it and continue.
- **Log:**

#### S13 — Update the status chart + doc   `[ ]`
- **Action:** Per the standing task: append a build row (label `+constructive`, clean%, clean/450,
  overlaps) to the builds series in `docs/status/build_status.py`, rebuild `status.html`, republish
  to the SAME artifact URL, and update `docs/layout_algorithm.md`'s progression table. (Docs only;
  never edits code or checker.)
- **Success (PASS):** `docs/layout_algorithm.md` progression table and the status chart show the new
  build row with the numbers from S12; `git diff --stat` touches only docs.
- **Failure (FAIL):** numbers mismatch S12, or the diff touches non-doc files.
- **On failure:** retry ≤2 → escalate.
- **Log:**

### CHECKPOINT D (after M4)
- Commit "docs: publish +constructive build (hard-set clean X%, Y overlaps)".
- Verifier: **`goal-evaluator`** against DONE target 1 (verdict MET / NOT_MET / GAMED) — confirm the
  clean-rate is real (0 silent overlaps; errors counted as non-clean, not hidden).

### M5 — Integration into the honest pipeline
Goal: deploy behind `layout_guaranteed` — compact fallback + dirty-structure primary.

#### S14 — Replace `SafeFallbackEngine` with the constructive fallback   `[ ]`
- **Action:** In `rna_draw/layout/pipeline._fallback_result`, use `ConstructiveEngine` instead of
  `SafeFallbackEngine` when it can lay the structure out clean; keep `SafeFallbackEngine` as the
  final backstop ONLY if the constructive engine raises `EngineError` (pseudoknots, or an
  un-inflatable residual). Preserve `flagged=True` semantics for the fallback path. Keep
  `SafeFallbackEngine` in the tree (still the guaranteed-terminating last resort).
- **Success (PASS):** `pytest tests/test_layout_pipeline.py -q` green; a structure that previously hit
  the circle fallback now returns constructive coords with `check_overlaps(...).passed` and
  `flagged` set honestly; the never-silent-overlap invariant test still passes. Fallback layout of a
  ~1465nt structure is faster than the old circle (record wall-clock; the circle was ~11s).
- **Failure (FAIL):** any pipeline test regresses, a fallback returns a checker-dirty layout unflagged,
  or the constructive fallback is slower than the circle on the 1465nt case.
- **On failure:** retry ≤2 → revert to `SafeFallbackEngine` (keep the honest contract) and note the
  gap; escalate.
- **Log:**

#### S15 — Constructive as primary on production-dirty structures   `[ ]`
- **Action:** In `layout_guaranteed`/`_try_primary` (or a thin composition), when the production
  engine's result fails `_largest_clean_node_r`, try `ConstructiveEngine` before falling back —
  keeping the first checker-clean result. Do NOT change behavior for structures production already
  handles clean (avoid the M4-noted compactness regression on 300–1200nt).
- **Success (PASS):** `pytest tests/test_layout_pipeline.py tests/test_production_engine.py -q` green;
  a curated deep-tail structure that production leaves dirty is now returned clean + unflagged by
  `layout_guaranteed`; a structure production handles clean is byte-unchanged (regression-guarded).
- **Failure (FAIL):** production-clean structures change, or a dirty one is not rescued, or tests red.
- **On failure:** retry ≤2 → gate the constructive-primary path behind a smaller trigger (only when
  production is dirty) → escalate.
- **Log:**

#### S16 — Re-run the full gate through the integrated pipeline   `[ ]`
- **Action:** Re-run `--set hard` measuring the INTEGRATED path (production→constructive→flag) if the
  gate can target it (add a `"pipeline"`/composite engine name to `build_engine` if needed, or
  measure `layout_guaranteed` directly). Confirm the deployed product's real clean-rate.
- **Success (PASS):** integrated clean-rate ≥ the M4 constructive number on the tail AND ≥ production
  on the rest; 0 silent overlaps across all 450; toolchain green.
- **Failure (FAIL):** integrated clean-rate below max(production, constructive) per bucket, or a
  silent overlap appears.
- **On failure:** retry ≤2 → escalate (integration must not lose ground either engine held alone).
- **Log:**

### CHECKPOINT E (after M5) — final acceptance
- All DONE criteria (1)(2)(3) hold. Commit "feat: integrate constructive engine as compact fallback +
  deep-tail primary (honest contract intact)".
- Verifiers: **`completeness-verifier`** (COMPLETE — no stubs, SafeFallback still the terminating
  backstop) AND **`test-adversary`** (ROBUST — pseudoknots, empty loops `()`, all-unpaired, single
  nt, giant rRNA all route to clean-or-flagged, never silent).

### M6 — C++/pybind11 port path (NOTE ONLY, gated on M4/S12 timeouts)
- **Action:** If and only if S9/S12 showed the Python engine TIMES OUT on the largest structures
  (Risk R2), write a short decision note (append to this runbook's Run log, not code) scoping a
  pybind11 port of the hot path (recursive envelope + packing), reusing the existing
  `src/vienna_layout/` CMake + scikit-build-core toolchain. Python stays the correctness reference
  (differential-test C++ vs Python on the synthetics + worst_set). Do NOT start the port without
  explicit human go-ahead — it is a separate multi-week task.
- **Success (PASS):** a written note with the measured timeout count + which size bucket needs C++.
- **Failure (FAIL):** n/a (note only).
- **Log:**

## Checkpoints (summary)
- A (post-M1): single-loop packing clean-by-construction — `test-adversary` ROBUST.
- B (post-M2): full-tree composition clean on worst_set — `completeness-verifier` COMPLETE.
- C (post-M3): compactness + F2 within pre-committed thresholds — `results-verifier` SOUND.
- D (post-M4): full hard-set gate ≥ target, chart updated — `goal-evaluator` MET.
- E (post-M5): integrated honest pipeline, all DONE criteria — `completeness-verifier` + `test-adversary`.

## Biggest research risks (decision points, NOT silent assumptions)
- **R1 — Compactness on giant multiloops.** Angular packing + monotone inflation may blow up
  `r_loop` on dense rRNA multiloops (huge F2 inflation factor). Decision at S11: improve the packer,
  else FLAG low-compactness (honest, per F3); if the flagged fraction exceeds F3's bound → ESCALATE.
- **R2 — Python speed at 4000nt.** The recursive build + repeated checker verification may exceed the
  30s per-structure hard-kill on the largest tail. Decision at S9/S12: quantify timeouts; if they
  block the ≥95% target, that scopes the M6 C++ port (gated on human go-ahead). Python-first for
  correctness regardless.
- **R3 — Envelope disjointness soundness.** The wedge/RHO metric could be too loose (residual overlaps
  slip through — caught by the belt-and-suspenders checker in S8, re-inflate or flag) or too tight
  (needless sprawl → feeds R1). S5's containment invariant is the gate; if it can't hold, STOP.
- **R4 — Exterior loop.** The one open-boundary loop (tails + multiple top-level branches) is a
  distinct code path (S7); a known sharp edge, isolated as its own step with its own tests.
- **R5 — Genuinely un-layoutable tail.** A real fraction of the worst rRNAs may have NO overlap-free
  conventional straight-helix layout at a bounded canvas. If so, ≥95% clean is impossible for ANY
  method; the honest deliverable is overlap-free + flagged, and F3 governs escalation (Global stop).

## Global stop conditions
Halt and ask the human if: any step would write to / delete / overwrite a Protected resource
(the frozen checker, the frozen benchmark sets, the corpus, `parameters.py`); the F3 escalation
bound is crossed (flagged low-compactness fraction too high — DONE target 1 unreachable honestly);
the engine ever returns a checker-dirty layout without raising `EngineError` (never-silent-overlap
contract broken); the same step fails > 2 times; or a precondition silently breaks (extension ABI
drift, benchmark set changed).

## Rollback / recovery
- Each milestone commits separately, so `git reset --hard <last-good-commit>` returns to the previous
  green build. The constructive subpackage is additive (`rna_draw/layout/constructive/`), so removing
  it + reverting the `build_engine`/`resolve_engine`/`_fallback_result` wiring fully restores the
  current production behavior (`SafeFallbackEngine` fallback).
- Measurement steps (S9, S12, S16) write only `gate_result_constructive.json` (a new path) — no
  rollback needed; delete the file to re-measure.
- If integration (M5) regresses the pipeline, revert `_fallback_result` and `_try_primary` to their
  current form (constructive stays available via `-engine constructive` but off the default path).

## Run log (append-only)
- 2026-07-11 — Runbook authored from `m5-algorithm-strategy.md` §M5.3 + repo research (structure_tree,
  overlap/geometry frozen checker, pipeline honest contract, production baseline 393/450 = 87.3% /
  945 overlaps, worst_set = 40 structs [36 @1200-4000nt]). No code written. Awaiting execution.
