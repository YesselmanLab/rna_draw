# M5 — Layout algorithm strategy (vetted)

Status: **APPROVED** by adversarial review (2 rounds: REVISE → APPROVED; final scores 3/4/3/4).
Vetted via /plan-deep: 4 independent strategists → synthesis → 2 skeptic rounds. This is a strategy to
decide on, NOT yet an execution plan; re-plan each milestone (planner → critic → coder → reviewer) when picked up.

## Goal (one line)
A fast C++/pybind11 layout engine that lays out **>99% of non-pseudoknotted RNAs (to ~4000 nt) overlap-free
in the conventional straight-helix / circular-loop style**, residual auto-flagged + given a guaranteed-clean
(maybe-less-compact) conventional fallback, behind rna_draw's existing LayoutEngine + M2 checker.

## What winning looks like (rubric)
HARD CONSTRAINTS: helices STRAIGHT (rigid ladders), loops round; overlap removal ONLY via rigid transforms
(rotate/translate/space/inflate) — no bending/force-directed. Fast in-process C++/pybind11; ~500nt low-ms,
4000nt tractable, 80K non-pk corpus in minutes. Behind the LayoutEngine seam; M2 overlap checker is arbiter;
residual flagged + safe fallback. Non-pseudoknotted scope. Open-source; may use libRNA.a / RNApuzzler source.
SUCCESS CRITERIA:
1. Clean rate >=99% of 80,113 non-pk bpRNA overlap-free-in-conventional-look (vs 90.2% today); gains in the
   large-rRNA regime (300-4000nt, today 8-46%). Every residual flagged (0 silent overlaps).
2. Speed: in-process C++; <=500nt <= a few ms; 4000nt < ~1-2s; full non-pk corpus < ~10 min.
3. Aesthetic: helices straight, loops circular; matches RNApuzzler/naview on clean cases.
4. Integration: behind the LayoutEngine seam, checker-gated, back-compat, benchmarked on the 102K corpus.

## Core bets
1. **Measurement-first.** The biggest risk is not knowing the true achievable ceiling. Bind all in-process
   engines, FREEZE the checker, define an aesthetic metric, and measure the real gap BEFORE building anything.
2. **Portfolio before novelty.** puzzler + naview + turtle are all in-process and fail on DIFFERENT structures;
   a per-structure "try each, keep first clean+conventional" cascade is cheap and may close most of the gap.
   (This is the user's "different potential algorithms.")
3. **Constructive fallback for the tail.** Where the portfolio fails, a bottom-up envelope tree-DP produces an
   overlap-free straight-helix/round-loop layout BY CONSTRUCTION (no global iterative solver). It guarantees
   overlap-free; its compactness is MEASURED and BOUNDED, not claimed conventional. It only appears where the
   portfolio already fails — a net improvement over today's circle fallback.

## Frozen definitions (do these FIRST, they anchor everything)
- **F1 — Freeze the checker's RATIO model** (fixes skeptic H5). Lock node_r : backbone-spacing : capsule
  half-width as a fixed ratio (version-locked constant), NOT tuned to maximize clean-rate. Do NOT claim it is
  "derived from the render" (points vs data-units has no exact conversion — the checker docstring says so).
  It is the immovable ruler. The pipeline may still render at whatever radius passes (the existing adaptive
  node_r shrink to 0.8x floor is fine — it shrinks the whole locked ratio, it does not loosen the ruler).
  Only RNApuzzler's INTERNAL spacing constants may be tuned to satisfy this frozen checker.
- **F2 — Aesthetic metric, TOPOLOGY-anchored** (fixes skeptic H1+H2). "Conventional" = a pre-committed score:
  (i) max & mean per-loop inflation factor = loop_radius / minimal-radius-for-its-nucleotide-count (topology-
  derived, the PRIMARY anchor); (ii) backbone edge-length coefficient-of-variation; (iii) empty-area fraction;
  (iv) bounding-box area vs naview only as a SANITY CROSS-CHECK, never the primary anchor (naview is unstable/
  sprawling exactly in the large-rRNA regime). Pre-commit thresholds per size bucket before measuring.
- **F3 — Residual-fraction escalation threshold** (fixes skeptic H2). Pre-commit: if the fraction of non-pk
  structures needing the low-compactness flagged fallback exceeds a set bound (e.g. >2% overall OR >20% of any
  size bucket), STOP and renegotiate scope with the user rather than silently letting "conventional-look rate"
  erode below 99%. "Overlap-free + flagged" is only an acceptable substitute for "conventional" while the
  residual stays ~0.1% (the user's stated bar).

## Milestones
### M5.1 — In-process binds + freeze + measure the true gap (~1-2 wk). THE decisive milestone.
- pybind11 shim linking libRNA.a; expose puzzler (`vrna_plot_coords_puzzler`), naview
  (`naview_xy_coordinates`), turtle coords in-process behind the PuzzlerEngine-style seam. Handle malloc'd
  `float**` ownership; pin to micromamba headers + version-assert the option-struct ABI.
- Apply F1 (freeze checker ratio), F2 (aesthetic metric), F3 (escalation threshold).
- Benchmark all three engines AND the portfolio union on the full 80K non-pk corpus, AND run the FEASIBILITY
  GATE on a stratified ~200-structure hard sample (600-4000nt): measure overlap-clean AND the F2 aesthetic
  metric with numeric thresholds.
- Decision point: the true clean+conventional rate per engine per size bucket, the portfolio union rate, and
  the residual gap the portfolio can't close. THIS scopes M5.3 (possibly small, possibly unnecessary).
- Leading indicator: coord-parity vs subprocess + native speed; portfolio union rate vs 90.2%.
- Contingency: if libRNA won't link under pybind11, vendor the RNApuzzler .c translation units (source
  upstream) into our own build.

### M5.2 — Portfolio cascade + cheap recovery (~2-3 wk).
- Productionize per-structure cascade: puzzler -> naview -> turtle -> puzzler-option-sweep (its own resolver
  knobs: allowFlipping/optimize/maximumNumberOfConfigChangesAllowed), keep first output passing frozen checker
  AND F2 metric. Add the adaptive-radius shrink (exists) and a monotone rigid branch-nudge (rotate/translate/
  inflate a whole subtree about its parent loop; accept ONLY if witness count strictly drops, else revert →
  never worse). Re-measure with frozen checker + F2.
- Decision point: clean+conventional lift from 90.2%.

### M5.3 — Constructive envelope engine (~2-4 MONTHS, scoped by M5.1's residual). The long pole.
- Bottom-up tree-DP on the loop/stem tree. Per subtree: a WEDGE/cone envelope in the frozen-checker metric
  (Minkowski-inflated footprint). Per loop: children exit in fixed backbone order, each subtending an angular
  interval; EXACT 1-D circular interval packing (reserve the parent sector); if they don't fit, monotone loop-
  radius inflation. ROTATE each child so its long axis points radially outward before packing (local per-child
  choice, still rigid, NOT a global resolver — sibling collisions absorbed by monotone radius growth). Then a
  downward per-loop radius-MINIMIZATION binary search to the smallest clean radius (compactness lever).
  Compose up the tree: disjoint child envelopes + containment => disjoint subtrees by induction =>
  OVERLAP-FREE by construction. NO exact predicates needed — the independent M2 checker verifies every output;
  use floating-point + epsilon margin and re-inflate (or flag) if the checker catches a residual.
- TEMPLATES / reusable chunks (user's idea): memoize the CONTEXT-INDEPENDENT unstressed subtree envelope
  (re-inflate per context), and cache canonical layouts of common motifs (helices, tetraloops, small internal
  loops) for speed + consistency.
- Deployment: portfolio is PRIMARY; constructive is (i) the guaranteed-clean CONVENTIONAL-STYLE fallback
  REPLACING the circle, and (ii) primary only on large structures where the portfolio fails. Measured against
  F2; if compactness exceeds bounds on the worst rRNAs, those are FLAGGED low-compactness (honest, per F3).
- Decision point: overall clean+conventional >=99% (or F3 escalation triggered).

### M5.4 — Integrate, characterize the fallback perf, benchmark (~1-2 wk).
- Wire the cascade behind LayoutEngine: portfolio -> recovery -> constructive -> flag. Replace the circle
  fallback with the constructive layout.
- PROFILE the observed fallback slowness (48s measured on a 1434nt pseudoknotted structure): pin down whether
  it is check_overlaps degrading on many long crossing pair-capsules (spatial hash defeated) vs a fallback.py
  loop; fix accordingly. (Note: skeptic could not find an obvious O(n^2) loop in current fallback.py, so this
  needs profiling, not an assumed cause.)
- Re-run the full 80,113 non-pk corpus; report clean-rate AND F2 aesthetic metric BY SIZE BUCKET; 0 silent
  overlaps.

## Effort
~4-6 months total, front-loaded: speed + true-gap measurement in the first ~2 weeks (M5.1), portfolio in
~2-3 wk (M5.2); the constructive engine (M5.3) is the long pole and is SCOPED BY M5.1 — possibly small or
unnecessary if the portfolio + frozen-checker recalibration already close most of the gap.

## Alternatives considered (kept)
- **B — from-scratch global rigid solver (LCA best-first over rigid moves):** rejected as primary (months,
  unproven convergence). Its exact angular-packing math is grafted into M5.3; kept as a rescue if constructive
  composition needs a global touch-up.
- **A — rigid branch-nudge as the ONLY new machinery:** kept as M5.2 recovery; not relied on for the rRNA tail
  (its own author flagged it caps there).
- **C — harden-puzzler-only (bind + calibrate + rigid post-pass):** grafted (staging + calibrate-engine-not-
  checker); rejected as the SOLE plan (plateaus <99% on rRNAs per its own honesty).
- **Force-directed / spring relaxation:** ruled out by the straight-helix hard constraint.

## Open risks (acknowledged, gated by M5.1 measurement)
- Portfolio union gain assumes puzzler/naview/turtle fail on DIFFERENT structures — plausible but unproven;
  if failures correlate on giant multiloops, M5.3 becomes mandatory and full-size (measured in M5.1).
- A real fraction of the worst rRNAs may be genuinely un-layoutable overlap-free at conventional canvas with
  straight helices; if so, ">=99% conventional" is impossible for ANY method and the honest deliverable is
  ">=99% overlap-free + flagged low-compactness" (F3 governs escalation).
- Constructive engine effort (robust geometry + memoization + integration) is the schedule long pole.
