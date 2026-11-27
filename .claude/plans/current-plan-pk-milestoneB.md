# Milestone B: Tiered Pseudoknot Co-Location on the Owned Native Engine

Branch: `cpp-layout-core`. Repo root: `/Users/jyesselman2/local/code/python/developing/rna_draw`.
Style: `~/.claude/standards/python-style.md` (<=30-line funcs, <=3 indent, complexity <=10, full
type hints + docstrings, 200-300-line modules, ruff/mypy clean, pytest >=90% cov). Env: micromamba `py3`.

## Goal
Upgrade the pseudoknot crossing-depiction from "naive straight chord OR routed line" to a TIERED
escalation that TRIES a REAL in-plane helix for SMALL/ROOMY crossings by opening a LOCAL gap in the
intervening loop (checker-gated), falling back to the now-much-shorter routed line otherwise -- never
a silent OR drawn overlap either way.

## Where the current code stands (read these first, file:line-anchored)
- `rna_draw/layout/pseudoknot/engine.py:32` `layout_pseudoknot` = the 4-phase orchestrator:
  parse -> `max_nested_subset` -> `_layout_nested` (now the native compact engine via
  `layout_guaranteed`) -> `_bias_nested_layout` (engine.py:68) -> `place_crossings` -> `_assemble`.
- `rna_draw/layout/pseudoknot/proximity.py` = Phase 2b biaser. Its move set is LCA-level WHOLE-BRANCH
  REFLECTION and is a **measured no-op on the real corpus** (docstring proximity.py:21-39: 0/200
  flips accepted because a branch's rung axis is aligned with its exterior neighbor, so reflecting
  collides by construction). This module is where Milestone B's LOCAL gap-opening replaces the dead
  reflection move set. `bias_crossing_proximity` (proximity.py:225) keeps its signature (engine.py:93
  calls it); only its internal move set changes.
- `rna_draw/layout/pseudoknot/placement.py:145` `_place_one_stem`: `_try_in_plane` (placement.py:154,
  naive straight PK-B chord, gated `stem.length<=MAX_PK_B_LENGTH=6` at placement.py:36 + frozen
  `check_overlaps` + clears committed PK-A lines) ELSE `_route_stem` (placement.py:199, the PK-A
  quality ladder direct/bow/ring/floor in `routing.py` + `floor.py`). This escalation stays; the win
  arrives THROUGH it because the biaser hands it already-clear coords.
- `rna_draw/layout/pseudoknot/engine.py:155` `_assemble` + `_clean_routed_lines` (engine.py:204): the
  final frozen-`check_overlaps` gate + belt-and-suspenders mutual re-validation of every drawn PK-A
  line (drops any that overlap). This is the never-drawn-overlap backstop; **do not weaken it**.
- Native engine: `rna_draw/layout/native.py:84` `NativePuzzlerEngine` -> `_layout_core.plot_coords_
  puzzler_full(structure, allow_flipping, max_config_changes, clearance)` (bindings.cpp entry
  ~`bindings.cpp:248`). C++ loop geometry lives in `src/layout_core/config.cpp:41`
  `approximate_config_arc_radius` / `config.cpp:66` `approximate_config_radius` (loop radius) and
  `src/layout_core/nucleotide_coords.cpp:104` `handle_loop` (places bases on the arc via `arc.angle`).
- Reusable machinery (DO NOT reimplement -- reference/extend):
  - `rna_draw/layout/postpass.py:283` `inflate_loop` + `postpass.py:211` `_spread_unpaired_members` +
    `postpass.py:248` `_translate_branch_for_inflation` = the exact LOCAL loop-opening move (spread a
    loop's unpaired members radially from its centroid + rigid-translate each child branch by its
    attachment displacement). This is the corridor-opening primitive.
  - `rna_draw/layout/structure_tree.py`: `build_structure_tree` (used by proximity.py:258),
    `Loop`/`Branch`, `lca_loop_and_branches`, `StructureTree.enclosing_pairs`. Gives the loop that
    sits between two crossing partners.
  - `rna_draw/overlap.py` `check_overlaps` / `OverlapParams` = the FROZEN arbiter (never edit).

## Prior findings that bound the design (from MEMORY)
- P2 (co-design that PULLS partners together on the weak reduced-coord model): clean-in-plane 0% --
  forcing co-location TANGLES big/buried PKs. Milestone B does NOT pull partners together; it opens
  the INTERVENING LOOP aside on the compact native base, only where roomy -- the lever applied where
  it wins.
- P3 (native/puzzler base): puzzler brings crossing partners ~6x closer (CRW_10181 130->20 units) so
  routed lines are ALREADY much shorter -- BUT a NAIVE straight in-plane helix is still 0/20 placeable
  because it CUTS the intervening nested-loop nucleotides. The missing ingredient is exactly a
  reserved GAP. Nobody has yet measured native-base + LOCAL gap-open -- that is the de-risk spike.

## RECOMMENDED gap-reservation mechanism: PHASED, Python-first (option ii), C++ (option i) DEFERRED
**Build option (ii) -- a Python LOCAL gap-opening biaser -- as Milestone B's shippable increment.**
Reasons:
1. Lowest risk, no C++/parity churn, reuses `postpass.inflate_loop`. The native base is already
   compact (P3), so the only unproven claim is "local corridor-open on the compact base yields a
   clean straight helix" -- provable in a <1-day Python spike (Step 0) BEFORE committing the build.
2. It slots into the EXISTING escalation with almost no change to `placement.py`/`engine.py`: the
   biaser produces clearer coords, and `placement._try_in_plane` (already there) then succeeds for the
   opened pairs -- the "real in-plane helix" falls out of code that already ships.
3. It directly resurrects the dead `proximity.py` move set with a working one -- a net subtraction of
   dead code, not new surface (leanness).

**Defer option (i) -- reserve the corridor DURING the native C++ layout.** Feasibility IS real now
that we own the engine, but it is a multi-week extension and NOT needed unless (ii)'s ceiling is too
low. Concrete scoping if we ever do it (record, do not build now):
- The crossing info is stripped upstream (engine.py lays out only the `()` nested subset), so the C++
  needs a NEW entry point, e.g. `plot_coords_puzzler_pk(structure, corridor_hints)` in
  `src/layout_core/bindings.cpp`, where `corridor_hints` = per-loop reserved angular wedge (which
  loop's closing pair, which unpaired-gap index, minimum reserved angle).
- Hook: grow the target arc gap's angle + loop radius in `config.cpp:approximate_config_radius`
  (config.cpp:66) and place bases with the reserved gap in `nucleotide_coords.cpp:handle_loop`
  (nucleotide_coords.cpp:104); the existing resolver (`src/layout_core/resolve*.cpp`) then keeps
  siblings non-overlapping around the enlarged loop.
- **Parity implication (must gate separately):** this is an EXTENSION beyond vendored RNApuzzler, so it
  will NOT match the oracle. Keep `plot_coords_puzzler_full` untouched (tests/test_native_parity.py
  stays green); gate the new PK path with the frozen `check_overlaps` ONLY, never the oracle.

## Design (option ii)
### New/changed responsibilities
- `proximity.py` (REWRITE the move set, keep public signatures):
  - `is_roomy_crossing(x, y, tree, stem, params) -> bool` -- the "small/roomy enough to try a helix"
    classifier for one crossing stem: TRUE iff (a) partner endpoint distance small (see thresholds),
    (b) partners roughly ANTIPARALLEL (their local backbone directions oppose within a tolerance so a
    straight rung reads as a real helix, not a skew chord), and (c) BURIAL low (few nested nucleotides
    obstruct the chord). FALSE => this pair stays a routed line (the buried tier).
  - `open_crossing_corridor(x, y, tree, base_pair_map, stem, params) -> tuple[list,list] | None` --
    for ONE roomy stem, find the intervening loop (the `Loop` on the enclosing path between the
    partners via `structure_tree`), open a gap with `postpass.inflate_loop`-style spreading over an
    escalating factor ladder, return fresh checker-clean coords whose straight PK-B chord for `stem`
    is now clear, else `None`. Never mutates inputs; every candidate re-verified by whole-layout
    `check_overlaps` (never-worse contract, same as the old biaser).
  - `bias_crossing_proximity(x, y, base_pair_map, crossing_stems, params)` -- KEEP signature
    (engine.py:93). New body: entry-guard clean (as today, proximity.py:256), build the tree once,
    then greedily, per crossing stem, if `is_roomy_crossing` open its corridor and adopt the result
    only if `check_overlaps` still passes AND it does not undo an earlier stem's opened corridor
    (re-evaluate all roomy chords). Buried stems are skipped (left for the routing tier). Returns
    possibly-improved coords, never worse, never unclean.
  - KEEP `crossing_endpoint_distance` (proximity.py:59) -- still the objective/metric.
- `placement.py`: essentially UNCHANGED. `_try_in_plane` now succeeds for opened pairs. Two small
  edits: (1) add an ANTIPARALLEL note to `MAX_PK_B_LENGTH`'s comment (placement.py:29) since the
  biaser, not length alone, now governs helix quality; (2) OPTIONAL (measure first) -- if the gate
  shows opened long stems (>6) reading cleanly, make `MAX_PK_B_LENGTH` a tunable arg rather than
  hard-cap. Do NOT raise it blindly.
- `routing.py`: essentially UNCHANGED (direct chord is already Tier 0, so shorter partners are already
  exploited). OPTIONAL tuning: after the gate confirms shorter distances, trim the largest
  `_BOW_FACTORS` entry (routing.py:51, currently 12.8) IF the gate shows no corpus structure needs it
  anymore (routing.py:44-50 warns it was load-bearing pre-native -- re-measure, do not cut blind).
- `engine.py`: wiring UNCHANGED (`_bias_nested_layout` already calls `bias_crossing_proximity`). The
  new behavior flows through automatically. Verify `_assemble`/`_clean_routed_lines` backstop still
  gates the mutated coords (it does -- it re-checks against final coords).

### Ordering / invariant note (important)
The old locked invariant "crossing nucleotides are NEVER re-placed" (engine.py:5, placement.py:3) is
PRESERVED for the crossing partners themselves -- the corridor move spreads the INTERVENING LOOP's
own unpaired members and rigid-moves child branches, NOT the two partners. Because
`bias_crossing_proximity` runs as Phase 2b (BEFORE `place_crossings`), all coord changes happen while
no PK-A line is committed yet, so a corridor open can never invalidate an already-drawn line. This
keeps the clean single-pass structure; do not move gap-opening into `placement.py`'s per-stem loop
(that would risk invalidating committed lines and force a two-pass rewrite).

## Thresholds (calibrate in the Step-0 spike, then freeze as module constants in proximity.py)
- `ROOMY_MAX_ENDPOINT_DIST` -- max native-base partner distance to attempt a helix. Start ~4 backbone
  steps (`4 * DrawParameters.PRIMARY_SPACE`), refine from the spike's distance histogram.
- `ANTIPARALLEL_TOL_DEG` -- start ~45 deg.
- `BURIAL_MAX_OBSTRUCTIONS` -- max nested-nt disks intersecting the straight-chord corridor. Start
  small (~2-3); this is the small/roomy-vs-buried knob.

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| scratchpad/pk_b_spike.py | create (temp) | ~120 | Step-0 de-risk spike (not committed) |
| rna_draw/layout/pseudoknot/proximity.py | rewrite move set | ~270 (stays <300) | `is_roomy_crossing` + `open_crossing_corridor` + local-gap `bias_crossing_proximity`; drop dead reflection helpers |
| rna_draw/layout/pseudoknot/placement.py | edit (small) | +5 | comment; optional tunable `MAX_PK_B_LENGTH` |
| rna_draw/layout/pseudoknot/routing.py | measure/maybe-trim | +/-3 | optional `_BOW_FACTORS` trim after gate |
| benchmarks/pseudoknot_gate.py | edit | +60 | roomy-vs-buried bucketing + in-plane% per bucket |
| tests/test_pseudoknot_proximity.py | edit | +80 | unit tests for the new move set (see below) |
| tests/test_pseudoknot.py (or existing) | edit | +40 | end-to-end: small H-type gets a PK-B helix; never-silent-overlap held |

## Steps
0. [ ] **DE-RISK SPIKE (do FIRST, gate the whole milestone).** `scratchpad/pk_b_spike.py`: pick 3-5
   small/roomy PKs (a synthetic small H-type e.g. `((([[[)))]]]` scaled up, + 2-3 real roomy corpus
   PKs from `benchmarks/pseudoknot_set.json`, + 1 buried control e.g. CRW_10181/10337 if in the set).
   For each: native nested layout (`layout_guaranteed`), find the intervening loop, apply a
   `postpass.inflate_loop`-style corridor open over a factor ladder, re-test the straight PK-B chord
   via `check_overlaps`. Render before/after (reuse the existing draw path) to eyeball.
   - **Verify / STOP CRITERION:** in-plane placeable fraction on the SMALL/ROOMY subset goes from ~0%
     to a clear majority (say >50%). If it stays ~0% even for small/roomy after local gap-open, **STOP
     the option-(ii) build** -- the honest Milestone B outcome is then "much shorter/cleaner routed
     lines on the native base" (already a real win vs v1's giant arcs); document that, ship the
     metric-only improvement, and re-scope option (i) as the only path to real helices.
1. [ ] Add `is_roomy_crossing` + thresholds to `proximity.py`.
   - Test: `tests/test_pseudoknot_proximity.py` -- roomy synthetic pair classified True; buried/far
     pair False; antiparallel gate rejects a skew pair. Verify: ruff complexity <=10 (split the three
     sub-checks into private predicates if the classifier nears the limit -- likely, FLAG below).
2. [ ] Add `open_crossing_corridor` (reuse `postpass.inflate_loop` mechanics; never-worse, checker-
   gated), returning clean coords or None.
   - Test: on a hand-built roomy layout the returned coords are `check_overlaps`-clean AND the
     straight chord for the stem is clean; on a buried layout returns None; inputs never mutated.
3. [ ] Rewrite `bias_crossing_proximity` body to the greedy local-gap driver (delete the dead
   reflection helpers `_branch_frame`/`_reflect_range`/`_candidate_branches`/`_flip_candidate`/
   `_best_improving_flip`, proximity.py:79-222 -- leanness: obsolete once the move set changes).
   - Test: existing `TestBiasCrossingProximityUnit` reworked; never-worse + clean-preservation held;
     a roomy pk-structure now gets >=1 accepted corridor open (was 0). Verify: module stays <300 lines.
4. [ ] Small `placement.py`/`routing.py` edits (comment; optional tunables) -- MEASURE-GATED only.
   - Test: existing placement/routing tests still green; no regression in unplaced count.
5. [ ] Extend `benchmarks/pseudoknot_gate.py`: add `is_roomy_crossing`-based per-pair bucketing to
   `PkResult` + `_report` (pseudoknot_gate.py:196) -- report in-plane PK-B%, PK-A line count + mean
   length, unplaced%, SILENT-OVERLAP count (must be 0), split ROOMY vs BURIED.
   - Test: run `python -m benchmarks.pseudoknot_gate run --workers 10` (process-pool, per-struct
     hard-kill already there). Verify deltas below.
6. [ ] Before/after render 3 exemplars (small H-type, one roomy corpus PK, one buried) into
   `scratchpad/` to show the tiering visually (per user's "visual before deciding" style).

## Verification / expected deltas (benchmarks/pseudoknot_gate.py, full pk set, 10 workers)
- SILENT OVERLAPS = 0 and DRAWN overlaps = 0 (hard gate, unchanged invariant -- the `_assemble` /
  `_clean_routed_lines` backstop + frozen checker guarantee it).
- In-plane PK-B fraction on the **ROOMY bucket**: UP from ~0% to a clear majority (target >50%; exact
  number set by the Step-0 spike).
- In-plane PK-B fraction on the **BURIED bucket**: expected to stay low (lines are correct there).
- Mean PK-A routed-line length: DOWN (already helped by the native compact base; corridor-opened
  roomy pairs leave the line tier entirely).
- Unplaced pairs: DOWN or unchanged (never up -- the floor tier is untouched).
- Overall `flagged=False` (fully in-plane) structure count: UP.

## Style flags (likely to bump the standard)
- `is_roomy_crossing` folds three sub-checks (distance / antiparallel / burial) -> split into three
  private predicates to stay <=30 lines and complexity <=10.
- `open_crossing_corridor`'s factor-ladder + tree-walk + checker loop -> extract the loop-finding and
  the single-factor attempt into helpers (mirror `postpass._inflate_candidates`).
- `bias_crossing_proximity` greedy driver -> keep the per-stem attempt in a helper so the driver stays
  a short loop (mirror the old proximity.py:264 loop shape).
- Deleting proximity.py:79-222 keeps the module comfortably <300 lines even with the new helpers.

## Risks + STOP
- **Helices may still not place cleanly even on small/roomy PKs** (re-verify vs P2/P3). Mitigated by
  Step 0: cheap spike BEFORE the build; STOP criterion above (ship metric-only line improvement if
  in-plane stays ~0%).
- A corridor open on structure S could, in principle, reduce room for a LATER roomy pair in S. Handled
  by the never-worse greedy driver (re-evaluate all roomy chords; only adopt strictly-clean moves) --
  worst case that pair falls to the routed-line tier, still clean.
- Do NOT touch `overlap.py`/`geometry.py`/`spatial_hash.py` (frozen) or the parity path
  (`plot_coords_puzzler_full` / tests/test_native_parity.py). Option (i) is explicitly out of scope
  for this increment.

## Handoff note
This plan targets the shippable option-(ii) increment. Option (i) (C++ corridor reservation) is scoped
above but intentionally deferred; only pursue it if Step 0 STOPs or the ROOMY in-plane fraction proves
too low to satisfy "there should be that option for sure."
