# Pseudoknot Phase 2b — PROXIMITY BIAS

## Goal
Before crossing placement, mirror (reflect) whole nested subtrees about their
attachment pivots to bring crossing partners near each other, so short in-plane
PK-B connectors fire far more often and PK-A lines (when still needed) are short
— never introducing a silent overlap in the nested layout.

## Context (what exists, file:line-anchored)
- Orchestrator `layout_pseudoknot` — `rna_draw/layout/pseudoknot/engine.py:23`.
  Pipeline: parse+group → `max_nested_subset` (extraction.py:48) → `nested_secstruct`
  → `_layout_nested` (engine.py:60, reuses `layout_guaranteed`) → `place_crossings`
  (placement.py:92) → `_assemble` (engine.py:117).
- The **DOF insertion point** is between `_layout_nested` (engine.py:50) and
  `place_crossings` (engine.py:53). `nested_result.x/.y` are the nested layout's
  coordinates; `gate_params` (engine.py:51) is the exact radius the checker/renderer
  use; `base_pair_map` (engine.py:52) is the nested `()`-only pair_map; `crossing`
  (engine.py:46) is the list of crossing `Stem`s.
- Crossing pairs to bring together: `[p for stem in crossing for p in stem.pairs()]`
  (parsing.py:32 `Stem.pairs`). Their endpoints `a,b` are UNPAIRED in the nested subset
  (dropped by extraction), so each is a bare nucleotide index somewhere in the tree.
- PK-B accept path — placement.py:143 `_try_in_plane`: rejects if `stem.length >
  MAX_PK_B_LENGTH` (placement.py:35, =6), else adds the stem's pairs to `pair_map`
  and accepts iff `check_overlaps` still passes (placement.py:148). PK-A fallback
  `_route_stem` (placement.py:160) bows/rings a polyline. The frozen `check_overlaps`
  (rna_draw/overlap.py) is the arbiter and MUST NOT be modified.
- Reusable topology + geometry (do NOT modify these files, only import):
  - `build_structure_tree(pair_map)` — structure_tree.py:156. Engine-independent:
    builds the loop/branch tree of the NESTED subset straight from `base_pair_map`,
    regardless of which engine produced the coordinates.
  - `Branch(closing_pair,start,end)` — structure_tree.py:27. `start==closing_pair[0]`,
    `end==closing_pair[1]`; the branch OWNS the contiguous index range `[start,end]`
    (structure_tree.py:13, guaranteed contiguous because the nested subset is
    pseudoknot-free), so a whole-subtree isometry on that slice never splits a stem.
  - `lca_loop_and_branches(tree, a, b)` — structure_tree.py:258. Returns
    `(lca_loop, branch_a, branch_b)`: the two child branches the crossing endpoints
    descend into (either may be `None` if that endpoint is a bare LCA-loop member).
  - `enclosing_pairs[k]` — structure_tree.py:82, the outermost-first pair stack for
    index `k` (used to enumerate reflectable ancestors of a crossing endpoint).
  - Vector helpers: `rotate90_ccw` (geometry_helpers.py:34). Compaction's private
    `_axis_dir_from_rung` (compaction.py:268) shows how to recover a stem's axis from
    its placed rung — REPLICATE the direction-only version locally (do not import a
    private symbol, and reflection needs no PAIR_SPACE, only the unit direction).

## Design
New module `rna_draw/layout/pseudoknot/proximity.py` (~180 lines, well under 300).
It is a pure pre-placement coordinate transform: input `(x,y)` + `base_pair_map` +
crossing stems + `gate_params`; output possibly-improved `(x,y)`. It never touches
`overlap.py`/`geometry.py` and uses the frozen `check_overlaps` as the sole arbiter.

Public:
- `bias_crossing_proximity(x, y, base_pair_map, crossing_stems, params) ->
  tuple[list[float], list[float]]` — the greedy driver.

Private:
- `crossing_endpoint_distance(x, y, crossing_stems) -> float` — the OBJECTIVE:
  `sum(hypot(x[a]-x[b], y[a]-y[b]) for stem in crossing_stems for (a,b) in stem.pairs())`.
- `_branch_frame(x, y, branch) -> tuple[Point, Point] | None` — the reflection frame:
  `pivot = (x[branch.start], y[branch.start])`; `d = (x[end]-x[start], y[end]-y[start])`;
  if `|d|==0` return `None` (degenerate, skip); `perp_unit = d/|d|`;
  `axis_dir = (perp_unit[1], -perp_unit[0])` (the stem's outward axis, base→tip).
- `_reflect_range(x, y, lo, hi, pivot, axis_dir) -> None` — in-place isometry on the
  slice `[lo,hi]`: for each k, split `rel = point-pivot` into along/perp components w.r.t.
  `axis_dir`; keep the along component, NEGATE the perpendicular one (reflection across
  the line through `pivot` along `axis_dir`). Mutates a working COPY only.
- `_candidate_branches(tree, crossing_stems) -> list[Branch]` — the MOVE SET (below).
- `_best_improving_flip(x, y, candidates, base_pair_map, params, base_obj) ->
  tuple[list[float], list[float], float] | None` — evaluate flipping each candidate on
  a fresh copy, keep the one with the largest objective decrease that ALSO passes the
  frozen checker; return `(new_x, new_y, new_obj)` or `None` if none improves+clean.

## The move set + why it can never silently overlap the nested layout
Move = reflect a branch's whole subtree slice `[start,end]` across the line through its
attachment pivot `p=(x[start],y[start])` along `axis_dir` (`_branch_frame`).

**Disk-preservation certificate (why it is provably clean, argued — not relied on for
safety):**
1. A reflection is an isometry, so every pairwise distance INSIDE `[start,end]` is
   preserved → a subtree that is checker-clean internally stays checker-clean internally
   (the frozen checker's disk/capsule predicates depend only on distances).
2. The pivot `p` lies ON the reflection line, so `p` is FIXED. Therefore the INCOMING
   backbone bond `(start-1 → start)` is unchanged (both endpoints fixed).
3. The subtree is contained in a disk `D` centered at `p`; a reflection through a line
   passing through `p` maps `D` onto itself, so the subtree stays inside the SAME disk.
   Whatever the subtree was disjoint from before (siblings, ancestors), it stays disjoint
   from after — sibling-disjointness is preserved.
4. The ONLY geometry that genuinely changes relative to the rest of the structure is the
   single DEPARTING backbone bond `(end → end+1)` (index `end` moves; `end+1` is outside
   the slice, fixed). That one new capsule must be re-checked.

Safety is NOT staked on the certificate being airtight: every accepted configuration is
verified by the frozen `check_overlaps(trial_x, trial_y, base_pair_map, params)` over the
WHOLE nested layout. A candidate is accepted ONLY if that check still passes (so the
nested layout is never worse than clean) AND the objective strictly decreases. The
certificate is the efficiency/soundness argument for why most flips pass the check.

**Candidate branches (`_candidate_branches`).** Only a branch containing exactly ONE of a
crossing pair's endpoints can change that pair's distance (reflecting a branch containing
BOTH is an internal isometry → distance unchanged). So for each crossing pair `(a,b)`:
call `lca_loop_and_branches(tree, a, b)` (structure_tree.py:258) and collect the non-`None`
`branch_a` and `branch_b` (the two LCA-level branches that separate the partners — the
highest-leverage DOFs, one per side). Deduplicate across all crossing pairs by
`closing_pair`. Median crossing number is 3 → candidate set is tiny (≈2–8 branches).
(Extension, deferred: also add deeper branches on each endpoint's `enclosing_pairs` stack
below the LCA for finer moves; not needed for the first cut and enlarges the search.)

## The search (greedy hill-climb, frozen-checker-gated)
`bias_crossing_proximity`:
1. Guard: if `check_overlaps(x, y, base_pair_map, params)` does NOT pass on entry (the
   nested layout is a fallback/dirty tier), return `(x, y)` unchanged — never bias a layout
   that isn't already clean (keeps the never-worse contract trivially and skips wasted work).
2. `tree = build_structure_tree(base_pair_map)`; `candidates = _candidate_branches(...)`.
   If no candidates, return input unchanged.
3. `obj = crossing_endpoint_distance(x, y, crossing_stems)`.
4. Loop (cap `2*len(candidates)` iterations as a termination backstop):
   `best = _best_improving_flip(x, y, candidates, base_pair_map, params, obj)`.
   If `best is None`, break. Else adopt `best`'s coords + objective and continue.
5. Return the final `(x, y)`.

`_best_improving_flip` recomputes each candidate's `_branch_frame` FRESH from the current
coordinates every evaluation (an earlier accepted flip of an ancestor moves a descendant's
own frame — always reflect about the CURRENT attachment geometry; cf. compaction.py:139's
"recomputed fresh … would go stale" note). Termination is guaranteed: every accepted move
strictly decreases a non-negative objective; the iteration cap is a belt-and-suspenders
backstop against float ties.

Nested-vs-crossing interaction handled by the GLOBAL objective: a flip that helps one
crossing pair but hurts another is only accepted if the TOTAL summed distance drops.

## Integration (engine.py)
In `layout_pseudoknot` (engine.py:44-57), after `base_pair_map` (engine.py:52), insert:
```
if nested_result.report.passed and not nested_result.flagged:
    bx, by = bias_crossing_proximity(
        nested_result.x, nested_result.y, base_pair_map, crossing, gate_params)
else:
    bx, by = nested_result.x, nested_result.y
placement = place_crossings(bx, by, base_pair_map, crossing, gate_params)
return _assemble(nested_result, bx, by, base_pair_map, placement, gate_params)
```
Change `_assemble` (engine.py:117) to accept explicit `x, y` params and use them for the
final `check_overlaps` (engine.py:142) and the `LayoutResult` `x=`, `y=` fields (engine.py:146)
instead of reading `nested_result.x/.y`. `node_r` is unchanged by reflection, so
`gate_params` (engine.py:51) stays correct.

## MAX_PK_B_LENGTH retune (placement.py:35) — measure-then-decide, reversible
With partners now near, the pure length cap becomes the main thing still forcing short-but-
distant crossings into PK-A. Do NOT change it blind. Step: run the gate before/after the
bias with `MAX_PK_B_LENGTH` unchanged (6) to isolate the proximity gain, then re-run with a
modest raise (6 → 10, the corpus crossing-stem max) and keep the raise ONLY if PK-B% rises
with silent-overlaps still 0. Optional cleaner variant (note, don't build unless the length
cap is shown to be the bottleneck): replace the length gate with a distance gate — accept
PK-B when the endpoint distance is within a small multiple of `params.node_r` — since the
real intent (placement.py:29-34) is "don't slash a long chord across the figure", which
proximity makes distance-measurable. Safety unchanged either way: `check_overlaps`
(placement.py:148) still gates every PK-B.

## Files
| File | Action | Lines Est. | What |
|------|--------|-----------|------|
| rna_draw/layout/pseudoknot/proximity.py | create | ~180 | objective, reflection, candidate set, greedy driver |
| rna_draw/layout/pseudoknot/engine.py | edit | ~+8 / sig change | insert bias step; `_assemble` takes explicit x,y |
| rna_draw/layout/pseudoknot/placement.py | edit (maybe) | ~1 const | possible MAX_PK_B_LENGTH retune, measurement-gated |
| tests/test_pseudoknot_proximity.py | create | ~140 | unit + integration tests |

## Steps
1. [ ] Create `proximity.py` with `crossing_endpoint_distance`, `_branch_frame`,
   `_reflect_range` (no search yet).
   - Test (`tests/test_pseudoknot_proximity.py`): `_reflect_range` is an isometry
     (all pairwise distances within `[lo,hi]` preserved to 1e-9); pivot index stays
     fixed; reflecting twice is identity.
   - Verify: ruff complexity ≤10, mypy clean, functions ≤30 lines.
2. [ ] Add `_candidate_branches` + `_best_improving_flip` + `bias_crossing_proximity`.
   - Test: on a hand-built 2-branch clean layout where reflecting one branch brings a
     synthetic crossing pair closer, `bias_crossing_proximity` returns coords with a
     STRICTLY smaller `crossing_endpoint_distance` and a still-passing `check_overlaps`.
   - Test: entry guard — a deliberately dirty `(x,y)` is returned UNCHANGED.
   - Test: objective is monotone non-increasing across the returned result (never worse).
   - Verify: coverage of `proximity.py` ≥90%.
3. [ ] Wire into `engine.py` (`_assemble` signature change + bias insertion).
   - Test: existing `tests/test_pseudoknot_engine.py` (KISSING_LOOP line 23, H_TYPE line 18,
     NESTED_INSIDE_PK line 28, TWO_CROSSINGS line 33) all still pass, esp. every
     `test_never_silent_overlap`.
   - Test: on KISSING_LOOP and H_TYPE, the biased result's crossing-endpoint distance is
     `<=` the v1 (bias-disabled) distance, and `len(result.crossing_pairs)` (PK-B count)
     is `>=` v1's.
   - Verify: full `pytest tests/test_pseudoknot_*.py` green; coverage ≥90%.
4. [ ] Measure + optional MAX_PK_B_LENGTH retune.
   - Run `python -m benchmarks.pseudoknot_gate run --workers 10` (gate already reports
     PK-B/PK-A/unplaced %, clean%, silent-overlaps, mean_crossing_endpoint_distance —
     pseudoknot_gate.py:191-215,129). Record before/after.
   - If PK-B still capped by length, retry with `MAX_PK_B_LENGTH` raised; keep only if
     PK-B% up and silent-overlaps stay 0.
5. [ ] Re-render the two demos (`scratchpad/renders/pk_kissingloop_demo.png`,
   `pk_htype_demo.png`) with the same script v1 used, to show short in-plane connectors
   replacing the big bowing arcs. (User prefers visual confirmation before deciding.)

## Verification targets (gate)
- SILENT OVERLAPS: 0 (hard gate, unchanged — `check_overlaps` still arbiter).
- PK-B connector %: up MEANINGFULLY from 0% (aim ≳30%).
- unplaced %: down from 63% (aim <40%).
- clean(flagged=False)%: up from 0% (aim >20%).
- mean_crossing_endpoint_distance: strictly lower corpus-wide.

## Risks
- **Reflection conflict** (a flip helps one crossing pair, hurts another): handled — the
  GLOBAL summed objective + frozen-check gate means a move is accepted only if net-better
  and still clean.
- **Non-constructive nested layout** (legacy/puzzler/fallback coords): the disk-disjoint
  structure may be weaker, so more flips get rejected by the frozen check → smaller gains,
  but never a silent overlap (frozen check is the arbiter, not the certificate).
- **Certificate soundness**: even if the disk/pivot reasoning were imperfect, safety is
  independent — every accepted config is re-verified by the whole-layout frozen
  `check_overlaps`; a bad flip is simply rejected.
- **Reflection changes chirality** (mirror-image subtree): acceptable for 2D RNA depiction;
  no correctness impact.
- **Style limits**: greedy driver + best-improving-flip are the functions most likely to
  push 30 lines — split into `bias_crossing_proximity` (driver) and `_best_improving_flip`
  (per-candidate evaluation) as specified so each stays ≤30 lines and complexity ≤10.

## STOP criterion
If, after Step 4, PK-B% stays near 0 AND clean% doesn't improve, DO NOT force it: document
the negative result and keep v1's honest line-routing as the floor (bias becomes a safe
no-op layer — it never regresses, since it only accepts checker-clean, objective-improving
moves). Proximity bias is an additive improvement, never a dependency of correctness.
