# PK-A Crossing-Pair Line Routing — Guaranteed Floor + Quality Ladder

## Goal
Make PK-A routing draw EVERY crossing pair as a clean, non-overlapping polyline
(UNPLACED 63.2% -> ~0), preferring short/clean routes, without ever creating a
drawn overlap and without touching the frozen checker.

## Root cause of 63.2% UNPLACED (concrete, file:line)
The "enclosing-circle" floor was never actually guaranteed because the exit leg
from an endpoint to the ring is a SINGLE STRAIGHT radial segment checked over its
FULL length:

- `routing.find_ring_route` (routing.py:101-131) loops ring scales `_RING_SCALES`
  (routing.py:48) and, per scale, calls `_find_exit_angle` for BOTH endpoints
  (routing.py:123-124). If either returns `None`, the scale is skipped
  (routing.py:125-126). If all scales are skipped, tier 2 returns `None`.
- `_find_exit_angle` (routing.py:203-218) builds `_leg_capsule(point, exit_point,...)`
  where `exit_point` sits on the ring at `radius = base_radius*scale`
  (routing.py:121-122, 215). The leg is the FULL straight segment from the deeply
  embedded endpoint all the way out to that ring, checked vs `base_primitives`
  (routing.py:216).
- For a deeply embedded endpoint the blocked-bearing arcs of the surrounding
  primitives sum past 2*pi, so NO straight bearing (24 tried, routing.py:47,190-195)
  clears the full-length leg -> `_find_exit_angle` returns `None` at every scale.
- The scales create a squeeze with no winner: small scale => the ring ARC runs
  through the interior and fails `_accept_if_clean` (routing.py:127-128); large
  scale => the straight exit leg fails. Embedded endpoints satisfy neither.
- Tier 1 `find_midpoint_bow_route` (routing.py:66-98) shares the flaw: both elbow
  segments `_elbow_points` (routing.py:170-183) are straight lines OUT OF the
  endpoints, so bearing fan-out (routing.py:87) cannot help a surrounded endpoint.
- `placement._route_pair` (placement.py:206-236) returns `None` -> `_route_stem`
  marks `any_unplaced` (placement.py:194-203) -> the crossing bond is drawn NOWHERE.

The 36.8% that DO route are the non-embedded endpoints where one straight bearing
happened to clear; those succeed only at large magnitudes -> the "far bow"
ugliness. So both the UNPLACED and the ugly-bow symptoms trace to the same
"straight leg straight out of the endpoint" assumption.

## Fix strategy
Decouple LOCAL ESCAPE from RING RADIUS, add a greedy creep-out escape for
genuinely surrounded endpoints, give each floor line its own concentric ring
radius (provable line-vs-line separation), and reorder tries as a quality ladder
that keeps the FIRST clean route.

## Design

### New module `rna_draw/layout/pseudoknot/floor.py` (~180 lines)
Keeps routing.py under 300 (currently 267; adding here instead of there).
Owns the guaranteed floor + the reusable two-stage/creep escape.

- `escape_to_ring(real_index, point, center, ring_radius, params, base_primitives,
  committed_lines, pair_map) -> list[Point] | None`
  Two-stage exit: (1) SHORT local-escape leg of length `L` in the locally-clearest
  bearing (independent of `ring_radius`); (2) a straight leg from that escape point
  radially out to the ring. Escalate `L` over a small ladder and scan bearings
  finely; each stage checked vs base_primitives AND committed_lines via
  `validate.capsule_is_clean`. Returns `[point, escape_pt, ring_pt]` or `None`.
- `creep_out(real_index, point, center, ring_radius, params, base_primitives,
  committed_lines, pair_map) -> list[Point] | None`
  Fallback for surrounded endpoints: greedy max-clearance walk. At each step take a
  fixed step in the bearing (scanned over N bearings) whose step-leg has the
  greatest clearance to all obstacles AND is clean; repeat until the point is
  outside `ring_radius` (bounded iteration cap, e.g. 64). Emits interior waypoints
  so the whole walk is one clean polyline. This is the near-guarantee: a clean
  packing always leaves a positive-clearance local gap, and walking outward
  monotonically increases distance-to-center, so it terminates outside the hull.
- `find_floor_route(i, j, p_i, p_j, center, ring_radius, params, base_primitives,
  committed_lines, pair_map) -> RoutedLine | None`
  Assemble `escape_to_ring`(i) (fallback `creep_out`) + shorter-arc waypoints on the
  ring (reuse `routing._arc_waypoints`, routing.py:251-264) + reversed
  `escape_to_ring`(j). Validate the whole polyline via `validate.polyline_is_clean`.
  `ring_radius` is passed in PER LINE (see concentric-ring ordering below) so the
  arc segment is disjoint from every prior floor line's arc by construction.

### routing.py changes (quality ladder, keep <300)
- Add `find_direct_route(i, j, p_i, p_j, ...)` (~15 lines): the single straight
  segment `[p_i, p_j]` via `_accept_if_clean` (routing.py:134-147). The nicest route.
- Keep `find_midpoint_bow_route` but CAP magnitudes to small factors only (edit
  `_BOW_FACTORS` routing.py:38 to stop at ~0.4, or pass a `max_factor`): small bows
  hug the near boundary; large bows are the floor's job now. Removing the huge
  factors (1.6..12.8) is what drops mean routed-line length.
- Keep `find_ring_route` as the mid-tier (local sidestep) but have it call
  `floor.escape_to_ring` instead of the single-straight `_find_exit_angle`
  (routing.py:123-124) so its exits are two-stage too. Small `_RING_SCALES`
  entries stay as the "hug nearest boundary" attempt.

### placement.py changes (ladder order + concentric rings)
- `_route_pair` (placement.py:206-236): replace the two-call body with an ordered
  ladder, returning the FIRST clean line:
  1. `routing.find_direct_route`     (short, ideal)
  2. `routing.find_midpoint_bow_route` (small-bow, capped)
  3. `routing.find_ring_route`         (two-stage local sidestep)
  4. `floor.find_floor_route`          (GUARANTEED-ish floor; must succeed)
- Concentric-ring ordering to guarantee arc-vs-arc disjointness: thread a
  monotonically growing `floor_ring_radius` through `_PlacementState` (placement.py:60-89).
  Each time a FLOOR route is used, pass the current radius, then bump it by
  `2*pair_half_width + tol + margin` before the next floor line. Because rings are
  strictly nested and separated by > sum of half-widths, no two floor ARCS can
  overlap regardless of endpoint positions. Initialize base floor radius from
  `routing.enclosing_circle` (placement.py:112, already computed).
- Order stems for floor routing outer-first is unnecessary once radii are
  per-line-nested; the exit legs (inner portion) remain checked vs
  `committed_lines` (already threaded, placement.py:85, 199-201) so an inner leg
  that would cross a prior line is rejected and that pair escalates its own radius.
- Keep the existing commit path: append to `pk_a_lines` + extend `committed_lines`
  with `polyline_capsules` (placement.py:197-201).

### engine.py / draw.py (rendering — mostly already done)
- No API change: floor lines are just more `RoutedLine`s in
  `PlacementResult.pk_a_lines` -> `crossing_lines` (engine.py:199-200), already
  backstopped by `_clean_routed_lines` (engine.py:204-246).
- Verify `draw._figure_bounds` (draw.py:195-211) already includes routed-line
  points in the extents (it does) so the large floor rings/arcs are not clipped;
  the `-15/+15` pad and figsize math (draw.py:228-235) already use `xs/ys` incl.
  lines. PK_LINE_COLOR stays (draw.py:24, 134). Confirm no separate clamp elsewhere.

## Style Notes
- `creep_out` step loop and `escape_to_ring` bearing scan risk >30 lines: extract
  `_best_clear_bearing(...)` and `_step_leg(...)` helpers so each body stays <=30
  lines, <=3 indent, complexity <=10. Full type hints + docstrings on all.
- New module keeps routing.py (267) and placement.py (239) under 300; floor.py
  ~180. If placement.py crosses 300 after threading the radius, move
  `_PlacementState` doc-heavy fields — but it should stay ~260.

## Files
| File | Action | Lines Est. | What |
|------|--------|-----------|------|
| rna_draw/layout/pseudoknot/floor.py | create | ~180 | guaranteed floor + two-stage/creep escape |
| rna_draw/layout/pseudoknot/routing.py | edit | +25/-40 | add find_direct_route; cap bows; ring uses floor.escape_to_ring |
| rna_draw/layout/pseudoknot/placement.py | edit | +25 | ladder order in _route_pair; concentric floor radius in state |
| rna_draw/draw.py | verify | 0 | confirm bounds cover floor arcs (already do) |
| tests/test_pseudoknot_placement.py | edit | +60 | dense-block + colliding-lines cases |
| tests/test_pseudoknot_floor.py | create | ~90 | escape_to_ring / creep_out / find_floor_route units |

## Steps
1. [ ] Create `floor.py` with `escape_to_ring`, `creep_out`, `find_floor_route`,
       reusing `routing._arc_waypoints`, `routing._ring_point`,
       `validate.capsule_is_clean`, `validate.polyline_is_clean`.
   - Test (tests/test_pseudoknot_floor.py): a point boxed in by disks on all sides
     that has NO clean straight exit still gets a clean `creep_out` polyline;
     `find_floor_route` between two such points validates clean via
     `polyline_is_clean`. Verify: ruff complexity <=10 on the step loop.
2. [ ] routing.py: add `find_direct_route`; cap `_BOW_FACTORS`; switch
       `find_ring_route` exits to `floor.escape_to_ring`.
   - Test: `test_direct_route_used_when_clear`; existing routing tests
     (tests/test_pseudoknot_placement.py:118-166) still pass. Verify: mypy clean.
3. [ ] placement.py: ordered ladder in `_route_pair`; thread growing
       `floor_ring_radius` through `_PlacementState`; bump after each floor line.
   - Test: `test_blocked_straight_chord_escalates_to_routed_lines`
     (test_pseudoknot_placement.py:66) now yields `unplaced == []`;
     new `test_dense_pseudoknot_all_pairs_placed` asserts 0 unplaced;
     new `test_two_crossing_lines_routed_disjoint` builds two crossings whose
     naive routes would collide and asserts both committed + `polyline_is_clean`
     mutually. Verify: coverage of floor.py + placement.py >=90%.
4. [ ] Backstop + render sanity: confirm `engine._clean_routed_lines`
       (engine.py:204-246) drops nothing on the corpus (dropped_any stays False)
       and `draw._set_bounds_and_size` covers floor arcs.
   - Test: `test_pseudoknot_engine.py` smoke on a known PK -> `crossing_lines`
     non-empty, `report.passed`, no line point outside figure bounds.
5. [ ] Gate + demos: run `python -m benchmarks.pseudoknot_gate run` and record
       unplaced%, mean PK-A length, silent-overlap count. Add a tiny demo harness
       (reuse `benchmarks.pseudoknot_gate._measure_one` + `RNADraw`) to re-render
       ~6 `pk_route_*.png` showing all bonds visible + shorter lines.

## Expected deltas
- UNPLACED: 63.2% -> ~0% (floor always produces a route; residual only if
  `creep_out` hits its iteration cap on pathological packing — documented).
- Mean routed-line length: DROPS vs v1 — most pairs now take L0/L1 short routes;
  only genuinely-embedded pairs pay the long floor arc (visible >> invisible).
- PK-A%: rises to ~ (100% - PK-B%); PK-B% unchanged (MAX_PK_B_LENGTH untouched,
  placement.py:35).
- Silent overlaps: 0 (unchanged invariant); drawn overlaps: 0 (frozen checker +
  `_clean_routed_lines` backstop + concentric-ring arc separation).

## Invariants preserved
- Frozen checker (geometry.py, overlap.is_excluded/build_primitives) UNMODIFIED;
  floor validates only via `validate.capsule_is_clean`/`polyline_is_clean`
  (validate.py:82-152), same predicates as today.
- `_assemble` backstop (engine.py:155-201) + `_clean_routed_lines` (engine.py:204-246)
  still the last gate; `flagged` semantics unchanged.
- pk-free structures untouched: floor code only runs inside `place_crossings`;
  `draw` bounds reduce to nucleotide-only when `lines == []` (draw.py:218-220).

## Risks + STOP
- Floor arcs can be long on huge structures (large enclosing ring). ACCEPTABLE:
  visible+clean beats invisible (user's explicit fallback). Quality ladder keeps
  these rare (only embedded pairs).
- Many crossings -> many concentric rings inflate the figure. Mitigated by growing
  radius by the minimum separation only; exit legs still checked vs committed_lines.
- `creep_out` is a near-guarantee, not a closed proof for FINITE-WIDTH legs (6
  kissing disks + capsules can, in principle, seal a gap narrower than the stroke).
  STOP: if the gate still shows >0 unplaced after the ladder, do NOT keep widening
  scope — record each residual structure + why (which endpoint had no
  positive-width gap) in the plan's follow-up notes and ship the large drop; a
  provably-exhaustive router (e.g. visibility-graph / navmesh) is a separate task.
