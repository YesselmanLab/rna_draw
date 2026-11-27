# Plan: Compact (arc) exterior layout for wide multi-domain structures

## Goal
Bend the RNApuzzler straight-line exterior loop into a large circular arc so
wide multi-domain structures (currently 7-14:1 horizontal strips) lay out into
a near-square footprint, without touching the frozen overlap checker and
without regressing small structures.

## Background (verified in code)

Final coordinate flow (`src/layout_core/puzzler.cpp::layout_puzzler`):
1. `run_turtle_layout` -> `run_config_tree_pipeline` (build tree + resolver).
2. `determine_nucleotide_coordinates` (`nucleotide_coords.cpp`) writes every
   `coords.x/.y`. Exterior unpaired bases are placed on a straight horizontal
   line at `y = geom::kExteriorY (100.0)` by `set_exterior_coordinates`; each
   top-level domain (stem+subtree) is built with its stem axis pointing
   straight up (`update_bounding_boxes` sets exterior children `a_fixed =
   (0,1)`, stem center on the line).
3. `resolve_exterior_children_intersection` (`resolve_exterior.cpp`) spaces the
   top-level domains left-to-right by rigid x-translation, resolving collisions
   by pushing right, and (only if `allow_flipping`) flipping a colliding domain
   below the line. Output is a horizontal STRIP: width = accumulated
   left-to-right offset, height = tallest domain.

Key facts that make an arc post-transform safe and cheap:
- **Production runs with `allow_flipping = false`**: `production.py`'s
  `_layout_at_clearance` calls `plot_coords_puzzler_full(structure, False, 0,
  clearance)`. With flipping off, `resolve_exterior`'s `lower` list stays empty
  (verified: `upper` starts `{0}`, non-colliding domains append to `upper`,
  `translate_and_flip_subtree_coordinates` only flips ids in `lower`). So
  **every domain sits ABOVE the baseline, stem pointing +y.** The strip is
  `L` wide x `H` tall, resting on `y = 100`.
- The exterior unpaired bases stay exactly on `y = 100` (only their x is
  shifted, never flipped).
- The FINAL output consumed by the pipeline is `coords` only; the tree's
  bounding boxes are internal scratch discarded after `layout_puzzler` returns.
- The frozen Python checker (`rna_draw.overlap.check_overlaps`) runs strictly
  DOWNSTREAM of all layout, on the final `(x, y)` (`production.py::_min_witnesses`,
  `benchmarks/hard_gate.py::_min_witnesses`). Anything a new pass does is
  therefore checker-gated automatically: it can never introduce a SILENT
  overlap, only a COUNTED one. The never-silent contract holds by construction.

## Design

### Chosen approach: rigid per-domain arc post-transform (Option A), NOT serpentine

Add ONE new pass that runs AFTER `resolve_exterior_children_intersection` and
rigidly bends the finished strip around a large circle. `resolve_exterior.cpp`
is NOT modified: its left-to-right translation + collision logic stays intact
and produces a clean strip; the arc pass consumes that clean strip.

Geometry (a rigid-body map, NOT a bending/warp of each domain):
- Let the baseline run along the strip. Baseline bases = exterior unpaired
  bases (all at `y=100`) plus each domain's opening base (its pivot, ~`y=100`).
- `x_min`/`x_max` over the baseline bases; strip length `L = x_max - x_min`.
- Choose a target total wrap angle `psi_total` and set radius `R = L /
  psi_total`. Center `C = (x_c, 100 - R)` placed BELOW the baseline, so the
  baseline is the TOP of the circle and "+y / up" maps to radially OUTWARD.
- For arc-length position `s = x - x_min`, angle `psi = s / R`; the mapped
  baseline point is `P(x) = C + R * (sin psi, cos psi)` (curls to +x and down
  as the strip advances).
- **Per top-level domain d** (rigid transform, preserves domain shape exactly):
  - pivot `O_d = coords at domain d's opening base`; `psi_a = (O_d.x - x_min)/R`.
  - new anchor `A_d = P(O_d.x)`.
  - for every base in d: `p' = A_d + Rot(-psi_a) * (p - O_d)` (clockwise
    rotation by `psi_a`, aligning the domain's up-axis with the outward radial).
- **Exterior unpaired base i**: `p' = P(coords[i].x)` (its pivot is itself, so
  the domain formula degenerates to placing it on the circle).

Because each domain is moved as a rigid body, NO intra-domain geometry changes
-> the within-domain non-overlap that the resolver + `resolve_exterior`
achieved is preserved bit-for-bit under rotation. Adjacent domains, both
pointing radially OUTWARD from anchors spaced by their original baseline gap,
only DIVERGE as you move outward (circumference grows with radius) -> no new
inter-domain overlap near the baseline, more room above it. The only inter-domain
collision risk is over-wrapping (domain N curling back into domain 0), bounded
by keeping `psi_total < 2*pi` with a gap.

### Why arc, not serpentine (Option B)
- Serpentine row-wrapping must CUT the baseline between rows and run a long
  vertical/return backbone across other rows -> those connectors cross domains,
  a HIGH new-overlap source the rigid arc entirely avoids.
- Circular/arc exterior is the established convention (RNAplot circular, forna);
  serpentine is not how RNA is drawn.
- Arc preserves per-domain geometry trivially (rigid); serpentine needs its own
  collision handling at every row boundary.
Arc wins on overlap-safety, convention, and simplicity.

### Composition with `resolve_exterior`'s collision resolution
No radial re-implementation of the collision loop is needed for v1. The arc
does NOT break the left-to-right logic because it runs afterward and preserves
the clearances that logic produced (rigid rotation only diverges neighbors).
Tighter packing (filling the circle interior by shrinking R until domain AABBs
touch) is explicitly OUT of scope for v1 and noted as future work; if the
prototype shows over-wrap collisions, the productionization escalates by
GROWING R (reducing `psi_total`) until top-level domain AABBs stop intersecting
(reusing existing `intersect_boxes` AABB tests), never by shrinking.

### Gating (do not regress small / already-square structures)
Curl ONLY when ALL hold, else the pass early-returns leaving `coords`
untouched (bit-for-bit identical to today):
- `allow_flipping == false` (production always; keeps all domains outward), AND
- top-level domain count `>= k_min_domains` (recommend 3), AND
- straight strip aspect `L / H > aspect_gate` (recommend 3.0).
Pick `psi_total` adaptively to target a gentle result, capped for safety:
- `psi_total = min(psi_max, L / R_for_target_aspect)` with `psi_max = 1.8*pi`
  (a ~36 deg gap so the circle never closes). Simplest v1: fixed
  `psi_total = 1.75*pi` whenever gated on; refine after prototype.

## Prototype-first staging (de-risk aesthetics + overlap CHEAPLY)

### Phase 0 - PYTHON prototype, ZERO C++ build (recommended first, effort S)
The transform is pure geometry on the FINAL `(x, y)` + `pair_map`, all
available in Python. Prototype it there before any C++:
- New throwaway module e.g. `benchmarks/arc_exterior_proto.py`:
  - `top_level_domains(pair_map)` -> list of `(open_idx, close_idx)`.
  - `curl_onto_arc(x, y, pair_map, psi_total, gate...)` implementing the exact
    rigid map above (numpy or pure Python).
  - Reuse `hard_gate._min_witnesses` for overlap delta and add a
    `bbox_aspect(x, y)` helper.
- Pick ~20 WIDE structures (largest aspect from a `production` gate run; e.g.
  bpRNA_CRW_4300 + the 1200-4000 bucket + a synthetic 20-hairpin chain).
- Measure per structure: aspect before/after, witness count before/after,
  and dump a few SVGs (reuse the editor's SVG export) for eyeball review.
- DECISION GATE: only proceed to C++ if aspect drops to ~1-2:1 AND witness
  count does not materially increase on the sample.

### Phase 1 - C++ productionization (only after Phase 0 greenlight, effort M)
Port the identical geometry into the layout core as a new self-contained pass,
add the gate, thread a lever through the binding, and add tests.

## Style notes
- New pass is a NEW rna_draw-original divergence from the ViennaRNA port (like
  the `clearance` fork) - NOT bound by bit-parity. Document it as such in the
  file banner; do not claim a vendored source.
- Keep it in its OWN translation unit (`exterior_arc.cpp/.hpp`), not appended to
  `resolve_exterior.cpp` (209 lines, single-responsibility = the RNApuzzler
  port). Two responsibilities -> two files.
- Group parameters into an `ExteriorArcConfig` struct (psi_total, k_min_domains,
  aspect_gate) to respect the <=4-params rule; pass `const&`.
- The per-domain transform loop is the one function likely to run long; keep it
  telling one story by extracting `domain_pivot_and_rotation` and
  `apply_rigid_transform_to_range` helpers (<=30 lines each, <=3 nesting).
- Transform `coords` ONLY; document that bounding boxes are intentionally left
  stale (they are discarded after `layout_puzzler` returns). If a future pass
  ever needs post-arc boxes, transform them rigidly too (cheap) - note only.
- Determinism: pure geometry, deterministic; safe for the batch path.

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| benchmarks/arc_exterior_proto.py | create (Phase 0, throwaway) | ~120 | python rigid-arc prototype + aspect/witness measurement on ~20 wide structures |
| include/rna_layout/exterior_arc.hpp | create (Phase 1) | ~60 | `ExteriorArcConfig` + `curl_exterior_onto_arc` decl + doc |
| src/layout_core/exterior_arc.cpp | create (Phase 1) | ~180 | rigid per-domain arc post-transform + gate |
| src/layout_core/puzzler.cpp | modify (Phase 1) | ~+6 | call `curl_exterior_onto_arc` after `resolve_exterior_children_intersection`, gated |
| include/rna_layout/types.hpp | modify (Phase 1) | ~+5 | add arc lever(s) to `PuzzlerOptions` (default OFF to preserve current behavior until benchmarked) |
| src/layout_core/bindings.cpp | modify (Phase 1) | ~+8 | thread an `arc_exterior` bool/param through `plot_coords_puzzler_full` (+ batch) |
| src/layout_core/tests/exterior_arc_test.cpp | create (Phase 1) | ~120 | unit tests (see Steps) |
| src/layout_core/tests/CMakeLists.txt (or main CMakeLists) | modify (Phase 1) | ~+3 | register new source + test |
| rna_draw/layout/production.py | modify (Phase 1, AFTER benchmark win) | ~+2 | flip the binding lever on once measured net-positive |

## Steps
1. [ ] Phase 0: write `benchmarks/arc_exterior_proto.py` (domains, rigid curl,
       aspect + witness measurement).
   - Verify: runs on ~20 wide structures; prints aspect before/after and
     witness delta; dumps a few SVGs.
   - DECISION GATE: aspect ~1-2:1 and witnesses not materially worse -> proceed.
2. [ ] Phase 1: `include/rna_layout/exterior_arc.hpp` - `ExteriorArcConfig`
       (`psi_total`, `k_min_domains`, `aspect_gate`) + `curl_exterior_onto_arc(
       const std::vector<int>& pair_table, const ExteriorArcConfig&, Coords&)`.
   - Test: compiles.
3. [ ] `src/layout_core/exterior_arc.cpp`: implement gate (domain count, aspect,
       allow_flipping) + rigid per-domain transform. Helpers:
       `top_level_domain_ranges`, `baseline_extent`, `domain_pivot_and_rotation`,
       `apply_rigid_transform_to_range`.
   - Test: `ExteriorArcTest.NoOpBelowGate` (single/short-domain -> coords
     unchanged); `ExteriorArcTest.RigidPreservesIntraDomainDistances` (all
     pairwise distances WITHIN a domain unchanged after curl); 
     `ExteriorArcTest.ShrinksAspect` (wide synthetic strip aspect drops below 2).
   - Verify: clang-tidy + clang-format pass.
4. [ ] Wire into `puzzler.cpp` (gated call after `resolve_exterior_...`) +
       add lever to `PuzzlerOptions` (default OFF) + thread through
       `bindings.cpp` (`plot_coords_puzzler_full`, `plot_coords_puzzler_batch`).
   - Test: existing puzzler parity tests still pass with lever OFF (no change);
     with lever ON, a wide structure's returned bbox aspect < 2.
   - Verify: `cmake --build` + `ctest` green.
5. [ ] Benchmark: run `benchmarks/hard_gate.py run` with the arc lever ON vs OFF
       (add a temporary engine variant or a lever in `benchmarks/engines.py`).
   - Verify: NON-CLEAN count NOT worse (never introduce net overlaps); layout
     time still bounded (arc is O(n), negligible); record aspect improvement on
     the 1200-4000 bucket.
6. [ ] Only if step 5 is net-positive: flip the lever on in
       `production.py::_layout_at_clearance`.
   - Test: full hard-gate `production` engine run clean-rate unchanged-or-better.

## Risks
- **Over-wrap inter-domain collision** (domain N into domain 0) if `psi_total`
  too large or a domain is very tall. Mitigation: `psi_max = 1.8*pi` gap; future
  escalation grows R until domain AABBs separate. Caught (not silent) by the
  downstream checker + step 5 benchmark.
- **Aesthetics**: a curled exterior looks different from the familiar strip;
  some biologists expect the RNAplot circular look (this matches it), others may
  not. Phase 0 SVG eyeballing is the cheap arbiter before commitment.
- **allow_flipping = true** path: lower domains would point INWARD and collide
  at the center. Mitigation: gate the arc to `allow_flipping == false` only
  (production already uses false); document the exclusion.
- **Pivot y-assumption**: opening base assumed ~on `y=100`. The transform uses
  the base's ACTUAL coords as pivot (fully rigid), so a small y-offset is
  harmless; only `psi_a` uses its x. Low risk.
- **Boxes left stale**: acceptable because boxes are discarded post-`layout_puzzler`;
  flagged for any future post-arc consumer.

## Expected win
Rigid wrap with `psi_total ~= 1.75*pi` gives outer radius `R + H` and a footprint
~`2*(R+H)` in both dimensions, `R = L/psi_total ~= 0.18*L`:
- bpRNA_CRW_4300 (9316 x 1255, 7.4:1) -> footprint ~5.9k x ~5.9k -> **~1.1-1.3:1**.
- 20-hairpin chain (14:1) -> **~1.2:1**.
- small single-domain (~1:1): gated OFF, **unchanged**.
The win scales with input width: the wider the strip, the closer to 1:1.

---

## Recommendation (for the reviewer / user decision)
- **Approach: ARC (Option A)** - a rigid per-domain post-transform after
  `resolve_exterior_children_intersection`, NOT serpentine. It is more
  overlap-safe (rigid = zero intra-domain change; outward fan = neighbors only
  diverge), more conventional (matches RNAplot/forna circular), and simpler
  (does not touch the delicate resolver/port code).
- **Expected aspect win**: wide strips of 7-14:1 collapse to **~1.1-1.5:1**;
  small/already-square structures are gated OFF and **unchanged**.
- **Key risks**: (1) OVERLAP - over-wrap curling domain N into domain 0, bounded
  by `psi_max < 2*pi` and caught (never silent) by the frozen downstream checker
  + hard-gate; (2) AESTHETIC - the circular look differs from the strip, judged
  cheaply via Phase 0 SVGs before any C++.
- **Prototype-first**: Phase 0 is a PYTHON-only rigid-arc prototype on ~20 wide
  structures (aspect + witness delta + eyeball SVGs), ZERO C++ build cost, with
  an explicit decision gate before Phase 1 ports the identical geometry to C++.
- **Effort: Phase 0 prototype = S; full C++ productionization (Phase 1) = M.**
  (M, not L: a self-contained O(n) post-transform in its own TU that does not
  modify the resolver or the vendored port.)
