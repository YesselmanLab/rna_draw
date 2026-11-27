# Plan: Provable Area-Minimization Pass for the Constructive Layout Engine

Status: DRAFT for human greenlight. Investigation complete, file:line-anchored. NO code written.

Repo: /Users/jyesselman2/local/code/python/developing/rna_draw  (branch modernize-nonoverlap-layout)

---

## Goal

Make bounding-box AREA an explicit objective the constructive engine minimizes, optimizing
ONLY over the space of configurations where the engine's disk-disjointness invariant provably
holds, so every candidate is clean BY CONSTRUCTION (no checker-gating for soundness). Clean is
#1; area is minimized within the provably-clean space, never at its expense. The frozen checker
(`rna_draw/overlap.py`, `rna_draw/geometry.py`, `rna_draw/spatial_hash.py`) stays the definitional
backstop, semantically UNMODIFIED.

---

## What was investigated (pinned invariant + DOFs, file:line)

### The global soundness certificate (what MUST be preserved)
- `rna_draw/layout/constructive/envelope.py:13-35` — the disjointness proof. Each child subtree is
  bounded by an **isotropic disk centered at its attachment point** `closing_pair[0]` with radius
  `branch_reach` (`envelope.py:178-226`). `pack_loop_angles` seats each child at angular half-width
  `asin(half_width/radius)`; any two sibling slots' disks are provably pairwise-disjoint (chord
  argument, `envelope.py:16-34`). Disjoint disks ⟹ overlap-free is the SUFFICIENT condition. This
  is the certificate the prior local-checker-gated compaction (M2b(ii)) lacked.
- `RHO_MARGIN = 17.5` (`envelope.py:51`) = `node_r + max_half_width` — the disk is Minkowski-inflated
  enough to cover the checker's disk/capsule primitives at the boundary.
- The exterior loop is packed on an OPEN LINE via `pack_line_positions` (`geometry_helpers.py:659`,
  proof at :670-677); each top-level branch opens along `EXTERIOR_AXIS=(0,-1)` (`geometry_helpers.py:31`)
  — this 1-D line is why a dense rRNA renders as a horizontal STRIP.
- Anisotropic model already exists: `lateral_reach` (`envelope.py:340`) + collinear degree-2 pinning
  `_degree2_packing` (`envelope.py:703`) + `pack_two_seam_angles` (`geometry_helpers.py:460`, proof
  :482-501). This is the "tighter-than-isotropic" precedent to lean on.

### Placement pass (where coords are produced)
- `engine.py:543-581` `_place_circular_loop_members`: `loop_center = midpoint(tip) + radius*axis_dir`;
  each child seated at its angle; each child's own axis = `_radial_dir(loop_center, anchor)`
  (`engine.py:617`). So a child subtree radiates OUTWARD along its radial ray.
- `engine.py:290-325` `_compact_or_keep`: runs `compaction.compact_layout`, keeps it only if
  `check_overlaps` still passes. This is the existing insertion seam for a post-build tightening pass
  and the belt-and-suspenders final gate.
- Guards to respect: `_MAX_NUCLEOTIDES=4000` (`engine.py:83`), `_MAX_REACH=5e6` (`engine.py:133`),
  `_MARGIN_SCALES` re-inflation (`engine.py:149`).

### Existing reusable machinery (compaction.py — the pass we extend)
- `_rigid_transform_range` (`compaction.py:319-349`): translate+rotate an index range preserving all
  internal distances (a clean subtree stays clean under it). REUSE for orientation moves.
- `_tangential_half_width` (`compaction.py:287-317`): max perpendicular extent of a placed subtree
  about its axis. REUSE as the per-branch "thinness" objective.
- `_axis_dir_from_rung` (`compaction.py:268`): recover a placed stem's axis. REUSE.
- `_compact_branch` (`compaction.py:234-265`) already SKIPS degree-2 loops that were pinned collinear
  (`cache.degree2_pinned`) to keep the M2b(i) straight layout — the new pass MUST do the same.
- **Known unsoundness of the current local gate** (`compaction.py:38-55`, `_local_clean`
  :351-373): the local `check_overlaps` on range `[lo,hi]` never checks the backbone capsule
  `(hi, hi+1)` LEAVING the range. This exact gap is what the disk certificate + a targeted capsule
  test below closes.

---

## THE CRUX — isotropic disk vs. rotation (addressed head-on, HONEST)

Claim the directive worried about: "if the subtree disk is isotropic, rotating a subtree about its
attachment doesn't change the disk, so rotation can't help area."

Correct resolution (this is the load-bearing insight of the whole plan):

1. The disk `D_b = disk(center = attachment coord a_i, radius = branch_reach)` is centered EXACTLY at
   the rotation pivot `a_i`. A rigid rotation (or reflection) about `a_i` is an isometry fixing `a_i`,
   so it maps `D_b` onto itself: `D_b` is UNCHANGED ⟹ every sibling-disk disjointness relation is
   preserved ⟹ the certificate still holds. So "disk unchanged" is a SOUNDNESS WIN, not a reason
   rotation is useless.
2. Rotation still MOVES the layout, because the CONTENTS of `D_b` are anisotropic (a long stem is
   elongated inside a round disk). Reorienting an elongated subtree changes where its far tip lands ⟹
   changes the global bounding box. So rotation is a genuine, large area lever that is FREE from the
   sibling-disjointness standpoint.
3. The ONLY primitive not covered by the certificate under rotation about `a_i`: the **departing
   backbone capsule `(j_b, j_b+1)`**, where `j_b = closing_pair[1]` (∈ subtree, rotates) and `j_b+1`
   is the next parent-loop member (fixed). Every other primitive of the subtree has BOTH endpoints in
   `[i_b, j_b]` (internal, covered) or is the incoming capsule `(i_b-1, i_b)` whose both endpoints are
   fixed under rotation about `a_i` (`i_b = a_i` pivot, `i_b-1` is parent). So exactly ONE identifiable
   capsule per branch needs a targeted check — this is precisely the `(hi, hi+1)` gap from
   `compaction.py:38-55`, now made explicit and sound.

Therefore: **per-branch rigid orientation about the attachment point is provably clean modulo one
named capsule**, which we check exactly (cheap, targeted), NOT via a whole-structure checker gate.
This is the certificate the local approach lacked, and it is stronger than the directive feared.

Consequences for the other DOFs:
- **Per-loop radius**: given ISOTROPIC half-widths, `pack_loop_angles` already returns the minimal
  grid radius (`geometry_helpers.py:320-323`) — near-zero slack. A real radius win requires SMALLER
  (anisotropic/tangential) half-widths. After orientation thins each child tangentially, re-pack at the
  reduced `_tangential_half_width` ⟹ strictly smaller radius, still disjoint by the SAME asin proof
  (smaller half-widths ⟹ smaller angular slots ⟹ the chord inequality only gets easier). Provably clean.
  This is what `compaction.py` already does; the new pass supplies BETTER (orientation-thinned) inputs
  and a SOUND acceptance test instead of the leaky local gate.
- **Child slot permutation σ_L**: NOT available. Loop members are in fixed STRUCTURE ORDER
  (`structure_tree.py:128-148`); reordering slots would cross backbones (pseudoknot-like). Drop it.
  (Whole-subtree reflection about `a_i` IS available — it is an O(2) isometry preserving `D_b`, same
  single-capsule caveat — include it in the orientation candidate set.)
- **Exterior 1-D → 2-D fold**: the biggest lever for the STRIP. Top-level branch disks currently tile a
  1-D line. Re-pack their disks in 2-D (both sides of the axis / stacked rows) with center-to-center
  distance ≥ sum of radii ⟹ provably disjoint by construction (2-D disk packing), turning a wide strip
  into a compact aspect. Provably clean by the same disk-disjointness certificate.

---

## Design

### Area objective
- **Reported/validated objective**: global bounding-box area `width*height`
  (`quality_metrics.py:83-86`) and the `readability_index` (`quality_metrics.py:98-108`).
- **Per-move objective**: global bbox area, evaluated cheaply — maintain the coord extremes of the
  layout excluding the branch being moved, union with the rotated branch's extremes. O(subtree) per
  candidate. (A decomposable proxy — per-loop `_tangential_half_width` bottom-up — is available and
  used to seed candidate orientations, but the ACCEPT test uses true global bbox area so radial-spoke
  regressions are avoided.)

### The named area variable(s)
- `theta_b` (+ optional reflection): per-branch rigid ORIENTATION about its attachment `a_i`. PRIMARY lever.
- `r_L`: per-loop RADIUS, re-packed from orientation-thinned tangential half-widths. COUPLED lever.
- `Phi_ext`: exterior top-level-branch 2-D disk arrangement (fold the strip). SECONDARY lever, biggest
  win on the CRW strip.

### Move-acceptance certificate (provably clean, NO checker gate for soundness)
A candidate orientation of branch `b` is accepted iff:
1. Disk `D_b` preserved — AUTOMATIC (rotation/reflection about `a_i` = disk center); assert in code via
   a `_disk_preserved` sanity check (pivot fixed, radius unchanged).
2. The departing capsule `(j_b, j_b+1)` is clear of all other primitives — targeted test
   `_departing_capsule_clear` that tests ONE capsule against the rest using the frozen checker's
   read-only primitives (`overlap.build_primitives` + `spatial_hash` query; we CALL them, we do not
   modify their semantics).
3. Global bbox area strictly decreases (monotone; else keep prior orientation).
Radius re-pack acceptance: new radius < sound radius AND all half-widths are the placed tangential
extents (disjointness by the asin proof, automatic). Same departing-capsule test for each re-seated child.

Final safety net (belt-and-suspenders, UNCHANGED contract): `_compact_or_keep` (`engine.py:290`) still
runs `check_overlaps` on the whole result and reverts to the sound pre-pass layout if it somehow fails.
So even a bug in the targeted test can never produce a silent overlap; and because every move is
monotone (revert on non-improvement), rejects never increase and area never grows.

### Optimization method
Bottom-up (post-order) coordinate descent over the DOFs, mirroring `compaction._compact_branch`:
children oriented/thinned before parents, so a parent's tangential measurement already reflects child
gains. For each eligible branch, evaluate a discrete candidate set of orientations (a coarse angular
sweep, e.g. K≈8-16, PLUS structure-aware seeds: align the subtree's longest-extent axis radially and
tangentially, plus the reflection), keep the min-bbox-area one whose certificate passes. Then re-pack
the parent loop radius from the thinned half-widths. Finally run the exterior 2-D fold.

Honesty on optimality: this is a LOCAL optimum over the chosen discrete DOF set, NOT a global geometric
optimum. What IS provable: (a) never breaks disk-disjointness (disk-preserving moves + the one named
capsule test), (b) area is monotone non-increasing (strict-improve acceptance) and the process
terminates. That is the precise sense of "provably minimizes area within the move set."

### Eligibility (preserve the straight pinned layout, M2b(i))
Skip orientation moves on: degree-2 loops pinned collinear (`cache.degree2_pinned`,
`compaction.py:263`) and single-child bulge/interior straight-continuation runs (`_place_bulge`,
`engine.py:583`). These stay byte-straight, exactly as `_compact_branch` already guards. Genuine
multiloop children and exterior branches are the eligible set.

---

## Style Notes
- All new functions ≤30 lines, ≤3 indent levels, complexity ≤10, full type hints + docstrings.
- Likely-tight functions to pre-split: the per-branch orientation search (split into
  `_candidate_orientations` + `_best_orientation` + `_apply_orientation`); the exterior 2-D fold
  (split disk-packing from coord-application). Reuse `rotate`/`translate` (`geometry_helpers.py:46,73`)
  and `_rigid_transform_range`/`_tangential_half_width` (`compaction.py`) — do NOT duplicate them.
- Module-size watch: keep `area_min.py` in the 200-300 line band. If the exterior 2-D fold pushes it
  over, split into `area_min.py` (per-branch orientation + radius re-pack) + `area_min_exterior.py`
  (the 2-D strip fold). Flagged as the one likely 300-line pressure point.

---

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| rna_draw/layout/constructive/area_min.py | create | ~250 | orientation search, disk-certificate + departing-capsule test, bottom-up driver, radius re-pack |
| rna_draw/layout/constructive/area_min_exterior.py | create (only if area_min.py > 300) | ~120 | exterior 2-D disk-fold |
| rna_draw/layout/constructive/envelope.py | edit | +~20 | expose `branch_disk(closing_pair, x, y, cache) -> (center, radius)` + `disks_disjoint(disks)` certificate helper (READ-only; no semantic change to reach math) |
| rna_draw/layout/constructive/engine.py | edit | ~+8 | in `_compact_or_keep` (:290), run `area_min` after `compaction` (both still behind the final `check_overlaps` gate) |
| tests/test_area_min.py | create | ~180 | unit + certificate + strip-shrink tests |
| tests/resources/strip_structure.txt (or inline) | create | ~2 | a known constructive-tier strip fixture (or a synthetic dense multiloop) |

Frozen — DO NOT TOUCH semantically: `rna_draw/overlap.py`, `rna_draw/geometry.py`,
`rna_draw/spatial_hash.py`. `benchmarks/hard_set.json`, `worst_set.json` are read-only.

---

## Steps (each completable + verifiable in one session)

1. [ ] **Certificate helpers in `envelope.py`.** Add `branch_disk(...)` (center = placed
   `closing_pair[0]` coord, radius = `cache.branch_reach[...]`) and `disks_disjoint(list) -> bool`
   (pairwise center-distance ≥ sum radii). Pure, no reach-math change.
   - Test: `test_disks_disjoint_true_on_sound_build`, `test_disks_disjoint_detects_forced_overlap`.
   - Verify: mypy/ruff clean; existing `test_envelope*` unaffected.

2. [ ] **Departing-capsule test `_departing_capsule_clear` in `area_min.py`.** Given trial coords and a
   branch, build the single capsule `(j_b, j_b+1)` and test it against all other primitives via
   `overlap.build_primitives` + spatial-hash query (read-only use of frozen checker).
   - Test: `test_departing_capsule_flags_known_clip`, `test_departing_capsule_clean_passes`.
   - Verify: complexity ≤10 (extract the primitive-build/query into a helper).

3. [ ] **Per-branch orientation search + apply** (`_candidate_orientations`, `_best_orientation`,
   `_apply_orientation` using `_rigid_transform_range`). Accept iff disk preserved (assert) + departing
   capsule clear + global bbox area strictly drops. Skip pinned/bulge branches.
   - Test: `test_orientation_reduces_bbox_on_elongated_branch`,
     `test_orientation_rejected_when_capsule_would_clip`, `test_pinned_degree2_left_straight`.
   - Verify: `check_overlaps` passes on every accepted result; certificate `disks_disjoint` holds.

4. [ ] **Bottom-up driver + coupled radius re-pack.** Post-order over the tree (mirror
   `compaction._compact_branch`), orient children then re-pack parent loop radius from thinned
   `_tangential_half_width`s (reuse `pack_loop_angles`). Monotone: revert any non-improving move.
   - Test: `test_bottom_up_monotone_never_grows_bbox`, `test_radius_shrinks_after_thinning`.
   - Verify: 0 dirty on a batch of synthetic multiloops; certificate holds on all.

5. [ ] **Exterior 2-D strip fold `Phi_ext`.** Pack top-level branch disks in 2-D (disjoint by
   center-distance ≥ sum radii) instead of the 1-D line; apply via `_rigid_transform_range`. Accept iff
   bbox area drops and every pair of top-level disks stays disjoint (certificate) + departing capsules
   between consecutive exterior members clear.
   - Test: `test_exterior_fold_shrinks_wide_strip`, `test_exterior_fold_disks_stay_disjoint`.
   - Verify: `check_overlaps` passes; if this pushes area_min.py > 300 lines, split to
     `area_min_exterior.py`.

6. [ ] **Wire into `engine._compact_or_keep` (:290).** Run `area_min` after `compaction`; keep behind
   the final whole-structure `check_overlaps` gate; revert to sound layout on any failure.
   - Test: `test_engine_returns_clean_and_smaller_bbox_on_strip`,
     `test_engine_never_silent_overlap_area_min` (@pytest.mark.timeout).
   - Verify: full `pytest -n auto` green; coverage ≥90% on new modules.

7. [ ] **Benchmarks (measurement, not committed data changes).**
   - `python -m benchmarks.hard_gate run --engine constructive --workers 10` → assert **0 dirty**,
     non-clean (rejects) NOT increased vs the pre-pass baseline.
   - `python -m benchmarks.quality_metrics` → readability index LARGE improvement on the
     constructive tier / >1200nt bucket; record area/nt/r2 before vs after on the strip cases.
   - Focused: render `bpRNA_CRW_55320` (3541nt, tier=constructive) before/after; assert bbox area drops
     sharply, `check_overlaps` passes, and `disks_disjoint` certificate holds.

---

## Expected strip-case delta
- `bpRNA_CRW_55320`: measured pre-pass bbox 39766 x 17492 (area ~6.96e8, aspect ~2.3, area/nt/r2 ~1964
  vs ~36 for a clean 754nt structure).
- Mechanism: exterior 2-D fold collapses the dominant horizontal extent; per-branch reorientation folds
  elongated deep subtrees off the wide axis; coupled radius re-pack tightens each multiloop.
- Honest target: **≥4x bbox-area reduction** on the strip cases (area/nt/r2 from ~1964 toward <~500),
  i.e. **≥2x readability-index improvement** (readability ∝ 1/sqrt(area)) on the >1200nt constructive
  bucket. Reaching the ~36 clean-structure floor (a ~50x drop) is NOT claimed for one pass.

## Preserve (must all hold)
- M2b(i) degree-2 pinned + bulge straight runs stay byte-straight (skipped, per `compaction.py:263`).
- 0 dirty; rejects (non-clean) do NOT increase (monotone revert guarantees never-worse).
- Frozen checker unmodified in semantics; never a silent overlap (final `check_overlaps` gate +
  monotone revert to the sound layout).

## Risks + STOP
- Departing-capsule test cost: builds/query primitives per accepted move. Bound by testing only the ONE
  capsule against a spatial hash; if per-move cost is too high on 4000nt, batch orientations per loop and
  run ONE targeted multi-capsule test. The final global `check_overlaps` remains the ultimate backstop.
- Radial-spoke regression: minimizing per-loop radius alone can create long radial spokes that GROW bbox
  — mitigated by using true global bbox area (not just radius) as the accept objective.
- The isotropic disk means orientation's ONLY soundness cost is the named capsule; if that capsule test
  is ever wrong, the frozen global gate reverts — no silent overlap, but the gain is lost for that
  structure (all-or-nothing, same failure mode as `compaction.py:38-55`, now much rarer).
- **STOP criterion**: if this pass cannot achieve **≥~2x bbox-area reduction on the measured strip cases
  (`bpRNA_CRW_55320` et al.) while keeping 0 dirty and rejects flat**, DOCUMENT the negative result and
  fall back to engine-as-floor (the pass is monotone, so it simply keeps the sound pre-pass layout).
  Do not trade correctness or reject-rate for area.

---

## PLAN-CRITIC CORRECTIONS (BLOCKING — apply; scope reduced to the PROVABLY-CLEAN DOFs only)
plan-critic verdict was REVISE. The ROTATION DOF certificate is SOUND (independently verified: disk centered at
pivot closing_pair[0]; rotation is an isometry fixing the disk; the ONLY uncovered primitive is the departing
backbone capsule (j_b,j_b+1); single-capsule-vs-all trial-coord test is a sound superset check). The EXTERIOR 2-D
FOLD is also sound (uses isotropic branch_reach disks; center-distance >= sum of radii under rigid transform).
BUILD ONLY THESE TWO DOFs. Corrections:
1. DROP the RADIUS re-pack DOF from area_min. It feeds ANISOTROPIC tangential half-widths into pack_loop_angles,
   which bound only perpendicular extent, so chord-disjoint anchors do NOT imply disjoint subtrees (the "local
   GUESS not PROOF" compaction.py:38-55 documents). It is NOT certificate-clean. If any radius tightening is
   wanted, REUSE compaction._compact_multiloop's existing checker-gated re-pack (do NOT reimplement it in area_min
   — leanness). area_min's provably-clean contribution = ROTATION + EXTERIOR FOLD only.
2. EXTERIOR FOLD: place/track the bare dangling-tail unpaired nts too (engine.py:382-394 _place_exterior /
   pack_line_positions handle both branches + tail nts); the inter-row backbone capsule between consecutive
   exterior members becomes a long diagonal not covered by any disk -> MUST be in the departing-capsule check set
   (per exterior member AND per tail nt). Fold is the biggest-claimed win but the move most likely REJECTED by the
   check -> keep the STOP criterion firm; monotone-revert means never worse.
3. SAFETY: every accepted move re-verified by the FULL frozen check_overlaps (engine._compact_or_keep backstop,
   monotone revert) so no silent overlap regardless of the certificate. Preserve M2b(i) degree2_pinned straight
   chains (skip them, like compaction.py:263). Frozen checker unmodified.
4. REAL METRIC: success = "no previously-clean structure's rendered AREA regresses" + measurable area drop on the
   strip cases (NOT "rejects not increased" — trivially true, area_min is downstream of the reject set).
5. VERIFY: benchmarks/quality_metrics.py readability index on >1200 constructive-tier bucket (target big drop on
   strip cases like CRW_55320 39766x17492); hard_gate --engine constructive 0 dirty + rejects flat + clean-set
   diff (no regression); pytest -n auto green; re-render a strip structure before/after to show the fold.
STOP: if rotation+fold can't reach ~2x bbox-area reduction on the strip cases while 0 dirty, document + fall back
to engine-as-floor (monotone => keeps the sound pre-pass layout).
