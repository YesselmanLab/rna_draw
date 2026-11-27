# Plan: Rigid Local Post-Pass for Residual Overlap Removal

## Goal
Add a Python-only, engine-agnostic post-pass that removes 1-3 residual overlaps from a
computed RNA layout by rigid transforms of whole substructures, with a hard guarantee it
never increases overlaps vs its input, and wire it into the hard gate as a `PostPassEngine`.

## Context (do not re-derive)
- Base engine already best: `escalating_clearance:1.0,1.25,1.5,1.75,2.0` (52.2% clean on the
  450 hard set). Of the 219 dirty, **~111 are near-clean (<=3 overlaps)** and are the target;
  the ~47 deep (>10 overlaps) rRNAs are OUT OF SCOPE.
- The overlap checker is FROZEN. Reuse it exactly; do not change `rna_draw/overlap.py`,
  `rna_draw/geometry.py`, or the checker's parameters/semantics.
- Decision (locked): **Python-only** post-pass. Do NOT touch the vendored C resolver (risks the
  hangs already tamed; harder to debug). This is a coordinate-level post-processor.

## Reuse map (read before coding)
- `rna_draw/overlap.py`
  - `check_overlaps(x, y, pair_map, params) -> OverlapReport`; `OverlapReport.num_overlaps`,
    `.witnesses`, `.passed`.
  - `Witness(kind, id_a, id_b, separation, overlap_depth)`. `id_a`/`id_b` are
    `geometry.PrimitiveId(kind, index)` with `kind in {"nt","bb","pair"}`. There is NO `ends`
    field on `Witness`; recover the nucleotide indices from the `PrimitiveId` + `pair_map`:
    - `kind=="nt"`, index i  -> nucleotides `{i}`
    - `kind=="bb"`, index i  -> nucleotides `{i, i+1}` (backbone capsule)
    - `kind=="pair"`, index i -> nucleotides `{i, pair_map[i]}` (base-pair capsule)
  - `OverlapParams(node_r=10, backbone_half_width=7.5, pair_half_width=7.5, tol=1e-6)`.
- `rna_draw/render_rna.py::get_pairmap_from_secstruct(secstruct) -> list[int]` (index->partner
  or -1). DO NOT reuse `add_nodes_recursive` (it calls `sys.exit(0)`); build our own pure tree.
- `rna_draw/layout/base.py::is_pseudoknot_free`. Post-pass assumes pseudoknot-free, well-nested
  input (gate already filters pseudoknots); base pairs are properly nested so every base pair
  (i,j) owns the contiguous index range [i, j].
- `benchmarks/engines.py`: `EscalatingClearanceEngine`, `build_engine(name)`, `_best_witnesses`.
  `benchmarks/hard_gate.py`: `run_gate`, adaptive-radius metric `_min_witnesses`.

## Design
Two new modules under `rna_draw/layout/` (keeps layout logic together; both are pure Python and
engine-agnostic), plus one gate wrapper.

- `rna_draw/layout/structure_tree.py` (~170 lines) - **topological only** (no coords baked in):
  - `@dataclass(frozen=True) Branch` - a stem+subtree hanging off a loop: `closing_pair:(i,j)`,
    `start:i`, `end:j`. Owns nucleotide indices `[start, end]` inclusive (contiguous, since
    nested). Rigid moves operate on this index range.
  - `@dataclass Loop` - `closing_pair: tuple[int,int] | None` (None == exterior loop),
    `members: list[int]` (nucleotide indices lying ON this loop's boundary: the closing pair's
    two nts, all unpaired nts directly in the loop, and the first nt of each child branch),
    `children: list[Branch]`.
  - `build_structure_tree(pair_map) -> StructureTree` - pure recursive descent over the pair map
    (own implementation; NO sys.exit). `StructureTree` holds `exterior: Loop`, `loops:
    list[Loop]`, and precomputed lookups: `enclosing_pairs[index] -> list[(i,j)]` outer->inner
    nesting stack, and `loop_by_closing_pair: dict[tuple[int,int]|None, Loop]`.
  - `loop_center(members, x, y) -> tuple[float, float]` - centroid of the member nts at current
    coords (computed on demand, NOT stored, because coords mutate during the pass).
  - `lca_loop_and_branches(tree, ka, kb) -> tuple[Loop, Branch|None, Branch|None]` - given two
    nucleotide indices, walk the two `enclosing_pairs` stacks to their deepest common pair =
    the LCA loop; the diverging next pair on each stack -> the child `Branch` containing ka / kb
    (None when that element is a loop member, not inside any child branch, or the LCA is the
    exterior loop).

- `rna_draw/layout/postpass.py` (~190 lines) - the algorithm:
  - `@dataclass PostPassConfig` (group config so `remove_overlaps` stays <=4 params):
    `params: OverlapParams = field(default_factory=OverlapParams)`,
    `max_moves: int = 12`,
    `angle_steps_deg: tuple[float,...] = (10, -10, 20, -20, 5, -5, 30, -30)`,
    `translate_fractions: tuple[float,...] = (0.5, 1.0)` (fraction of loop radius to push a
    branch radially outward from the loop center),
    `exterior_translate_steps: tuple[float,...] = (0.5, 1.0)` (fraction of median backbone step).
  - `@dataclass PostPassResult`: `x`, `y`, `report_before`, `report_after`, `moves_applied:int`.
  - `remove_overlaps(x, y, pair_map, config=None) -> PostPassResult` - public entry, monotone,
    never-worse. Returns input coords unchanged when already clean.
  - `witness_nucleotides(witness, pair_map) -> tuple[int, int]` - representative nucleotide index
    per side (use the lower `ends` index of each PrimitiveId per the reuse map above).
  - `rotate_range(x, y, start, end, cx, cy, angle_rad) -> (nx, ny)` - rigid rotation of the
    branch's index slice about pivot `(cx,cy)`; all other coords copied unchanged.
  - `translate_range(x, y, start, end, dx, dy) -> (nx, ny)` - rigid translation of the slice.
  - `_candidate_moves(tree, witness, x, y, pair_map, config) -> Iterator[tuple[list,list]]` -
    yields candidate `(x, y)` variants: for the witness's LCA loop, for each present child
    branch (the one containing ka, then the one containing kb), yield rotations about the loop
    center over `angle_steps_deg` and radial translations over `translate_fractions`. If the LCA
    is the exterior loop (branch is None), yield exterior translations instead (see below).
  - `_apply_first_improving(x, y, pair_map, config, candidates, current_count) -> (x,y,count) |
    None` - evaluate candidates lazily; accept the first whose `check_overlaps(...).num_overlaps`
    is STRICTLY less than `current_count` AND whose coords are all finite (`math.isfinite`);
    else return None.

- `benchmarks/engines.py` (edit, +~35 lines):
  - `class PostPassEngine` (`name = "postpass"`): wraps a base engine (default
    `EscalatingClearanceEngine()`), calls `base.layout(structure)`, then
    `remove_overlaps(x, y, get_pairmap_from_secstruct(structure))`, returns the post-pass coords.
    Only runs the post-pass when the base output is dirty (cheap short-circuit: reuse
    `_best_witnesses` or the returned `report_before`).
  - Register in `build_engine`: `"postpass"` -> `PostPassEngine()`. Optional `"postpass:<levels>"`
    to choose the base clearance ladder (mirror `escalating_clearance:` parsing) - flag as
    optional.

## Style notes
- `remove_overlaps` and `build_structure_tree` are the two functions most likely to bump the
  <=30-line / complexity <=10 guidance. Keep each as a short top-down story delegating to
  helpers: `remove_overlaps` = "compute baseline report; while dirty and under budget, pick a
  witness, build candidates, apply first improving, else mark stuck; return best." Push the
  candidate generation, LCA lookup, and transform math into the named helpers above so the loop
  body reads as those steps. `build_structure_tree` should delegate the recursive descent to a
  private `_descend(pair_map, lo, hi, into_loop)` helper.
- `_candidate_moves` is a generator of small named steps - keep the rotate/translate/exterior
  branches as three tiny helper generators if the single function creeps over complexity 10.
- Full type hints + Args/Returns/Raises docstrings on every function (checker-frozen modules are
  the pattern to match).
- Mutable-default trap: `OverlapParams` in `PostPassConfig` MUST use `field(default_factory=...)`.

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| rna_draw/layout/structure_tree.py | create | ~170 | pure loop/stem tree, LCA, loop center |
| rna_draw/layout/postpass.py | create | ~190 | rigid transforms + monotone acceptance loop |
| benchmarks/engines.py | edit | +35 | `PostPassEngine` + `build_engine` registration |
| tests/test_structure_tree.py | create | ~130 | tree builder + LCA correctness |
| tests/test_postpass.py | create | ~170 | rigidity, monotone property, near-clean cleanup |

## Steps (ordered, each with pass/fail check)

1. [ ] **Structure tree builder** (`structure_tree.py`).
   - Implement `Branch`, `Loop`, `StructureTree`, `build_structure_tree(pair_map)`,
     `enclosing_pairs`, `loop_by_closing_pair`, `loop_center`.
   - Test (`test_structure_tree.py`): on `"((..))"`, `"(((...)))"`, a two-hairpin multiloop
     `"((..)((..))..)"`-style, and a pure exterior `"...."`:
     * exterior loop has the expected top-level branches; each `Branch.start/end` equals its
       closing pair; branch ranges are disjoint and contiguous.
     * `enclosing_pairs[k]` returns the correct outer->inner stack for sampled k.
   - Verify: `ruff` clean, `mypy` clean, complexity <=10, coverage on this module >=90%.
   - FAIL if any branch range is wrong or `build_structure_tree` calls `sys.exit`/prints.

2. [ ] **Witness -> branches mapping** (`postpass.py`: `witness_nucleotides`,
      `lca_loop_and_branches` used from step 1).
   - Test: construct a `Witness` for each kind (nt/bb/pair) and assert `witness_nucleotides`
     returns the documented representative indices; assert `lca_loop_and_branches` on a
     two-hairpin multiloop returns the multiloop as LCA and the two distinct child branches for a
     cross-hairpin witness, and `(exterior, None, None)`-style result for a top-level clash.
   - Verify: mypy/ruff clean.
   - FAIL if a cross-branch witness does not resolve to two different sibling branches.

3. [ ] **Rigid transforms** (`rotate_range`, `translate_range`).
   - Test (rigidity, the load-bearing property): rotate a branch slice by an arbitrary angle
     about an arbitrary pivot; assert every pairwise distance BETWEEN nucleotides in the slice is
     unchanged (atol 1e-9), and nucleotides OUTSIDE the slice are untouched. Same for translate.
   - Verify: helices stay straight / loops stay round is a corollary of exact rigidity - state
     this in a test docstring.
   - FAIL if internal distances change (would mean bending, violating the hard constraint).

4. [ ] **Candidate moves + monotone acceptance loop** (`_candidate_moves`,
      `_apply_first_improving`, `remove_overlaps`).
   - Rotations pivot on `loop_center(lca.members, x, y)`; translations push the branch radially
     outward from that center by `translate_fractions * loop_radius` (loop_radius = mean distance
     of members to center). Exterior-loop witnesses (branch is None): translate one top-level
     branch along the vector from the OTHER element's centroid, by
     `exterior_translate_steps * median_backbone_step` - the exterior loop has no rotational
     center, so it MUST translate, not rotate (call this out in code comments).
   - Acceptance: apply a candidate only if `check_overlaps(...).num_overlaps` STRICTLY drops and
     all coords `isfinite`; else revert and try the next candidate/branch/witness. Stop at 0
     overlaps, after `config.max_moves` accepted moves, or when no candidate improves any
     remaining witness. Try BOTH implicated branches and BOTH rotation directions (a rotation can
     create a new clash with a third sibling - the strict check reverts it, so the search must
     keep trying other angles/branches; note this in the module docstring).
   - Test (monotone property, the guarantee): on a handful of synthetic dirty layouts AND a
     couple of real dirty structures from `benchmarks/worst_set.json` laid out by
     `EscalatingClearanceEngine`, assert
     `remove_overlaps(...).report_after.num_overlaps <= report_before.num_overlaps` ALWAYS, and
     that a clean input is returned byte-identical (no moves).
   - Test (efficacy, softer): at least one hand-built <=3-overlap case is driven to 0.
   - Verify: ruff/mypy clean, module coverage >=90%, complexity <=10.
   - FAIL if any input's after-count exceeds its before-count (guarantee broken).

5. [ ] **Gate wrapper** (`benchmarks/engines.py`).
   - Add `PostPassEngine` (base = `EscalatingClearanceEngine()`; run post-pass only when base is
     dirty) and register `"postpass"` in `build_engine`.
   - Verify (manual, not a unit test - needs the corpus + ViennaRNA build): from repo root, in
     the `py3` env:
     `python -m benchmarks.hard_gate run --engine postpass --set worst --workers 10`
     then `... --set hard --workers 10`. Compare the printed `_report` block to the frozen
     `escalating_clearance` baseline (clean 235/450 = 52.2%).
   - PASS if clean count RISES materially (target: many of the ~111 near-clean become clean,
     toward the projected ~73% ceiling) with NON-CLEAN never worse on any structure, and runtime
     stays modest (near-clean structures need only a few candidate rechecks). FAIL if any
     structure's witness count increases vs the base engine (monotone guarantee must hold
     end-to-end) or the worst-set run does not finish promptly.

6. [ ] **Docs/exports**: add `structure_tree` and `postpass` public names to
      `rna_draw/layout/__init__.py` only if the pipeline will import them; otherwise keep them
      internal to avoid widening the public API (leanness). Add a one-line note to the memory
      file's progress log is out-of-scope for the coder (planner/human handles memory).

## Watch-outs (addressed above, restated for the coder)
- A rotation can introduce a NEW overlap with a third sibling; the strict `num_overlaps` check
  reverts it. The search therefore MUST iterate over multiple angles and both branches, not stop
  at the first rejected candidate.
- The exterior loop (5'/3' tails, top-level backbone) has no closing pair and no rotational
  center: handle explicitly with translation only.
- Keep it fast: (a) short-circuit entirely when the base layout is already clean; (b) only build
  candidates for branches implicated by an actual witness - never globally re-search; (c) full
  `check_overlaps` per candidate is O(n) via the spatial hash - fine for near-clean structures
  with a handful of candidates. See Risk R1 if large structures are slow.
- `check_overlaps` rejects empty/degenerate input and requires a symmetric pair map; the pair map
  from `get_pairmap_from_secstruct` on a valid pseudoknot-free structure is symmetric. Guard
  n < 2 (return input unchanged).

## Risks & ambiguous decisions (DECIDE with the requester before/while coding)
- **R1 (perf on large dirty structures):** a >10-overlap rRNA (out of scope for cleanup) still
  incurs candidate rechecks if `PostPassEngine` runs the pass on it. Mitigation: cap the pass to
  structures with `report_before.num_overlaps <= POSTPASS_MAX_WITNESSES` (propose 6) and
  short-circuit the deep tail. AMBIGUOUS: exact cap value - propose 6, confirm.
- **R2 (loop center definition):** centroid of loop member nucleotides (proposed) vs the puzzler
  circle center. Centroid needs no engine internals and is engine-agnostic (matches the mandate),
  but a bulged/asymmetric loop's centroid is off-center. Propose centroid; flag for the requester
  if efficacy is weak on real cases.
- **R3 (move parameter sweep):** the `angle_steps_deg` / `translate_fractions` defaults are
  guesses; they should be tuned empirically on `worst_set.json`. Propose the defaults above,
  expect one tuning pass after Step 5.
- **R4 (loop inflation move):** the spec lists inflating a loop radius as an allowed rigid move.
  Proposed to DEFER it from v1 (rotate + translate are simpler and cover most near-clean cases;
  inflation must re-place every loop member + push all child branches, which is more code and
  more failure modes). AMBIGUOUS: include inflation in v1 or defer? Propose defer; confirm.
- **R5 (strict-vs-lateral moves):** the guarantee requires STRICTLY fewer overlaps to accept a
  move. A move that keeps the count equal but reduces total penetration depth could unlock a
  later improving move. Propose strict-only (honors the hard constraint and the never-worse
  guarantee cleanly); note "depth-tie-break lateral moves" as a possible future lever, not v1.
- **R6 (witness representative endpoint):** using the lower `ends` index as each side's
  representative can pick a loop-member nt rather than a branch nt for a `bb`/`pair` capsule that
  straddles a loop. Propose: if the first representative yields `branch is None` on both sides,
  retry with the other endpoint of each capsule before giving up on the witness. Confirm whether
  to include this refinement in v1 or defer.

## Out of scope
- Editing the vendored C resolver, the frozen checker, or `render_rna.py`.
- The deep >10-overlap rRNA tail (constructive engine territory).
- F2 compactness metric; pipeline (`rna_draw/layout/pipeline.py`) integration for production
  rendering (this plan wires the post-pass into the gate only).

---
MACHINE-READABLE SUMMARY
plan_id: post-pass-rigid-local
status: READY_FOR_CODER
new_files: rna_draw/layout/structure_tree.py, rna_draw/layout/postpass.py, tests/test_structure_tree.py, tests/test_postpass.py
edit_files: benchmarks/engines.py
public_entry: rna_draw.layout.postpass.remove_overlaps(x, y, pair_map, config=None) -> PostPassResult
gate_engine: postpass (base = escalating_clearance:1.0,1.25,1.5,1.75,2.0)
guarantee: report_after.num_overlaps <= report_before.num_overlaps for every input (monotone, strict-improve-only)
measure_cmd: python -m benchmarks.hard_gate run --engine postpass --set worst --workers 10 ; then --set hard
baseline_to_beat: clean 235/450 = 52.2% (escalating_clearance), target toward ~73%
open_decisions: R1_cap_value, R4_defer_loop_inflation, R6_endpoint_retry
