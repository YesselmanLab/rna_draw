# M2b(ii) — Compaction: reduce constructive-engine sprawl (readability)

> Handoff plan for py-coder. Self-contained. The **frozen checker
> `rna_draw/overlap.py` MUST NOT be modified** — it is the definitional
> arbiter. All new code follows `~/.claude/standards/python-style.md`
> (<=30-line funcs, <=3 indent, complexity <=10, full type hints + docstrings).

## Goal
Recover the compaction gain that is currently thrown away by an all-or-nothing
whole-structure revert on large many-branch structures, so bbox-area/nt drops
(readability index rises) on the mid/large buckets, WITHOUT ever introducing an
overlap.

---

## Background you must trust (already diagnosed — do not re-derive or re-litigate)

The constructive engine is overlap-free **by construction** (sibling bounding
disks are provably disjoint; see `rna_draw/layout/constructive/envelope.py:13-34`).
`compaction.py` then tightens the sound layout with **tangential-half-width
re-packing + rigid subtree transforms**, each accepted only if a LOCAL
`check_overlaps` on the loop's own index range `[i, j]` passes.

**Why it plateaus at ~21x (the bottleneck — file:line):**
- `compaction.py:452` — `_apply_multiloop_packing` gates a move solely on
  `_local_clean(state, trial_x, trial_y, plan.lo, plan.hi)` where
  `plan.lo, plan.hi == loop.closing_pair == (i, j)`.
- `_local_clean` (`compaction.py:351-373`) extracts and re-indexes ONLY
  `[lo, hi]`. A tangential re-pack **rotates** each child onto a new slot; a
  long thin subtree's axial tip can swing toward a DISTANT sibling branch that
  lives OUTSIDE `[i, j]` (index-distance up to ~375, per the diagnosis). The
  local check is blind to that branch, so it **passes the move anyway**.
- The only thing that catches the resulting cross-branch collision is the
  whole-structure re-check in `engine.py:310` (`_compact_or_keep`). When it
  fails it discards the ENTIRE compacted layout and returns the untouched sound
  layout (`engine.py:312`). Result: the largest, many-top-level-branch
  structures get **NONE** of compaction's gain (all-or-nothing at the
  whole-structure level — see `compaction.py:38-55`).
- ~40% of the residual big-structure collisions are exactly these distant-branch
  cases. "Add more local monotone moves" is a **dead end** — do not plan it.

**Key soundness fact this plan exploits (proven, load-bearing):**
Every branch B was packed into its parent's loop/line using slot half-width
`= envelope.branch_reach(B)` — an ISOTROPIC disk radius centered at B's
attachment point (`envelope.py:178-226`), memoized in
`ReachCache.branch_reach[B.closing_pair]` (`envelope.py:143`). `pack_loop_angles`
/ `pack_line_positions` guarantee those sibling disks are pairwise **disjoint**
(`envelope.py:13-34`). Therefore:

> A cross-branch overlap REQUIRES at least one subtree to protrude outside its
> own sound `branch_reach` disk. If every accepted compaction move keeps its
> moved subtree WITHIN that sound disk, no cross-branch overlap can exist —
> regardless of how far the local check can "see."

This is a *sufficient* condition for cross-branch cleanliness, checkable in
O(subtree) with a single distance loop, using a radius the sound build ALREADY
computed. That is the lever.

---

## Chosen primary lever

**Lever 1 (envelope-aware / global verification), implemented as a per-move
"stay inside your own sound envelope disk" gate added to the existing tangential
compaction.** This converts the all-or-nothing whole-structure revert into
per-move global soundness, so a single offending move is rejected individually
while every other loop's shrink is KEPT.

Why lever 1 over lever 2 (radial-only): lever 1 keeps the *tangential* re-pack,
which is where the large extent reductions live (a long stem's tangential
half-width ~= its width, vs its isotropic disk ~= its length). Lever 2 alone
(re-pack with MEASURED isotropic disks) is provably safe but only modestly
tightens elongated subtrees. Lever 2 is the documented fallback below.

### Move set (UNCHANGED from today)
- Multiloop: tangential-half-width re-pack via `pack_loop_angles`, then rigid
  translate+rotate of each child subtree onto its new slot
  (`_compact_multiloop` / `_apply_multiloop_packing`).
- Exterior: line re-pack (`_compact_exterior_spacing` /
  `_apply_exterior_positions`) — left as-is (its `_local_clean` already scopes
  the WHOLE structure `[0, n-1]`, `compaction.py:524`, so it has no
  distant-branch blindness).

### Acceptance test (CHANGED — this is the whole change)
A multiloop re-pack is applied iff **BOTH**:
1. `_local_clean(state, trial_x, trial_y, i, j)` — unchanged; the exact-scope
   arbiter for WITHIN-`[i,j]` (loop-crowding + descendant) overlaps.
2. `_within_reach(trial_x, trial_y, i, j, attachment, reach)` — NEW; every trial
   point in `[i, j]` lies within `reach` of `attachment`, where
   `attachment = (state.x[branch.start], state.y[branch.start])` and
   `reach = cache.branch_reach[branch.closing_pair]` (the sound isotropic disk
   the branch's siblings were packed against).

`(1) AND (2)` ⟹ the move keeps the WHOLE structure checker-clean: (1) covers
every overlap inside `[i,j]`; (2) keeps the branch's subtree inside its sound
disk, which is disjoint from every sibling disk, so no overlap crosses out of
`[i,j]`. The collapsed stem `[branch.start, i)` is never rewritten by the
multiloop re-pack, so it stays exactly where the sound build (already
in-disk) left it. By induction over the bottom-up traversal the final layout is
clean.

### Why the never-silent-overlap guarantee is preserved
- Per-move: sound by the disjointness proof above (by construction), not by a
  gate that can be fooled.
- Backstop (REQUIRED, keep it): `engine._compact_or_keep` (`engine.py:277-312`)
  still runs the **frozen** `check_overlaps` on the full compacted layout and
  returns the sound layout if it is ever dirty. Envelope-disk containment is a
  *sufficient* condition; the frozen checker remains the definitional arbiter.
  With the containment gate this backstop should never trip — but it stays.
- Monotone: every accepted move strictly shrinks a loop radius
  (`compaction.py:425` gate `new_packing.radius < old_packing.radius` stays),
  so compacted bbox <= sound bbox always; a rejected move changes nothing.

### Interaction with M2b(i) degree-2 straight-continuation (commit c10f5d3a)
No regression by construction: this change does NOT touch the pinned-degree-2
skip (`compaction.py:263-265` still skips `_compact_multiloop` for
`cache.degree2_pinned` loops), so pinned chains stay straight. When a parent
loop of a pinned chain IS compacted, the pinned chain is a rigid subtree inside
`[i,j]` that moves as a unit (translate+rotate) — it stays collinear — and the
new containment gate only *further constrains* acceptance; it can never
re-inflate or re-pack the pinned chain. Radial/global tightening happens AROUND
the straight chain, never through it.

---

## Files

| File | Action | Lines est. | What |
|------|--------|-----------|------|
| `rna_draw/layout/constructive/compaction.py` | edit | +~20 | add `_within_reach` helper; add 2 fields to `_RepackPlan`; thread `branch` into `_compact_multiloop`; add gate clause in `_apply_multiloop_packing` |
| `tests/test_constructive_compaction.py` | edit | +~70 | unit-test `_within_reach`; multi-branch integration test (compacted area < sound & checker-clean & never-dirty) |
| `rna_draw/overlap.py` | **DO NOT TOUCH** | 0 | frozen arbiter |
| `rna_draw/layout/constructive/envelope.py` | **read-only** | 0 | source of `branch_reach` |

---

## Steps (each completable + verifiable in one session)

### Step 1 — add the containment helper
In `compaction.py`, next to `_tangential_half_width` (`compaction.py:287-316`),
add:
```
def _within_reach(
    trial_x: list[float], trial_y: list[float], lo: int, hi: int,
    attachment: Point, reach: float,
) -> bool:
    """Whether every point in [lo, hi] lies within `reach` of `attachment`."""
```
Body: squared-distance loop (`reach_sq = reach * reach`; compare
`dx*dx + dy*dy > reach_sq`, early-return `False`). ~9 lines, complexity ~4.
- Test: `test_within_reach_accepts_contained` / `_rejects_protruding` (pure,
  no engine) — a point exactly at `reach` accepts (use `<=` via `>` reject),
  a point at `reach + eps` rejects.
- Verify: `ruff check` + `mypy` clean.

### Step 2 — carry the sound disk into the repack plan
- `_RepackPlan` (`compaction.py:136-164`): add two fields
  `attachment: Point` and `reach: float` (document them in the dataclass
  docstring: the branch's sound attachment point and its
  `cache.branch_reach` disk radius, i.e. the envelope every sibling was packed
  against).
- `_compact_branch` (`compaction.py:234-265`): change the call at line 265 to
  `_compact_multiloop(state, cache, branch, loop)`.
- `_compact_multiloop` (`compaction.py:405-428`): add `branch: Branch` param.
  Compute `attachment = (x[branch.start], y[branch.start])` and
  `reach = cache.branch_reach.get(branch.closing_pair)`; if `reach is None`
  `return` (defensive — never expected, since every packed branch has a cached
  reach). Pass both into `_RepackPlan(...)` (line 427). Function stays < 30
  lines / complexity <= 10.
- Test: `mypy` clean; existing compaction tests still pass.

### Step 3 — add the gate clause
`_apply_multiloop_packing` (`compaction.py:431-454`): change the accept
condition at line 452 from
```
if _local_clean(state, trial_x, trial_y, plan.lo, plan.hi):
```
to
```
if _local_clean(state, trial_x, trial_y, plan.lo, plan.hi) and _within_reach(
    trial_x, trial_y, plan.lo, plan.hi, plan.attachment, plan.reach
):
```
- Test: `test_never_returns_dirty_layout` (existing invariant) stays green on
  random structures; add `test_multibranch_compacts_and_stays_clean` (Step 4).
- Verify: ruff complexity <=10 on the edited functions.

### Step 4 — targeted regression test (the sprawly case)
Add to `tests/test_constructive_compaction.py`:
- A helper `make_multibranch_exterior(...)` that builds a structure with several
  top-level branches, each a `make_wide_stem_multiloop(degree, stem_depth)`
  (long straight stems = the case the isotropic disk over-estimates most and
  the tangential re-pack rotates hardest — the wholesale-revert trigger).
  Reuse the existing `make_wide_stem_multiloop` (`tests/..._compaction.py:53`)
  and concatenate branches on the exterior.
- `test_multibranch_compacts_below_sound`:
  - build sound layout via `_sound_layout(...)` (already in the test file);
  - build compacted via `ConstructiveEngine().layout(...)` OR the direct
    `compact_layout(...)` path;
  - assert `check_overlaps(compact, ...).passed`;
  - assert `_bbox_area(compact) < _bbox_area(sound)` (the containment gate must
    now KEEP gains a whole-structure revert used to discard);
  - assert `_bbox_area(compact) <= _bbox_area(sound)` also holds for a batch of
    `random_structure(...)` seeds (monotone; never worse).
  - `@pytest.mark.timeout(TIMEOUT)` (hard requirement — pure-Python engine must
    never hang the suite).
- Verify: `pytest -n auto tests/test_constructive_compaction.py` green; overall
  suite coverage >= 90% (new helper is exercised by both a unit test and the
  integration test).

### Step 5 — benchmark the readability delta (measurement, not code)
Run BEFORE (stash the edit or use `git stash`) and AFTER:
- `python -m benchmarks.quality_metrics 200 10` — record the
  `readability_index` and `area_per_nt_norm` median/p90 for the `600-1200` and
  `>1200` buckets, plus the HEADLINE index. AFTER must show
  `readability_index` median UP and `area_per_nt_norm` median DOWN on `>1200`
  (and ideally `600-1200`); `<300`/`300-600` must NOT regress materially.
- `python -m benchmarks.hard_gate run --engine constructive --workers 10`
  (engine is registered — `benchmarks/engines.py:139`). Assert: **0 dirty**
  (drawn-but-overlapping) and the reject/error count does **NOT increase**
  (the ~11 residual errors are `_MAX_REACH` bails, unaffected by compaction).
- Record both numbers in the PR/commit message.

---

## Style notes
- `_within_reach`: trivial squared-distance loop, well under limits.
- `_compact_multiloop` gains ~4 lines (was 24) — still < 30, complexity < 10.
- `_apply_multiloop_packing`: only the accept condition changes; no new branch
  nesting beyond the existing `if`.
- `_RepackPlan`: +2 dataclass fields, docstring updated.
- No new dependencies. No mocking needed (pure geometry + the real frozen
  checker). No changes to `overlap.py`, `envelope.py`, or `engine.py` logic
  (the `_compact_or_keep` backstop stays exactly as-is).

---

## Fallback lever (only if Step 5 shows < 10% readability gain on `>1200`)

**Lever 2 — measured-isotropic-disk re-pack (gate-free, provably clean).**
Replace the tangential half-width in `_multiloop_half_widths`
(`compaction.py:376-402`) with each child's **measured isotropic disk radius**
`r_i = max over k in [child.start, child.end] of dist(child_attachment, point_k)`.
Re-pack with `pack_loop_angles(r_i, ...)`. Because these are TRUE isotropic
disks measured from clean coords (r_i <= sound `branch_reach`), the
`pack_loop_angles` disjointness proof holds BY CONSTRUCTION and the result is
rotation-invariant — **no checker gate needed** for sibling disjointness, and
subtrees provably stay inside their sound disks (cross-branch clean too). This
tightens less than tangential (a long stem's disk ~= its length) but is
unconditionally safe and needs no per-move check. It can also be applied as a
safe FLOOR beneath lever 1. Keep the frozen backstop regardless.

**Refinement within lever 1 (only if Step 5 shows a small-bucket regression):**
the strict containment gate can false-reject a move that protrudes into an
empty region. If `<300`/`300-600` `area_per_nt_norm` regresses, change the gate
to accept when `_within_reach(...)` OR a bounded whole-structure `_local_clean`
on `[0, n-1]` passes — but only invoke that fallback check when containment
fails, and only while under the existing `COMPACTION_TIME_BUDGET_S`
(`compaction.py:105`), so cost stays bounded (the prior "global blend" cost
10-15x wall-clock for <2% — do NOT run an unconditional per-move global check).

---

## Verification summary (acceptance gates)
- `pytest -n auto` green, coverage >= 90%, `compaction.py` new lines covered.
- `benchmarks/hard_gate.py run --engine constructive`: **0 dirty**, rejects not
  increased.
- `benchmarks/quality_metrics.py`: `readability_index` median **up** and
  `area_per_nt_norm` median **down** on the `>1200` (target) and `600-1200`
  buckets; small buckets not materially worse.
- ruff/mypy clean.

## Risks (this is the research-risk milestone — explicit)
- **R1 (primary risk): the containment gate rejects too many big-structure
  moves** — if on large structures MOST tangential moves protrude (not just the
  ~40% distant ones), containment rejects them and the large bucket barely
  improves (degenerates toward today's wholesale-revert result, just per-move).
  Detection: Step 5 `>1200` delta.
- **R2: false-rejects mildly regress currently-passing small structures** (a
  protrude-into-empty move that used to be kept). Mitigation: the lever-1
  refinement above. Detection: Step 5 small-bucket `area_per_nt_norm`.
- **R3: lever 2 (fallback) only modestly reduces extent** on elongated subtrees
  (isotropic disk ~= length). Accept as a safe-but-small win if lever 1 stalls.

## STOP / decision criterion (quantified against the harness)
- **SHIP** iff on `benchmarks/quality_metrics.py` the `>1200` bucket
  `readability_index` median improves by **>= 15%** (and `area_per_nt_norm`
  median drops correspondingly), `600-1200` improves by **>= 10%**, with
  **0 dirty** and no increase in `hard_gate` rejects and no material small-bucket
  regression.
- **If `>1200` improves < 10%:** it is NOT worth shipping the tangential-gate
  change on its own. Fall back to lever 2 (gate-free measured-isotropic-disk
  re-pack) for its guaranteed small win; if that too is < 10%, STOP and leave
  compaction as-is. The constructive engine remains a **guaranteed
  overlap-free FLOOR** either way, and the compact production primary remains
  the puzzler-derived core — this milestone is deep-tail readability polish, not
  correctness, so a null result is an acceptable, documented outcome.

---

## PLAN-CRITIC CORRECTIONS (BLOCKING — apply these; supersede the original _within_reach spec)

**B1 (blocking): `_within_reach` must subtract the RHO inflation margin.** `branch_reach` bounds the
RHO-INFLATED primitives, not bare centers (envelope.py:186-215, disjointness argument envelope.py:29-34;
RHO_MARGIN = 17.5 = NODE_R(10) + max halfwidth(7.5), envelope.py:46-51). Checking bare centers `x[k],y[k] <=
branch_reach` lets a center sit at the disk boundary so its inflated primitive pokes ~17.5 past the
proven-disjoint disk; two near-tangent siblings both compacted outward can overlap by up to ~2*RHO_MARGIN (~35),
while pack_loop_angles leaves only ~1-2 units slack. The frozen checker catches it, but `_compact_or_keep`
reverts WHOLESALE (engine.py:312) → a single false-accept discards the ENTIRE compacted layout → ZERO gain on
the >1200 target bucket (a silent null misattributed to R1). FIX: `reach = branch_reach[branch.closing_pair] -
RHO_MARGIN * margin_scale`, clamped `>= 0`. The sound layout's own centers already satisfy this (they are
<= branch_reach - inflation by construction), so it never rejects a sound-consistent position — it only bounds
how far compaction may push a center outward. Use the same margin_scale semantics the engine uses; if unsure use
scale=1.0 (RHO_MARGIN) as the safe default.

**C1 (should): instrument wholesale-revert count.** In the quality_metrics/verification step, count how many
structures hit the wholesale revert (`_compact_or_keep` returning the sound layout unchanged) BEFORE vs AFTER the
change — so a "no gain" result can be correctly attributed (false-accept→revert vs over-reject) and the STOP/
fallback-to-lever-2 branch isn't taken for the wrong reason.

**C2 (should): make the regression test guard THIS mechanism.** `test_multibranch_compacts_below_sound` must
also assert the constructed multibranch case yields `area == sound` (no compaction, i.e. wholesale-reverted)
WITHOUT the containment gate change — so the test proves the new gate is what unlocks the compaction, not
generic compaction that would pass regardless.

**Resolved (no action):** loose/quadratic branch_reach after M2b(i) is NOT unsound (pack_loop_angles used the
same loose value as the sibling slot half-width, so disks stay self-consistently disjoint); the disk-slides-into-
sibling worry is unfounded (bottom-up traversal fixes disk centers during sibling processing, branch.start ==
closing_pair[0] == disk center); frozen checker remains the definitional arbiter, false-accept reverts never
returns dirty. Apply B1 and this plan is APPROVED-equivalent.
