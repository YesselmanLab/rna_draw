# Plan: Pseudoknot Layout Support (Milestone M3)

Status: PROPOSED — awaiting human greenlight. NO CODE until approved.
Repo: `/Users/jyesselman2/local/code/python/developing/rna_draw` (branch `modernize-nonoverlap-layout`).
This is the project's #1 MUST-HAVE feature; pseudoknots are currently entirely unhandled.

---

## Goal
Give pseudoknotted structures a checker-clean, conventional-looking layout (nested tree +
in-plane crossing helices where possible, routed non-overlapping lines otherwise), integrated
as a real pipeline tier, so pseudoknotted input is NO LONGER dropped to a bare flagged circle
with all base pairs deleted — while preserving the honest never-silent-overlap contract.

---

## Current state (investigation, file:line-anchored)

### How pseudoknots are handled TODAY (they are not)
- `rna_draw/layout/base.py:104` `is_pseudoknot_free(secstruct)` returns `False` for ANY
  character outside `"()."` (const `PSEUDOKNOT_BRACKETS = "()."` at `base.py:19`) or unbalanced
  `()`. So `[]{}<>` always classify as "not pk-free".
- `rna_draw/layout/pipeline.py:173` `_try_primary` short-circuits `if not is_pseudoknot_free(...)
  : return None`. `_try_constructive_fallback` (`pipeline.py:241`) calls the same guard via
  `_try_primary`, so it also returns `None`. Result: EVERY pseudoknot falls through
  `layout_guaranteed` (`pipeline.py:148-155`) to `_fallback_result` (`pipeline.py:249`).
- `rna_draw/layout/fallback.py:69-71`: `SafeFallbackEngine.layout` sets `pair_map = [-1]*n` for
  non-pk-free input — **every base pair is zeroed**, so a pseudoknot renders as a bare circle of
  unpaired dots with NO connectors at all. `layout_guaranteed` marks it `flagged=True`
  (`pipeline.py:268`), so it is "never claimed clean," but it is also visually useless.
- `rna_draw/layout/structure_tree.py` (`build_structure_tree`, `:156`) assumes a well-nested
  pair_map (module docstring `:10-14`); it is fed only pk-free maps today. It operates on a
  `pair_map` (not a string), so it is directly reusable on our extracted nested subset.

### Parsing
- `rna_draw/render_rna.py:19` `get_pairmap_from_secstruct` parses ONLY `(`/`)` (`:38-46`); it
  silently ignores `[]{}<>` (treats them as unpaired). For a bpRNA pk structure it returns the
  `()`-only map with NO error (the `()` alone are balanced, so `len(pair_stack)==len(end_stack)`
  at `:47` holds, 0==0). It does NOT parse the crossing brackets. **We must NOT change this
  frozen function** — the pseudoknot path uses a NEW multi-bracket parser. `get_pairmap...` stays
  the arbiter-of-record for the nested `()`-only view everywhere else.
- `benchmarks/hard_gate.py:63` `parse_dbn` reads a bpRNA `.dbn` as `(sequence, structure)`; it
  accepts `.()[]{}<>anAB` (`:78`) and currently SKIPS pseudoknots at selection time
  (`hard_gate.py:106` `if not is_pseudoknot_free(struct): continue`). The corpus DOES encode
  pseudoknots with `[]{}<>`.

### The frozen checker (rna_draw/overlap.py + geometry.py + spatial_hash.py) — DO NOT modify
- `check_overlaps(x, y, pair_map, params)` (`overlap.py:409`) builds disks (`build_disks`),
  backbone capsules (`build_backbone_capsules`), and one pair capsule PER pair in `pair_map`
  (`build_pair_capsules`, `overlap.py:164`), then reports every non-excluded overlap.
- CRITICAL FINDING: the checker already validates crossing pairs. A pair capsule is built for
  ANY `(i,j)` with `pair_map[i]==j` — nesting is never assumed. `is_excluded` (`overlap.py:219`)
  excludes only backbone-adjacent disks, base-paired-partner disks (`pair_map[i]==j`), and
  capsules sharing a nucleotide endpoint. So a crossing pair capsule IS checked against every
  other primitive it does not share an endpoint with. `_validate_inputs` (`overlap.py:300`)
  requires `pair_map` symmetric and one-partner-per-index — a crossing matching satisfies this.
  => **To validate an in-plane straight crossing helix we simply add its pairs to `pair_map` and
  call `check_overlaps` UNCHANGED.**
- The checker models a pair connector ONLY as a STRAIGHT capsule between the two nucleotides'
  disk centers. A "routed line from a distance" (a bowed polyline) is NOT expressible as a single
  straight `pair_map` entry. => The PK-A routed-line fallback is validated by REUSING the public
  geometry predicates `capsule_capsule_overlap` (`geometry.py:270`), `disk_capsule_overlap`
  (`geometry.py:251`), and the primitive list from `build_primitives` (`overlap.py:194`) — i.e.
  we build extra `Capsule` primitives for the polyline segments and test them against the base
  primitives with the SAME math `check_overlaps` uses. `check_overlaps`'s own semantics are never
  touched; we only call its already-public building blocks.

### The nested layout engines we reuse
- `ConstructiveEngine.layout(secstruct)` (`constructive/engine.py:188`) is clean-by-construction
  for ANY pk-free structure up to 4000 nt (raises `EngineError` otherwise); it internally builds
  `build_structure_tree(pair_map)` from a `()`-only string. `production_engine()` /
  `default_engine()` (`pipeline.py:65`) is the compact primary. Both take a dot-bracket STRING.
  => The nested subset is fed back in as a reconstructed `()`-only dot-bracket string (Phase 1),
  so we get the whole existing checker-gated tree machinery for free.

### Corpus facts (measured now, not claimed)
- `/Users/jyesselman2/Downloads/dbnFiles`: 102,318 `.dbn` files. Random 2,998-sample: **20.7%
  pseudoknotted** (confirms the ~21% figure), using ALL THREE extra bracket types `[] {} <>`.
- Crossing complexity (316 pk structures, stems = maximal stacked-pair runs, "crossing" =
  chord-crossing i<k<j<l): crossing-stem LENGTHS median 3 bp, p90 6 bp (SHORT helices — good for
  in-plane placement). **Minimum stems to remove to reach nested (greedy):** median **3**,
  p90 **4**, max **7**; ≤2 removed for 42%, ≤4 for **92.7%**, ≤6 for **99.4%**. bpRNA's own page
  assignment (pk-bracket-only stems) tracks this: median 3, p90 4. => The crossing number is
  TINY; exact extraction is cheap and the escalation set is small.

---

## The locked design, made concrete

Per-structure checker-gated escalation:

1. **Phase 1 — extract the maximum-nested subset.** Parse ALL pairs across `()[]{}<>`. Group into
   stems. Build the stem-crossing conflict graph (a circle graph). Solve **Maximum Weight
   Independent Set** (weight = bp count) = the retained nested subset (a tree the existing engine
   draws conventionally); the removed stems are the crossing pairs.
2. **Phase 2 — lay out the nested subset with the existing pipeline**, optionally BIASED so
   crossing partners land near each other (minimize sum of crossing-endpoint distances).
3. **Phase 3 — place crossing pairs**, per pair/stem: PK-B in-plane straight helix first
   (checker-clean via augmented `pair_map`), else PK-A routed non-overlapping line
   (geometry-predicate validated). Escalation is per crossing stem.
4. **Phase 4 — integrate as a real pipeline tier** so pseudoknots get a checker-clean
   conventional layout, drawn by the renderer, never a silent overlap.

KEY GEOMETRIC DECISION (confirm with human): **the crossing nucleotides are NOT re-placed.** Every
nucleotide is placed exactly once by the nested layout (crossing nts appear there as unpaired loop
members, since their pairing was removed). A crossing pair is then an ADDITIONAL connector between
two already-placed nucleotides. "PK-B in-plane straight helix" therefore means: the straight pair
connector(s) between the existing (proximity-biased) endpoint positions are checker-clean and, when
the two strands were pulled near-and-parallel by Phase 2, read as a conventional short helix. This
keeps the frozen checker usable directly (augment `pair_map`, call `check_overlaps`) and avoids
disrupting the proven nested layout. The more aggressive alternative — physically pulling crossing
strands out of their loops into fresh ladder geometry — is OUT OF SCOPE for M3 (flagged as optional
Phase 3b upside; it would force re-validating the whole nested layout and reopen the constructive
engine's soundness questions). The line-fallback (PK-A) is always available as the floor, so PK-B
being conservative never risks a silent overlap.

---

## Design (new modules, keep each 200-300 lines)

New subpackage `rna_draw/layout/pseudoknot/`:

- `parsing.py` (~120) — `parse_all_pairs(secstruct) -> list[tuple[int,int]]` (per-bracket-type
  stacks over `()[]{}<>`), `group_stems(pairs) -> list[Stem]` (maximal stacked runs;
  `Stem = (i, j, length)`), `nested_secstruct(n, nested_pairs) -> str` (emit a `()`-only
  dot-bracket string from the retained pair set for feeding the existing engines).
- `extraction.py` (~150) — `stems_cross(a, b) -> bool`; `max_nested_subset(stems) ->
  tuple[list[Stem], list[Stem]]` returning `(retained, crossing)`. Algorithm: MWIS on the
  circle/conflict graph. Exact when the number of crossing-INVOLVED stems ≤ `EXACT_COVER_LIMIT`
  (e.g. 22) via branch-and-bound/bitmask over just those stems (all crossing-free stems are always
  retained); else greedy "remove max-degree (tie: shortest) stem until nested". Cite: Gavril,
  "Algorithms for a maximum clique and a maximum independent set of a circle graph" (1973) for the
  polynomial guarantee; the exact-small-cover shortcut is what actually runs (data: cover ≤7).
- `placement.py` (~220, watch the 300 cap) — the escalation. Types: `CrossingHelix(pairs:
  list[tuple[int,int]])` (PK-B, straight, added to `pair_map`); `RoutedLine(i, j, polyline:
  list[Point])` (PK-A). `place_crossings(x, y, base_pair_map, crossing_stems, params) ->
  PlacementResult(pk_b_pairs, pk_a_lines, unplaced)`. Per crossing stem: try PK-B
  (`_try_in_plane`, augment `pair_map`, `check_overlaps` clean?) → else PK-A (`_route_line`,
  outward-bowed polyline search) → else record unplaced (nested layout still clean; flagged).
- `validate.py` (~120) — `polyline_is_clean(polyline, half_width, base_primitives,
  committed_lines, endpoints) -> bool`: build `Capsule`s for each polyline segment, test vs
  `base_primitives` (from `build_primitives`) and previously-committed PK-A/PK-B capsules using
  `capsule_capsule_overlap`/`disk_capsule_overlap`, honoring shared-endpoint exclusion exactly as
  `overlap.is_excluded` does. This is the ONLY place PK-A geometry is judged; it reuses frozen
  math, never edits it.
- `engine.py` (~150) — orchestrator `layout_pseudoknot(secstruct, params) -> PseudoknotLayout`
  tying Phases 1-3 together (parse → extract → nested layout via existing pipeline helper → place
  crossings → assemble). Returns coords + PK-B pairs (already folded into a returned augmented
  `pair_map`) + PK-A lines + unplaced list + the final `check_overlaps` report on the augmented
  `pair_map`.
- (Phase 2b, OPTIONAL) `proximity.py` (~150) — reflection DP: each branch may be mirrored across
  its stem axis; choose mirrors to minimize `sum over crossing pairs (i,j) of dist(pos[i],
  pos[j])`, re-verify with `check_overlaps`. Ships behind a flag; the cheap path (no bias) ships
  first.

Extend existing files (minimal, contained):
- `base.py` `LayoutResult` (`:58`) — add optional fields `crossing_pairs: list[tuple[int,int]] =
  []` (PK-B straight helices, folded into `report`'s pair_map view) and `crossing_lines:
  list[RoutedLine] = []` (PK-A polylines the renderer must draw). Default empty so every existing
  construction is unchanged. Document the extended honest contract.
- `pipeline.py` — new tier `_try_pseudoknot(secstruct, params)` called from `layout_guaranteed`
  BEFORE `_fallback_result`, taken only when `not is_pseudoknot_free(secstruct)`.
- Renderer wiring: `draw.py` `__render` (`:102-135`) must draw pairs + crossing lines from the
  `LayoutResult`, not from `get_pairmap_from_secstruct(ss)` (`draw.py:105`, which sees only `()`);
  `render_rna.RNARenderer.draw` (`render_rna.py:315`) gains a code path to stroke `RoutedLine`
  polylines (reuse the existing `ConnectionPatch`/line drawing; the crossing straight pairs draw
  through the existing `pairs` loop `render_rna.py:324-343`).

---

## Phases (each independently shippable + checker-gated)

### Phase 1 — parse + max-nested extraction  [effort: LOW-MED, risk: LOW]
Deliver `parsing.py` + `extraction.py`.
- Steps:
  1. [ ] `parse_all_pairs` (multi-bracket stacks) + `group_stems`.
     - Test: on a hand H-type `((([[[)))]]]`, returns 6 pairs / 2 stems; on nested `((()))` returns
       1 stem, no crossings.
  2. [ ] `stems_cross` + `max_nested_subset` (exact-small + greedy).
     - Test: retained subset is provably nested (feed its reconstructed `()`-string to
       `is_pseudoknot_free` → True) and crossing set is minimal on ≥50 real corpus pk structures
       (removed count == independent greedy oracle, and ≤ measured p90=4 for ≥92%).
  3. [ ] `nested_secstruct(n, retained_pairs)` round-trips through `get_pairmap_from_secstruct`.
     - Test: `get_pairmap_from_secstruct(nested_secstruct(...))` equals the retained pair_map.
- Output: the nested tree the existing engine can lay out + the crossing stem list.

### Phase 2 — nested layout (existing pipeline), proximity-aware  [effort: LOW (2a) / MED (2b),
                                                                    risk: LOW (2a) / MED-HIGH (2b)]
- Phase 2a (SHIP FIRST): reconstruct the nested `()`-string, run it through the EXISTING
  `_try_primary`/`_try_constructive_fallback` machinery (reuse, do not duplicate) to get `(x, y)`
  for all nts + the base clean report. No biasing. Compute and record the proximity objective
  `sum dist(pos[i], pos[j])` over crossing pairs as a metric.
  - Test: nested layout of a pk structure is checker-clean at some adaptive radius; all n nts get
    coordinates.
- Phase 2b (OPTIONAL upside): reflection DP in `proximity.py` minimizing the crossing-distance
  objective, re-verified by `check_overlaps` (accept a mirror set only if still clean). Levers are
  discrete per-branch mirror flips (backbone order around a loop is fixed, so reordering is not
  available; mirroring a subtree across its stem axis is the free, validity-preserving move).
  - Test: objective is monotone non-increasing vs 2a on a labeled set; layout stays clean.
  - RISK/STOP: if mirroring interacts badly with the constructive engine's own placement (the
    memory notes a compaction "deep rotations redirect content past local checks" floor), keep 2a
    as the shipped default and treat 2b as best-effort (accept only checker-clean, never-worse).

### Phase 3 — crossing placement: PK-B in-plane, PK-A line fallback  [effort: MED-HIGH, risk: MED]
Deliver `placement.py` + `validate.py`.
- PK-B (`_try_in_plane`): for a crossing stem, add its pairs to the current augmented `pair_map`
  and call `check_overlaps` UNCHANGED. If still clean → commit as `CrossingHelix` (in-plane straight
  helix, high fidelity, conventional). Geometry: the stem's nts already sit at their nested-layout
  positions; the drawn rungs are straight capsules between them (short + parallel when Phase 2
  pulled the strands together). No nucleotide is moved.
- PK-A (`_route_line`): when PK-B is dirty, route a NON-overlapping polyline from i to j.
  Concretely: a symmetric outward-bowed arc (quadratic Bezier sampled into K segments, or a
  3-segment "elbow out and back") whose control point is displaced from the i-j midpoint AWAY from
  the layout centroid; increase the bow magnitude over a bounded ladder until
  `validate.polyline_is_clean` passes against `build_primitives` output + all already-committed
  crossing capsules. Guaranteed to clear (a large enough bow routes entirely outside the bounding
  box). Commit as `RoutedLine`; each subsequent crossing element must also avoid the committed ones
  (incremental).
  - FLAG (>30-line risk): `_route_line`'s bow-ladder search loop and `place_crossings`'s per-stem
    escalation may exceed 30 lines / complexity 10; split into `_bow_candidate(mag)` +
    `_first_clean_bow(...)` helpers to stay within the style budget.
- Escalation order per crossing stem: PK-B → PK-A → (only if PK-A's whole bounded ladder fails,
  which should be unreachable for the outward route) record `unplaced` and flag; the nested layout
  is still returned clean. Never a silent overlap.
- Tests: (a) an H-type pseudoknot where PK-B is clean → returns a `CrossingHelix`, 0 lines;
  (b) a kissing-loop case forcing PK-A → returns a clean `RoutedLine`, `polyline_is_clean` True,
  and `check_overlaps` on the base+PK-B pairs still clean; (c) a nested-inside-pseudoknot case;
  (d) adversarial: two crossing stems whose naive straight chords would overlap each other → both
  cannot be PK-B; at least one becomes a PK-A line that avoids the other (validated).

### Phase 4 — pipeline + renderer integration  [effort: MED, risk: MED]
- `pipeline._try_pseudoknot(secstruct, params)`: guarded by `not is_pseudoknot_free`; runs
  `engine.layout_pseudoknot`; builds a `LayoutResult` with `engine_name="pseudoknot"`,
  `report` = `check_overlaps` on the base+PK-B augmented `pair_map`, `crossing_pairs` = PK-B pairs,
  `crossing_lines` = PK-A lines, and `node_r` = the adaptive radius used. Insert its call in
  `layout_guaranteed` (`pipeline.py:148-155`) between the constructive tier and `_fallback_result`.
- CONTRACT (confirm with human): set `flagged=False` iff the layout is fully conventional — the
  augmented-`pair_map` `check_overlaps` passes AND there are zero PK-A lines AND zero unplaced
  (every crossing pair became an in-plane helix). Set `flagged=True` if any PK-A line or unplaced
  crossing exists (still checker-clean for what is drawn; the flag + fields tell the whole truth).
  Either way, NEVER a silent overlap. If `layout_pseudoknot` itself raises `EngineError` (e.g. the
  nested subset exceeds the constructive `_MAX_NUCLEOTIDES=4000` guard, `constructive/engine.py:83`),
  fall through to the existing `_fallback_result` circle (today's behavior) — a strict improvement
  only where we can do better.
- Renderer: `draw.py:__render` reads pairs from `result` (PK-B included) and passes
  `result.crossing_lines` to `RNARenderer.draw`; `render_rna.draw` strokes each `RoutedLine`
  polyline (reuse the `ConnectionPatch`/line path). The existing `get_pairmap_from_secstruct(ss)`
  call at `draw.py:105` stays for the non-pk path; the pk path uses the result's fields.
  - FLAG: `draw.py:__render` already borders the 30-line guideline; extract a small
    `_draw_pairs_and_lines(...)` helper.
- Test: end-to-end `rna_draw.draw(ss=<H-type pk>)` produces a PNG, the `LayoutResult` is clean,
  crossing connectors are present (regression vs today's all-pairs-deleted circle).

### Verification / benchmark  [effort: MED, risk: LOW]
- New `benchmarks/pseudoknot_gate.py` (mirror `hard_gate.py`'s process-per-structure hard-kill
  harness, `hard_gate.py:196`): select the pseudoknotted subset of the corpus (invert the
  `hard_gate.py:106` skip) into a frozen `pseudoknot_set.json`; run `layout_pseudoknot` and report:
  - clean %, **0 silent overlaps** (the pass/fail gate),
  - PK-specific metrics: **% crossing stems placed as in-plane PK-B helices vs PK-A lines**, **mean
    PK-A polyline length**, mean crossing-endpoint distance (the Phase 2 objective),
  - readability via `benchmarks/quality_metrics.py:compute_readability` (`:55`) on the augmented
    layout.
- Focused unit tests (new `tests/test_pseudoknot_*.py`): simple H-type pseudoknot; kissing loops
  (two hairpin loops cross-pairing); a nested-inside-pseudoknot; the adversarial two-crossing case.
- Regression: assert a pseudoknot no longer routes to the bare `SafeFallbackEngine` circle (i.e.
  `_try_pseudoknot` returns non-None for a placeable pk), and that all existing 990+ tests stay
  green (LayoutResult's new fields default empty).

---

## How the frozen checker validates crossing elements (summary)
- PK-B in-plane helix: add its pairs to `pair_map`, call `check_overlaps` UNCHANGED — it already
  builds and validates crossing pair capsules (`overlap.py:164`, `:219`, `:409`). Clean ⇒ accept.
- PK-A routed line: build `Capsule` primitives for the polyline segments and test them against
  `build_primitives(...)` output + committed crossing capsules using `capsule_capsule_overlap`
  (`geometry.py:270`) / `disk_capsule_overlap` (`geometry.py:251`) with the same shared-endpoint
  exclusion as `overlap.is_excluded` (`overlap.py:219`). `check_overlaps` semantics are untouched;
  only its public building blocks are reused.

## Chosen max-nested algorithm (summary)
MWIS on the stem-crossing circle graph, weight = bp count. Exact by branch-and-bound/bitmask over
the crossing-involved stems (cover ≤7 in 99% of the corpus, ≤22 admits exact); greedy max-degree
removal as the fallback for any pathological large cover. Retained = nested tree; removed =
crossing set. Cite Gavril (1973) for the polynomial guarantee.

## How proximity is biased (summary)
Objective = minimize `sum over crossing pairs (i,j) of dist(pos[i], pos[j])`. Ship Phase 2a
UNBIASED first (the PK-A line floor makes it correct regardless). Phase 2b (optional) adds a
per-branch reflection (subtree-mirror) DP that only accepts checker-clean, never-worse mirror sets
— shortening crossing helices/lines and raising the PK-B hit rate.

## PK-B → PK-A escalation mechanism (summary)
Per crossing stem: augment `pair_map` + `check_overlaps` clean ⇒ PK-B in-plane straight helix
(nucleotides unmoved); else route an outward-bowed polyline over a bounded magnitude ladder until
`validate.polyline_is_clean` ⇒ PK-A line; else (should be unreachable) record unplaced + flag. The
nested layout is always a real clean tree, so the worst case is a clean nested layout with a flagged
crossing — never a silent overlap. Line-overlay is the guaranteed floor.

---

## Corpus pseudoknot count
102,318 `.dbn` files; **~20.7% pseudoknotted** (2,998-file sample), all via `[] {} <>`. Crossing
number is tiny: minimum stems removed median 3 / p90 4 / max 7; crossing helices short (median 3 bp).

## Per-phase effort / risk
| Phase | Effort | Risk | Notes |
|-------|--------|------|-------|
| 1 parse + extraction | LOW-MED | LOW | Well-defined, cheap (tiny crossing number), fully unit-testable. |
| 2a nested layout (no bias) | LOW | LOW | Reuses existing checker-gated engines; ships a working pk renderer. |
| 2b proximity bias (reflection DP) | MED | MED-HIGH | Optional; may fight constructive placement — accept only never-worse. |
| 3 crossing placement (PK-B/PK-A) | MED-HIGH | MED | PK-B ~free via check_overlaps; PK-A routing robustness is the crux (bounded outward bow is the floor). |
| 4 pipeline + renderer integration | MED | MED | Touches LayoutResult contract + draw.py rendering; contained, default-empty fields keep back-compat. |
| Verification / benchmark | MED | LOW | New pk gate + focused tests + regression. |

## Risks + STOP criteria
- Phase 3 in-plane (PK-B) staying clean-by-construction is the hardest: without Phase 2b bias the
  PK-B hit rate may be near-zero and most crossings become PK-A lines. That is ACCEPTABLE — PK-A is
  a clean, non-overlapping floor; the drawing is honest and never silently overlaps. STOP only if
  PK-A routing itself cannot clear within its bounded ladder on dense rRNA pseudoknots; mitigation =
  record `unplaced` + flag (nested layout still clean), never silent.
- Phase 2b proximity bias may conflict with the nested layout's own constraints (constructive
  soundness floor noted in project memory). Mitigation: 2a is the shipped default; 2b is
  accept-only-if-checker-clean-and-never-worse.
- Nested subset > 4000 nt hits the constructive `_MAX_NUCLEOTIDES` guard (`constructive/engine.py:83`)
  → fall through to today's circle fallback (no regression).
- STYLE watch: `placement._route_line`, `placement.place_crossings`, and `draw.__render` are the
  functions most likely to exceed the 30-line / complexity-10 budget — split as noted per phase.

## Style notes (per `~/.claude/standards/python-style.md`)
- Every new module ≤300 lines; split `placement.py` helpers if it grows past ~250.
- Full type hints + docstrings on all public functions; `Stem`, `CrossingHelix`, `RoutedLine`,
  `PlacementResult`, `PseudoknotLayout` as frozen dataclasses.
- ruff/mypy clean; new code ≥90% coverage; the frozen `overlap.py`/`geometry.py`/`spatial_hash.py`
  and `render_rna.get_pairmap_from_secstruct` are READ-ONLY (reuse, never edit their semantics).
