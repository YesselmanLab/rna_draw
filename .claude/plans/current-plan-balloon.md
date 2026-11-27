# Balloon Readability — Diagnosis + Proposal (large sparse rRNA)

Status: **PROPOSAL for human greenlight. No code written. Do NOT commit.**
Frozen: `rna_draw/overlap.py` (the checker) and `benchmarks/hard_set.json` are READ-ONLY.

---

## 1. The pinned mechanism (verified, not hypothesized)

The "balloon" is **one internal single-stranded loop drawn as a full circle** — NOT the
exterior loop, NOT a resolver failure, NOT the post-pass.

Measured on `bpRNA_CRW_54662` (n=2609) and `_54656` (n=2600), pipeline coords, per-loop
bounding radius (centroid → farthest member):

| loop | closing pair | members | branches | radius |
|------|--------------|---------|----------|--------|
| **DOMINANT** | pair(700, 2444) | **1745** | **0** | **5557** |
| exterior | None (straight) | 109 | 6 | (drawn as a line) |
| next largest | pair(533, 677) | 145 | 0 | 464 |

The dominant loop's radius **5557 ≈ members·PRIMARY_SPACE / 2π = 1745·20/6.28 = 5556**.
That is exactly puzzler sizing a loop circle so all its members fit on the ring at backbone
spacing. Diameter ≈ 11 100 = the whole 11 474×11 252 bbox. Every real helix (117 bp) sits as
a small branch on the exterior line at the bottom and is dwarfed.

**Why the loop is huge — it is the honest geometry of the input, not a bug:**
- `bpRNA_CRW_54662` has **117 bp / 2609 nt = 91% unpaired**. Paired nts cluster in decile
  0–2 (5' domain) and decile 9 (3' domain); deciles 3–8 are **one contiguous unpaired run of
  1743 nt**. A single long-range pair (700,2444) closes that run into a hairpin loop of 1743
  single-stranded members. `_54656`: same shape, run=1854. No pseudoknots involved
  (structure is pure `.()`, so this is NOT a bracket-stripping artifact).
- A circle is the minimum-radius *simple closed curve* for N equally spaced points, so puzzler
  cannot draw this loop smaller **while it stays a circle**. Radius is forced by member count.

**Ruled out (with evidence):**
- **Exterior loop hypothesis — NO.** The exterior is drawn as a straight horizontal backbone
  at `EXTERIOR_Y` (`src/vienna_layout/vendor/RNApuzzler/includes/coordinates.inc:313`,
  `x[0]=y[0]=EXTERIOR_Y`), span_y=0. It is the 109-member line at the bottom, not the balloon.
- **Post-pass hypothesis — NO.** Raw puzzler bbox 14342×14064; full pipeline bbox 11474×11252.
  `rna_draw/layout/production.py`'s clearance-escalation + loop-inflation **shrinks** it ~20–30%.
  The balloon originates in raw puzzler.
- **Resolver failure — NO.** The layout is checker-CLEAN and `flagged=False`; it routes through
  the production PRIMARY tier (`pipeline._try_primary`) and never reaches the constructive fallback.
- **A puzzler option to fix it — NONE EXISTS.** Options are `drawArcs`, `checkExteriorIntersections`,
  `allow_flipping`, `max_config_changes`, `clearance` (see `plot_coords_puzzler_opts`,
  `src/vienna_layout/bindings.cpp:198`). Only the *exterior* loop has straight-line handling; there
  is no option to serpentine or straighten an *interior* loop. (Honest negative — confirmed in the
  vendored source.)

**Scope of the class:** scanning `benchmarks/hard_set.json` (450 structures) for a dominant
single-stranded run >35% of length and >200 nt: **12/450** match (RFAM_22006 frac 0.78, CRW_54682
frac 0.74, CRW_54654 0.71, …). It is a real but **niche** class — the sparse-structure adversarial
tail. Prior QC (memory) shows the general/real-world corpus renders 97–100% fine; this class is
essentially absent there.

---

## 2. Readability assessment (honest framing)

- `readability_index` (`benchmarks/quality_metrics.py:55`, `compute_readability`) =
  `min_feature / sqrt(bbox_area)`. Balloon ≈ 20 / 11000 ≈ **0.0018** → on a 2000 px page the
  smallest feature is ~3.6 px = an illegible speck. This **is** a genuine readability defect by
  the project's own metric.
- BUT the balloon is a **faithful, clean, conventional** depiction: 1743 nts genuinely ARE
  single-stranded and on that loop; RNAplot/forna would also draw a big circle. The helices are
  small because the molecule is genuinely 91% unpaired. Compactness is explicitly SECONDARY per
  the user, and the output already satisfies "every structure gets SOME clean conventional layout."
- The only way to make the informative helices proportionally larger is to change the **path** of
  the giant single-stranded run so it stops eating an 11 000-unit circle. A circle cannot be shrunk;
  the strand must be re-routed (serpentine).

---

## 3. PRIMARY fix option — checker-gated "serpentine giant ss-loop" post-pass

A new monotone, checker-gated post-pass move that detects the dominant over-large,
mostly-single-stranded loop and re-routes its unpaired run as a **serpentine (boustrophedon)
strip** instead of a circle. Slots alongside the existing rigid moves; the frozen checker stays
the sole arbiter.

**Detect (which loop):** using `build_structure_tree` (`rna_draw/layout/structure_tree.py:156`)
on the pipeline coords, pick loop L such that
`bounding_radius(L) > K · median(bounding_radius over all loops)` (K≈5) **AND**
`ss_fraction(L) = unpaired_members / total_members > 0.8`. In the pinned cases exactly one loop
qualifies (radius 5557 vs next 464). If none qualifies, no-op (normal structures untouched).

**Move set (rigid, deterministic):**
1. Keep L's closing pair `(i,j)` and its stem fixed (anchor). Keep everything OUTSIDE L fixed.
2. Re-place L's unpaired run on parallel rows: intra-row spacing = `PRIMARY_SPACE=20`, row pitch
   ≥ `2·node_r` (`parameters.py`), alternating direction each row, entering at `x[i]`/`y[i]` and
   exiting at `x[j]`/`y[j]`. Block width chosen ≈ `sqrt(run_len)·spacing` so the strip is roughly
   square (bbox from ~11000 → ~2000).
3. Any child branches of L (0 in the pinned hairpins; ≥0 in general) are **rigidly translated**
   by the displacement of their attachment member — reuse the existing rigid-subtree translate
   helper in `rna_draw/layout/postpass.py` (same primitive the loop-inflation move already uses).
4. Place the serpentine block in the freed interior space (where the empty circle was).

**Acceptance test (safety — this is the whole guarantee):**
- Run the **unmodified** frozen checker `check_overlaps` (`rna_draw/overlap.py`) over the WHOLE
  structure at the adaptive radius ladder (`base.iter_adaptive_params`), exactly as
  `_largest_clean_node_r` does.
- **Accept only if** the result is still checker-clean (0 witnesses) **AND** bbox strictly shrinks.
- **On any failure → revert** to the puzzler circle. Monotone: the output is never worse than the
  current clean balloon and can never become a silent overlap. Worst realistic failure = it falls
  back to the balloon (still clean/`flagged=False`), never a corrupt layout.

**Where it lives:** a new move function (e.g. `reroute_ss_loop`) in `rna_draw/layout/postpass.py`
(watch the 200–300-line module cap — if `postpass.py` is already near it, put the move in a new
`rna_draw/layout/ss_reroute.py`, ~150–200 lines). Wire it as an additional, opt-in move inside
`PostPassEngine.layout` (`production.py:223`) tried only when the detector fires, so 438/450
structures are completely unaffected. Detector + geometry likely exceed 30 lines → split into
`_find_dominant_ss_loop`, `_serpentine_points`, `_translate_children`, `_accept_or_revert`.

**Effort:** medium — ~200–300 net new lines + tests. **Risk:** touches the production PRIMARY
tier, so a detector false-positive could re-route a normal loop; mitigated by the strict
`K·median` + `ss_fraction>0.8` gate + the never-worse checker acceptance (a bad move just reverts).
No change to `overlap.py`, no change to the honest never-silent-overlap contract.

---

## 4. Alternatives

- **Alt A — reroute to a dedicated straight/exterior-style layout** for whole structures whose
  dominant loop is a giant ss-run: treat the long run like an exterior backbone. Rejected as
  primary because a straight 1743-nt line is 34 860 units long (worse aspect than the circle);
  only a *serpentine* straight-ish routing is compact, which is exactly the primary option.
- **Alt B — puzzler option change:** none exists for interior loops (§1). Adding a
  "serpentine interior ss-loop" mode to the vendored C resolver is far larger/riskier than the
  Python post-pass and buys nothing extra. Skip.
- **Alt C — accept-as-is:** the balloon is clean, conventional, faithful; document it as an
  inherent property of >80%-single-stranded structures and do nothing. Zero risk, zero effort.

---

## 5. Measurable target + STOP criterion

- Metric: `benchmarks/quality_metrics.py` `readability_index`, the **>1200 bucket** (and a
  spot set of the 12 flagged sparse structures from `hard_set.json`).
- Baseline (balloon): readability_index ≈ **0.0015–0.002** on the affected structures.
- **Target:** median `readability_index` on the affected sparse structures ≥ **0.01** (≈5×;
  smallest feature ~3 px → ~15–20 px on a 2000 px page) **with 0 new dirty / 0 new flagged**
  across the full 450 hard set (never-worse invariant, verified by the existing gate).
- **STOP criterion:** build the detector + serpentine geometry as a **time-boxed spike** on the
  ~12 affected structures only. If the spike does not reach **≥2× readability while staying
  checker-clean**, or if it flips any of the other 438 structures dirty/flagged, **abandon** and
  fall back to Alt C (accept-as-is).

---

## 6. Recommendation

**NEEDS-HUMAN-DECISION, leaning: run the time-boxed spike, defer productionization.**

It IS a genuine readability defect by the project's own metric (informative helices become a
~3 px speck), so it is not merely a compactness nicety. BUT it affects only ~12/450 of the
*adversarial* hard set and ≈0% of the real-world corpus, the current output is already
clean/conventional/overlap-free, and the fix touches the production PRIMARY tier. Given the user's
stated priority (readability primary, compactness secondary) the *right-sized* response is a
low-commitment spike (§3 detector + serpentine on the 12 structures, behind the strict detector
gate and never-worse checker acceptance) to measure the real readability gain BEFORE committing to
productionization. If the spike clears the §5 target cheaply, productionize it; if not, adopt
Alt C and document the balloon as inherent to >80%-single-stranded RNA. Do not undertake the
vendored-C-resolver route (Alt B).
