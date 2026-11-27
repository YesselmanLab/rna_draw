# Speed-Optimization Plan — Native `rna_layout` RNApuzzler Engine

Branch: `cpp-layout-core`. Repo: `/Users/jyesselman2/local/code/python/developing/rna_draw`.
Scope: make the OWNED native engine (`src/layout_core/`, `include/rna_layout/`, module
`_layout_core`) faster per-structure AND fast enough to QC ~1M structures. Every optimization
is gated on the parity oracle (`-DRNA_DRAW_BUILD_ORACLE=ON`, `tests/test_native_parity.py`).

**This is a plan, not code.** `cpp-coder` implements it. Do the steps in order; each is
independently oracle-gated.

---

## 1. Profile results (the data that justifies this plan)

Measured on the installed Release `-O3` `_layout_core.cpython-311-darwin.so` (matches the
branch sources; CMakeCache `CMAKE_BUILD_TYPE=Release`, `-O3 -DNDEBUG`). Stage decomposition
uses the already-exposed staged bindings (`plot_coords_turtle`,
`plot_coords_puzzler_resolver_off`, `plot_coords_puzzler_sibling_only`,
`plot_coords_puzzler_sibling_ancestor`, `plot_coords_puzzler_full`) so each stage's wall-time
is a Python-visible delta. Structures: size-stratified bpRNA sample + `benchmarks/hard_set.json`
tail.

### 1a. Stage breakdown (% of full `plot_coords_puzzler_full` time, median per bucket)

| bucket | n | med nt | full time | us/nt | turtle | tree+boxes+finalize | sibling | ancestor | **optimize** |
|--------|---|--------|-----------|-------|--------|---------------------|---------|----------|----------|
| xs  | 40 |   45 |    2.7 us | 0.06 |  65% | 24% |  4% |  0% |  **7%** |
| s   | 40 |  120 |    8.1 us | 0.07 |  63% | 23% |  1% |  4% |  **9%** |
| m   | 40 |  461 |  383 us   | 0.83 |   5% |  2% |  2% | 10% | **81%** |
| l   | 28 |  890 |  3.69 ms  | 4.15 |   1% |  1% |  0% |  3% | **95%** |
| xl  | 15 | 1497 |  7.73 ms  | 5.16 |   1% |  1% |  0% |  5% | **92%** |

Per-structure full-time distribution across all sampled: p50 = 24 us, p90 = 3.7 ms, max = 451 ms
(a 2918–3122 nt rRNA). **The OPTIMIZE pass dominates for every structure that costs anything**
(≥300 nt): 81–99% of wall-time. Turtle/tree/box/sibling/ancestor are all noise above 300 nt.
Small structures (<300 nt) are sub-10 us and turtle-bound — irrelevant to total time.

### 1b. Hot functions WITHIN the optimize pass (macOS `sample`, self-time flat profile)

Sampled the slowest structure (2918 nt, ~850 ms/call) in a tight loop; self-time = inclusive
minus direct children, aggregated by symbol, as a fraction of total samples:

| self % | symbol | role |
|--------|--------|------|
| **69%** | `rna_layout::intersect_node_node` (`intersect_tree.cpp:85`) | per-pair node×node intersection test |
| **14.5%** | `rna_layout::intersect_node_lists` (`intersect_tree.cpp:227`) | the **O(m²) all-pairs double loop** |
| 10.8% | `geom::epsilon_recognize` (`geometry.cpp:64`, `= 14.0*clearance`) | constant, recomputed per sub-test |
| 8.5% | `update_bounding_boxes` / `apply_changes_to_config_and_bounding_boxes` | box recompute after each config change |
| 7.3% | `is_exterior` (`config_tree.cpp:206`, `parent==nullptr`) | trivial predicate, called O(m²) |
| 4.8% | `geom::intersect_line_segments` | inside stem/bulge tests |
| 2.9%+2.9%+2.0% | `intersect_stem_bulges`, `closest_pt_point_obb`, `closest_pt_point_bulge` | box-level geometry |

### 1c. Root cause (read the code, confirmed)

`check_optimize_intersections` (`optimize.cpp:54`):
```
intersect_node_lists(subtree, subtree, ...) || intersect_node_lists(subtree, ancestor_list, ...)
```
`intersect_node_lists` (`intersect_tree.cpp:227`) is a **full O(|subtree|²) double loop**,
recomputed from scratch on every call. It is called in the innermost loops:
- `shrink_loop_radius` (`optimize.cpp:61`): up to 10 iterations, each calls it.
- `search_best_config` (`optimize.cpp:170`): up to 10 iterations, each calls it.
- `optimize_node` (`optimize2.cpp:139`): runs those two up to `run_nr_max = 100*config_size` times.
- `optimize_tree_recursive` (`optimize2.cpp:247`): `do/while` re-runs the WHOLE subtree on any improvement.
- `optimize_tree` (`optimize2.cpp:293`): called once per `should_optimize_node` node across the
  whole `check_and_fix_intersections` traversal (`resolve.cpp:114`).

Net: the same O(m²) all-pairs scan is repeated thousands of times over a subtree in which only
ONE node (`node`) changed its `Config`/boxes between successive calls. `intersect_node_node`
already does an AABB reject first (`intersect_nodes_bounding_boxes`, `intersect_tree.cpp:20`),
which early-outs the expensive geometry — but the O(m²) loop, the AABB test, the
`epsilon_recognize` recompute, and the `is_exterior` checks are ALL still paid per pair.

### 1d. Corpus & 1M projection (measured)

Random 4000-file bpRNA sample (3158 pk-free): **69% <100 nt, 28% 100–300 nt, 2% 300–600,
0.3% 600–1200, 0.5% >1200** (p50 = 77 nt, p99 = 551 nt, max = 3131 nt). Weighted mean
per-structure full-layout time ≈ **64 us** → **1M single-thread ≈ 64 s already**. ~85% of that
total is spent in the ~3% of structures >300 nt (the optimize-bound tail). So `1M layouts` is
NOT the problem the user fears — it is ~1 minute today.

### 1e. The REAL 1M-QC bottleneck: the Python checker, not layout (measured)

`rna_draw.overlap.check_overlaps` (the frozen arbiter) vs native layout, same structures:

| bucket | layout | checker | checker/layout |
|--------|--------|---------|----------------|
| xs (45 nt)  | 2.9 us  | 587 us   | **205×** |
| s (120 nt)  | 8.7 us  | 2.33 ms  | **266×** |
| m (461 nt)  | 385 us  | 9.4 ms   | 24× |
| l (890 nt)  | 3.59 ms | 17.9 ms  | 5× |

The Python checker (`rna_draw/overlap.py`, 519 lines, pure-Python spatial hash building a
`Disk`/`Capsule` object per primitive) is **5–266× the layout cost**, dominated by fixed Python
object-churn overhead. Weighted 1M-QC checker time single-thread ≈ **~25 minutes** — this, not
layout, is what makes 1M-QC slow.

### 1f. Thread-safety (verified)

`grep` finds **no mutable global/static/thread_local state** in `src/layout_core/` or
`include/rna_layout/`. `clearance` is an explicit param throughout (was a process-global in the
vendored C). `ResolverState` (`resolve.hpp:81`) is stack-local, constructed per call in
`layout_puzzler` (`puzzler.cpp:87`). **`layout_puzzler` is a pure, deterministic function →
trivially thread-safe.** Parallelism needs no locking.

---

## 2. Prioritized per-structure optimizations (lever A)

Ordered biggest-measured-win-first. Each names the parity strategy under the project's dual
acceptance: **EXACT** = native output bit-identical (passes the 1e-12 / 1e-6-float32 oracle
gate unchanged, because no float op is reordered), vs **DISTRIBUTIONAL** = output may differ in
the last ULPs, accept only via checker-equivalence + parity within a loosened tol.

### A1 — Broad-phase spatial index for `check_optimize_intersections` (THE win) — EXACT

**Mechanism.** Replace the O(m²) double loop in `intersect_node_lists` (used ONLY by
`check_optimize_intersections`, `optimize.cpp:57-58`; confirmed by grep — returns `bool`
everywhere, no caller depends on WHICH pair is found) with a broad-phase over node AABBs:
either a **uniform grid / spatial hash** keyed on `TreeNode::aabb` (mirror the design already in
`rna_draw/overlap.py`'s `SpatialHash`) or **sweep-and-prune** on the AABB x-intervals. Only
pairs whose (margin-expanded) AABBs overlap reach the EXISTING, byte-for-byte `intersect_node_node`.

**Where.** New internal broad-phase in `intersect_tree.cpp` (or a small `broad_phase.cpp` +
`intersect_tree.hpp` decl kept private). `check_optimize_intersections` (`optimize.cpp:54`)
calls a new `any_intersection(subtree, ancestor_list, opts)` that builds the index over
`subtree ∪ ancestor_list` once per call and queries it. **Do NOT touch `detect_intersections`**
(`intersect_tree.cpp:249`) — that is the order-sensitive parity seam; leave it O(n²).

**Conservativeness requirement (this is the whole correctness argument).** The broad-phase
candidate set MUST be a superset of every pair `intersect_nodes_bounding_boxes`
(`intersect_tree.cpp:20`) would accept. That function expands AABBs by
`extra_distance = epsilon_recognize(clearance) + (bulge terms up to stem1.bulge_dist +
stem2.bulge_dist)`. So expand each node's AABB in the index by a **safe upper bound**:
`epsilon_recognize(clearance) + max_bulge_dist` where `max_bulge_dist = max over all nodes of
sbox->bulge_dist` (precompute once per index build). Any candidate pair then runs the exact
existing `intersect_node_node`, so each pair's result is bit-identical; `intersect_node_node`
returns `none` symmetrically (SxS/LxL symmetric; stem-loop & bulge tested both directions), so
each unordered pair may be tested ONCE (extra ~2× on top). The function's output is
`OR over candidate pairs (== OR over all pairs, since non-candidates are provably `none`)` — a
**bit-identical boolean** → coordinates bit-identical. **EXACT parity, no float reordering.**

**Expected speedup.** Turns the dominant 69% + 14.5% + 7.3% self-time (all O(m²)-driven) into
~O(m + k) where k = spatially-near pairs (small; RNA layouts are spatially sparse). On the
optimize-bound tail (≥300 nt) expect **3–10× on the optimize stage**, i.e. ~3–10× on total
wall-time for those structures. Slow-tail 451 ms → ~50–100 ms plausible. Negligible effect on
<300 nt (already turtle-bound) — that's fine.

**Risk.** Medium-low. The only correctness knob is the margin bound; get it wrong (too small)
and a real overlap is missed → parity fails LOUDLY on the oracle gate (good — it's caught).
Index build cost must not dominate for small m; keep a size threshold: for `m ≤ ~32` fall
through to the existing double loop (cheaper than building an index), tuned by microbench.
Watch file size: `intersect_tree.cpp` is 274 lines; the broad-phase likely pushes it toward
the 300–500 line band — **put the grid in its own `broad_phase.cpp`** to stay in-band and
single-responsibility.

### A2 — Hoist the `epsilon_recognize(clearance)` / margin constants — EXACT

**Mechanism.** `epsilon_recognize(clearance) = 14.0*clearance` (`geometry.cpp:64`) is a loop
invariant recomputed inside `intersect_nodes_bounding_boxes` and every box-level predicate
(`intersect_loop_loop`, `intersect_stem_loop`, `intersect_loop_bulges`, …) — 10.8% self-time.
`clearance` is fixed for the whole resolve. Compute `extra = epsilon_recognize(clearance)` once
per broad-phase query (or thread a precomputed value) and reuse. This is largely subsumed by A1
(fewer pairs → fewer calls) but still removes redundant arithmetic on the surviving pairs.

**Parity.** EXACT — same value, same multiply result, just computed fewer times (a multiply by
a constant is associative-free here; no reordering of any coordinate expression).

**Risk.** Trivial. Keep the change local; do NOT inline `epsilon_recognize` into a form that
changes rounding.

### A3 — Kill allocation churn in the optimize inner loops — EXACT (if careful)

**Mechanism.** Profile shows small but real alloc traffic (`compute_increases`/`compute_deltas`
push_back into fresh vectors each `optimize_node` iteration; `apply_config` allocates a `deltas`
vector each call, `optimize.cpp:123`; `shrink_loop_radius` passes `{}` empty-vector temporaries).
Reuse caller-owned scratch buffers (`OptimizeSearchState` already threads scratch — extend it to
own the `deltas`/`increase` buffers and `.clear()` + reuse instead of reallocating). The
broad-phase index buffers (A1) should likewise be reused across the many
`check_optimize_intersections` calls within one `optimize_tree` (build once per subtree if the
subtree membership is stable; rebuild only positions/AABBs that changed).

**Parity.** EXACT provided buffers are fully overwritten before read (they already are — every
`compute_*` "resizes and fully overwrites" per `resolve_internal.hpp` docs). Verify no
uninitialized-tail read after a `.clear()`+reuse.

**Expected speedup.** Modest (few %), but free once A1's infrastructure exists.

**Risk.** Low, but reuse bugs are silent — rely on the oracle gate + ASan run.

### A4 (STRETCH, likely SKIP) — Incremental bounding-box update — DISTRIBUTIONAL only

Between successive `check_optimize_intersections` calls in a linear search, only `node`'s
`Config` changed, yet `apply_changes_to_config_and_bounding_boxes` recomputes `node`'s whole
subtree's boxes (8.5% self). One could recompute only the changed subtree and cache the rest.
**But** box recompute reorders/duplicates float ops → risks breaking the 1e-12 gate →
**DISTRIBUTIONAL acceptance only** (checker-equivalence + loosened parity tol). Given A1 already
removes the O(m²) multiplier that makes box-recompute matter, **recommend SKIPPING A4** unless
post-A1 profiling still shows box-recompute >15% of the optimize stage. Flag, don't build.

---

## 3. Parallel 1M-corpus batch (lever B — the biggest 1M lever, lowest risk)

### B1 — Native batch API with a GIL-released thread pool

**Design.**
- New `include/rna_layout/batch.hpp` + `src/layout_core/batch.cpp`:
  `std::vector<Coords> layout_puzzler_batch(const std::vector<std::vector<int>>& pair_tables,
  const PuzzlerOptions& opts, int num_threads)`. Pure fan-out over `layout_puzzler`
  (`puzzler.cpp:87`) — each element independent, `ResolverState` per element, no shared state
  (see §1f). Use a simple `std::thread` pool over an atomic work-index, or `#pragma omp parallel
  for` if OpenMP is acceptable (prefer std::thread to avoid an OpenMP build dep; TBB not needed).
- Bind in `bindings.cpp` as `plot_coords_puzzler_batch(structures: list[str], allow_flipping,
  max_config_changes, clearance, num_threads=0) -> list[tuple[list,list]]`. **Wrap the parallel
  region in `py::gil_scoped_release`** so threads actually scale (the compute is pure C++; only
  the pybind11 marshalling at the boundary touches Python). Convert dot-bracket→pair-table inside
  the released region via the existing `make_pair_table`.
- Per-structure failure isolation: a malformed structure must not kill the batch. Catch
  `std::invalid_argument` per element and record an empty/failed sentinel (mirror the Python
  `EngineError` contract in `rna_draw/layout/native.py`). Also enforce a per-structure
  `max_config_changes` bound (already present) so no element hangs (native never hangs on
  empty-loop, unlike vendored — see `native.py` docstring).

**Alternative considered — process-level.** `benchmarks/pipeline_qc.py` already forks one
process per structure. That works but pays fork+IPC per structure and cannot amortize the module
load. For a pure-layout 1M batch, the in-process GIL-released thread pool is strictly better
(no IPC, shared read-only module). Keep the process model only where a hard per-structure
timeout kill is needed (degenerate hangs) — not needed for the native engine.

### B2 — Throughput estimate toward 1M

Using the measured weighted mean (64 us/structure today; ~20–30 us projected after A1):

| config | 1M wall-time |
|--------|--------------|
| single-thread, today | ~64 s |
| single-thread + A1 | ~20–30 s |
| P=8 threads + A1 | **~3–4 s** |
| P=10 threads + A1 | **~2.5 s** |

Near-linear scaling (embarrassingly parallel, no shared state, GIL released). **This blows past
the "minutes-to-low-hours" target by 2–3 orders of magnitude.** The 1M-LAYOUT goal is
effectively already met; parallelism makes it trivial.

### B3 — The actual 1M-QC bottleneck is the checker (scope, do not require)

Per §1e, the Python `check_overlaps` is 5–266× the layout cost → ~25 min single-thread for 1M-QC,
dwarfing layout. Two options, in priority order:
1. **Parallelize the existing Python checker** (multiprocessing, as `pipeline_qc.py` already
   does) — zero new C++, gets 1M-QC to a few minutes on P cores. Lowest effort. **Recommended
   first.**
2. **Port `check_overlaps` to C++** (`rna_draw/overlap.py`, 519 lines: `build_disks`/
   `build_*_capsules`/`test_pair`/spatial-hash `check_overlaps`). Well-contained, already has a
   spatial-hash design to mirror, no float-parity constraint against the layout oracle (it's a
   separate arbiter — its OWN acceptance is "same witness set as the frozen Python checker",
   tested by `check_overlaps_bruteforce`, `overlap.py:440`). Expected 10–50× over Python (kills
   the object-churn overhead). **This is the single highest-value 1M-QC lever — bigger than any
   layout optimization — but it is a large sub-task (a full second engine port + its own parity
   set). SCOPE IT AS A SEPARATE MILESTONE; do not bundle into this speed pass.** If pursued, the
   batch path becomes `layout_batch (C++) → check_batch (C++)` fully in one GIL-released region.

---

## 4. Files

| File | Action | Lines Est. | What |
|------|--------|------------|------|
| `src/layout_core/broad_phase.cpp` | create | ~180 | uniform-grid/SaP broad phase over node AABBs; `any_intersection(subtree, ancestor_list, opts)` |
| `include/rna_layout/intersect_tree.hpp` | edit | +~15 | declare `any_intersection` (broad-phase entry) |
| `src/layout_core/optimize.cpp` | edit | ~+5/-3 | `check_optimize_intersections` calls `any_intersection`; hoist `epsilon_recognize` (A2) |
| `src/layout_core/optimize2.cpp` | edit | ~+15 | `OptimizeSearchState` owns reused `deltas`/`increase`/index buffers (A3) |
| `include/rna_layout/batch.hpp` | create | ~40 | `layout_puzzler_batch` decl |
| `src/layout_core/batch.cpp` | create | ~120 | thread-pool fan-out over `layout_puzzler`, per-element failure isolation |
| `src/layout_core/bindings.cpp` | edit | ~+35 | `plot_coords_puzzler_batch` with `py::gil_scoped_release` |
| `CMakeLists.txt` | edit | ~+3 | add `broad_phase.cpp`, `batch.cpp` to the `_layout_core` target |
| `src/layout_core/tests/broad_phase_test.cpp` | create | ~150 | broad-phase == brute-force `intersect_node_lists` on random trees (superset property) |
| `benchmarks/bench_speed.py` | create | ~120 | before/after per-structure staged timing + batch throughput (see §6) |
| `rna_draw/layout/native.py` | edit (optional) | ~+30 | `NativePuzzlerEngine.layout_batch` wrapper over the new binding |

Watch `cpp-style.md` limits: keep `broad_phase.cpp` and `batch.cpp` each <300 lines; the grid
build + query loop is the one function likely to approach 30 lines — split build vs query.
`intersect_tree.cpp` stays untouched except the new decl include (it is already 274 lines).

---

## 5. Steps (each independently oracle-gated)

1. [ ] **Baseline golden capture.** Add `benchmarks/bench_speed.py` that (a) records native
   `plot_coords_puzzler_full` output (x,y) for a fixed ~200-structure size-stratified set into a
   golden JSON, and (b) times the staged decomposition + total. Run it, commit the golden.
   - Verify: golden written; baseline numbers recorded (reproduce §1a).
2. [ ] **A2 — hoist `epsilon_recognize`/margin constants** in the box-reject path.
   - Test: `tests/test_native_parity.py` (oracle ON) still bit-matches; `bench_speed.py` output
     bit-identical to golden; ctest green.
3. [ ] **A1 — broad-phase.** Implement `broad_phase.cpp` + `any_intersection`; route
   `check_optimize_intersections` through it with the `m ≤ threshold` fallback.
   - Test: `broad_phase_test.cpp` — on 1000 random trees, `any_intersection` == the old
     `intersect_node_lists(subtree,subtree)||(...,ancestor_list)` boolean, for a sweep of
     `clearance` and bulge configs (superset property).
   - Verify (parity): `test_native_parity.py` (oracle ON) bit-matches at existing tol;
     `bench_speed.py` output **bit-identical** to golden (EXACT). If any diff → the margin bound
     is wrong; fix before proceeding.
   - Verify (speed): `bench_speed.py` shows the expected 3–10× on the ≥300 nt buckets.
   - Verify: `benchmarks/pipeline_qc.py 50 10` reports **0 silent overlaps**.
4. [ ] **A3 — buffer reuse** in `optimize_node`/`shrink_loop_radius`/`search_best_config` +
   broad-phase index reuse.
   - Test: parity bit-identical to golden; run under ASan (`-fsanitize=address`) to catch
     reuse/uninit reads; ctest green.
5. [ ] **B1 — batch API** (`batch.hpp`/`batch.cpp`/binding). Determinism: assert batch output
   == serial `plot_coords_puzzler_full` per element (independent of `num_threads`).
   - Test: new `test_native_parity.py` case — batch(1,2,4,8 threads) each bit-identical to the
     serial path over the hard set; malformed element isolated (returns sentinel, batch survives).
   - Verify (speed): `bench_speed.py` batch mode reports near-linear scaling + 1M projection
     (§2b).
6. [ ] **(Deferred / separate milestone)** B3 C++ checker port — scoped in §3, NOT part of this
   pass. If time permits, first parallelize the Python checker in `pipeline_qc.py`.

---

## 6. Verification (global gate for every step)

- **Parity oracle (the arbiter):** build with `-DRNA_DRAW_BUILD_ORACLE=ON` (needs
  `CONDA_PREFIX`/ViennaRNA headers; run under `micromamba run -n py3`), then
  `pytest tests/test_native_parity.py`. A1/A2/A3/B1 are all EXACT → must stay bit-identical
  (native-vs-vendored ≤ existing 1e-6-float32 / ~3.6e-12 tol, and native-vs-golden ==).
- **Golden self-check:** `bench_speed.py --check` asserts current native output == the committed
  golden, byte-for-byte, for every EXACT step. This is the primary, fast gate (no oracle build
  needed) that a "faithful" optimization did not change output.
- **No silent overlaps:** `python -m benchmarks.pipeline_qc 50 10` (or larger) → the
  `SILENT OVERLAPS` line MUST be 0.
- **Unit tests:** `ctest --test-dir build` green (includes new `broad_phase_test`).
- **Speed benchmark:** `bench_speed.py` before/after per-structure (per bucket) + batch
  throughput + 1M projection. Record numbers in the PR.
- **clang-tidy/clang-format** on all new/edited TUs (per `cpp-style.md`).

---

## 7. Honest STOP criterion & expectations

- **The 1M-LAYOUT goal is already essentially met:** ~64 s single-thread today, **~2.5–4 s with
  the parallel batch (B1)** — 2–3 orders past the "minutes-to-low-hours" target. B1 is
  low-risk, high-value; **do it.**
- **RNApuzzler's algorithm is already reasonably efficient per-structure.** The one genuine
  inefficiency is the repeated O(m²) all-pairs scan in the optimize pass (§1c). **A1 is the only
  large per-structure win** and it is EXACT (bit-faithful). Expect 3–10× on the ≥300 nt tail
  (which is 85% of corpus wall-time and the interactive-latency pain: 451 ms → ~50–100 ms). A2/A3
  are small, free follow-ons. **A4 and further micro-tuning are NOT worth it** — below A1 the
  geometry primitives are near-optimal and the parity risk rises.
- **"Worth it" line:** ship A1 + A2 + A3 + B1. If post-A1 profiling shows the optimize stage no
  longer dominates OR box-recompute stays <15%, **STOP on the layout core** — further speedup is
  diminishing returns against rising parity risk.
- **The real 1M-QC lever is the CHECKER, not the layout** (§1e: 5–266× slower). If 1M-QC (not
  just 1M-layout) is the true goal, the highest-value next investment is parallelizing or
  porting `check_overlaps` (§3 B3) — but that is a separate, larger milestone, explicitly out of
  scope here.
