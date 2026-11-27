# Plan: Port the FROZEN overlap-checker to modern C++ as a VERIFIED PARALLEL twin

> Handoff file for `cpp-coder`. Self-contained. Branch: `cpp-layout-core`.
> The Python checker (`rna_draw/overlap.py`, `geometry.py`, `spatial_hash.py`) is the
> DEFINITIONAL ARBITER and MUST NOT be modified. The C++ code is a SPEED TWIN whose
> only job is to AGREE with it exactly. Any disagreement is a C++ port bug (or a
> documented, understood float-tie), never a reason to touch the Python.

## Goal
Port `check_overlaps` (+ its geometry predicates + spatial hash) to `rna_layout::overlap`
C++, prove EXACT agreement with the Python arbiter over corpus + existing tests +
adversarial near-boundary cases, and ship it as a benchmarked **speed twin** + an opt-in
Python wrapper (`overlap_native.py`) + a GIL-released parallel batch checker used by the
`qc_throughput.py` benchmark. NOTE (plan-critic C1): `pipeline_qc.py`'s definitional
0-silent-overlap gate STAYS on the Python `check_overlaps` (the arbiter); no production gate
is rewired. The ~25 min→seconds win is the batch-QC throughput benchmark, not `pipeline_qc`
itself (whose per-structure cost is dominated by layout+timeout, not the overlap check).

---

## PLAN-CRITIC REVISIONS — MUST APPLY (VERDICT was REVISE; these close it)

**R1 (BLOCKING) — reproduce Python's STRING-lexicographic PrimId ordering.**
Python's `PrimitiveId` is `@dataclass(order=True)` with fields `(kind: str, index)`, so
`sorted((a.pid, b.pid))` in `test_pair` (overlap.py:294) orders by the KIND STRING:
`"bb" < "nt" < "pair"`. A naive C++ `enum class PrimKind {nt, bb, pair}` with the natural
`operator<` gives `nt(0) < bb(1) < pair(2)` — which FLIPS `id_a`/`id_b` for every
disk-vs-backbone (nt-vs-bb) overlap (Python picks `bb` as `id_a`; naive C++ picks `nt`).
The differential harness key includes `(id_a.kind, id_a.index, id_b.kind, id_b.index)`, so
this emits a different tuple for the SAME overlap → spurious `py_keys != cpp_keys` failure
on real corpus data (disk-vs-non-adjacent-backbone overlaps are common). FIX: make the C++
PrimId comparison reproduce `"bb" < "nt" < "pair"` exactly — either declare the enum
`{bb, nt, pair}` (so enum order == string order) OR give PrimId a comparator over the kind
string. State the choice explicitly. Also PIN the `counts_by_kind` index mapping
`disk_disk→0, disk_capsule→1, capsule_capsule→2` (matching overlap.py) so the per-kind
count assertion (#2) is unambiguous. Add an adversarial case that is SPECIFICALLY a disk
overlapping a NON-ADJACENT backbone capsule, so the nt-vs-bb ordering is directly exercised.

**R2 — C++ input-validation parity.** Python `_validate_inputs` (overlap.py:300-319) raises
`ValueError` on empty / length-mismatch / asymmetric `pair_map`. The C++ `check_overlaps_*`
entry points must either mirror `_validate_inputs` (raise → pybind → Python exception) OR
document at the binding boundary that callers guarantee validity. Do NOT leave a degenerate
single-structure call as UB-adjacent. (The batch path already isolates failures to a `-1`
sentinel; this is about the single-structure entry points.)

**R3 — adversarial "exactly required" must be axis-aligned.** To place two disks at center
distance EXACTLY `required`, use an axis-aligned offset (`dx = required, dy = 0`) so
`hypot(dx, 0) == |dx|` is exact and identical across libms; a diagonal offset makes the
"exact boundary" itself FP-fuzzy and muddies STOP-criterion attribution. One-line note in
the harness spec; apply the same axis-aligned construction to the capsule near-boundary cases.

---

## Research findings (what exists, file:line anchors)

### The frozen Python arbiter (reproduce EXACTLY; NEVER edit)
- `rna_draw/geometry.py`:
  - `PrimitiveId` (16-31) `kind:str, index:int`, orderable.
  - `Disk` (34-61) `pid,cx,cy,radius,ends`; `.aabb` (54-61).
  - `Capsule` (64-96) `pid,x0,y0,x1,y1,half_width,ends`; `.aabb` (88-96) inflated by `w`.
  - `clamp` (99-114): `if value<lo: lo; if value>hi: hi; else value`.
  - `point_segment_distance` (117-144): `denom==0.0 -> hypot(px-ax,py-ay)`; else
    `t=((px-ax)*abx+(py-ay)*aby)/denom`, `t=clamp(t,0,1)`, `hypot(px-(ax+t*abx),py-(ay+t*aby))`.
  - `_closest_params` (147-188): Ericson clamped-parametric; branch order and the
    `denom!=0.0`, `c_dot_c!=0.0`, `a_dot_a!=0.0` guards are LOAD-BEARING.
  - `segment_segment_distance` (191-228): degenerate special-cases FIRST (both, seg1,
    seg2), then `_closest_params` + `hypot` of closest points.
  - `disks_overlap` (231-248): `dist=hypot(...)`, `required=r1+r2`, `if dist<required-tol:
    return required-dist` else `None`.
  - `disk_capsule_overlap` (251-267), `capsule_capsule_overlap` (270-286): same shape.
- `rna_draw/overlap.py`:
  - `OverlapKind` (36-41) values `"disk_disk"/"disk_capsule"/"capsule_capsule"`.
  - `Witness` (44-62) `kind,id_a,id_b,separation,overlap_depth`.
  - `OverlapReport` (65-86) `witnesses,counts_by_kind`; `.passed` (78-81) = `not witnesses`;
    `.num_overlaps` (84-86) = `len(witnesses)`.
  - `OverlapParams` (89-117): defaults `node_r=10.0, backbone_half_width=7.5,
    pair_half_width=7.5, tol=1e-6`.
  - `build_disks` (120-134): pid `("nt",i)`, `ends={i}`.
  - `build_backbone_capsules` (137-161): one per `(i,i+1)`, pid `("bb",i)`, `ends={i,i+1}`.
  - `build_pair_capsules` (164-191): one per pair `i<j`, pid `("pair",i)`, `ends={i,j}`.
  - `build_primitives` (194-216): disks + backbone + pairs, IN THAT ORDER (index stability).
  - `is_excluded` (219-241): disk/disk -> `abs(i-j)==1 or pair_map[i]==j`; any capsule
    involved -> `bool(a.ends & b.ends)` (shared endpoint).
  - `_ordered` (244-257): put Disk first for a mixed pair.
  - `test_pair` (260-297): picks kind + `required`, calls predicate for `depth`; if `depth is
    None` -> None; else `id_a,id_b=sorted((a.pid,b.pid))`,
    `separation = required - depth`  (NOT `dist`; the FP round-trip matters -- see fidelity).
  - `_validate_inputs` (300-319): equal non-zero lengths; `pair_map` symmetric.
  - `_collect_witnesses` (322-351): for each candidate pair, skip if excluded, else `test_pair`.
  - `_build_report` (354-367): sort by `(kind,id_a,id_b)`; tally counts, all 3 kinds keyed.
  - `_hash_cell_size` (370-385): `2*(node_r+max(bb_hw,pair_hw))`, fallback `1.0` if `<=0`.
  - `_insert_primitive` (388-406): Capsule -> `insert_segment`; Disk -> `insert(aabb)`.
  - `check_overlaps` (409-437): validate -> build -> hash insert -> `candidate_pairs()` ->
    `_collect_witnesses` -> `_build_report`.
  - `check_overlaps_bruteforce` (440-468): same but all `combinations` -- the ORACLE.
- `rna_draw/spatial_hash.py`:
  - `SpatialHash.insert` (45-58): `floor(minx/cell)..floor(maxx/cell)` x `floor(miny..maxy)`,
    append `item_index` to each cell list.
  - `insert_segment` (60-97): `length=hypot`; `==0.0 -> single padded point AABB`; else
    `steps=max(1,ceil(length/cell))`, `dx=(x1-x0)/steps`, per-piece padded AABB `insert`.
  - `candidate_pairs` (99-113): every `(i,j)` `i<j` sharing a cell, returned as a **set**
    (deduplicated -- the C++ twin MUST dedupe too, or it double-counts witnesses).

### The C++ layout core to MIRROR (patterns to reuse)
- Namespace `rna_layout`; headers `include/rna_layout/*.hpp`; sources `src/layout_core/*.cpp`.
- Value types: `include/rna_layout/types.hpp` (`Vec2` line 26-29, plain structs, RAII).
- Geometry sub-namespace precedent: `include/rna_layout/geometry.hpp` uses
  `rna_layout::geom` with expression-for-expression fidelity notes (see its file header
  and the `epsilon_recognize` inline note, lines 134-162) -- COPY THIS DISCIPLINE.
- Parallel batch precedent: `src/layout_core/batch.cpp` (atomic work-index `std::thread`
  pool, per-element failure isolation) + `include/rna_layout/batch.hpp`.
- GIL-release binding precedent: `src/layout_core/bindings.cpp:281-301`
  (`plot_coords_puzzler_batch`, `py::gil_scoped_release`).
- Python batch wrapper precedent: `rna_draw/layout/native.py:141-185`
  (`NativePuzzlerEngine.layout_batch`).
- Type stub: `rna_draw/_layout_core.pyi` (add new signatures).
- Build: `CMakeLists.txt` -- `RNA_LAYOUT_CORE_SOURCES` (171-198), lib `rna_layout_core`
  (200), `RNA_DRAW_FP_FLAGS = -ffp-contract=off` (41) applied to every target,
  `Threads::Threads` (207-208), module `_layout_core` (210-212), ctest `foreach` (219-228).
- C++ test style: plain assert `main()`, e.g. `src/layout_core/tests/geometry_test.cpp`
  (`expect_near`, `g_failures`), registered in the CMake `foreach`.
- QC + never-silent gate: `benchmarks/pipeline_qc.py` -- `_classify` builds
  `OverlapParams(node_r=result.node_r, backbone_half_width=0.75*node_r,
  pair_half_width=0.75*node_r)` and counts `check_overlaps(...).num_overlaps`; asserts
  SILENT OVERLAPS == 0 (must stay on the PYTHON checker as the definitional gate).
- Existing Python tests to reuse as fixtures: `tests/test_overlap.py`,
  `tests/test_overlap_oracle.py`, `tests/test_geometry.py`, `tests/test_spatial_hash.py`.
- Corpus: `benchmarks/hard_gate.py:39` `CORPUS = Path(".../dbnFiles")`, `parse_dbn` (63),
  `is_pseudoknot_free` (`rna_draw.layout.base`); `benchmarks/hard_set.json`,
  `worst_set.json` for named structures.

---

## Design

New sub-namespace `rna_layout::overlap`. Four header/source pairs + binding additions,
kept small and single-purpose (one C++ concept per file, ~300-500 LOC ceiling):

- `overlap_geometry.{hpp,cpp}` -- pure predicates, port of `geometry.py`'s math.
  Functions (free, `[[nodiscard]]`, `rna_layout::overlap` namespace):
  `clamp`, `point_segment_distance`, `closest_params` (returns `std::pair<double,double>`),
  `segment_segment_distance`, `disks_overlap`, `disk_capsule_overlap`,
  `capsule_capsule_overlap`. Overlap predicates return `std::optional<double>` (depth),
  mirroring Python's `float | None`. NO spatial/primitive logic here.
- `spatial_hash.{hpp,cpp}` -- `class SpatialHash` porting `spatial_hash.py`.
  `insert(index, Aabb)`, `insert_segment(index, x0,y0,x1,y1,pad)`,
  `candidate_pairs() -> std::vector<std::pair<int,int>>` (DEDUPED, ascending). Cell key
  `std::pair<long,long>` in an `std::unordered_map<CellKey, std::vector<int>>`.
- `overlap_check.{hpp,cpp}` -- value types + the check.
  Types: `enum class OverlapKind {disk_disk, disk_capsule, capsule_capsule}`;
  `struct PrimId { OverlapKind-independent: enum class PrimKind {nt,bb,pair}; int index; }`
  (keep a `PrimKind` distinct from `OverlapKind`); `struct Disk {PrimId pid; double cx,cy,
  radius; small ends};` `struct Capsule {PrimId pid; double x0,y0,x1,y1,half_width; ends};`
  `struct OverlapParams {double node_r=10.0, backbone_half_width=7.5, pair_half_width=7.5,
  tol=1e-6;}`; `struct Witness {OverlapKind kind; PrimId id_a,id_b; double separation,
  overlap_depth;}`; `struct OverlapResult {std::vector<Witness> witnesses; std::array<int,3>
  counts_by_kind; int num_overlaps() const; bool passed() const;}`.
  `ends`: store as a tiny fixed struct `{int lo; int hi;}` (or `std::array<int,2>` with a
  singleton flag) rather than `frozenset` -- exclusion only needs set-intersection and
  the disk/disk index test; keep it allocation-free.
  Functions: `build_disks/build_backbone_capsules/build_pair_capsules/build_primitives`,
  `is_excluded`, `test_pair`, `check_overlaps(x,y,pair_map,params) -> OverlapResult`,
  and `check_overlaps_bruteforce(...)` (the C++ self-oracle for the ctest).
- `overlap_batch.{hpp,cpp}` -- parallel fan-out, MIRRORS `batch.cpp`.
  `struct BatchCheckItem {const std::vector<double>& x,y; const std::vector<int>& pair_map;
  double node_r;}` -- or flat parallel vectors. `std::vector<int> check_overlaps_batch(...,
  int num_threads)` returning per-structure `num_overlaps` (counts is all QC needs), atomic
  work-index, per-element failure isolation (a malformed structure -> a sentinel, e.g. `-1`,
  never throws out of the batch).

Binding additions in `src/layout_core/bindings.cpp` (same module `_layout_core`):
- `check_overlaps_count(x, y, pair_map, node_r, backbone_half_width, pair_half_width, tol)
  -> int` (fast path; builds `OverlapParams` inside).
- `check_overlaps_report(x, y, pair_map, node_r, ...) -> list[tuple]` returning
  `(kind_str, kind_a_str, idx_a, kind_b_str, idx_b, separation, overlap_depth)` per witness
  -- the DIFFERENTIAL harness needs witness identity + coords.
- `check_overlaps_batch(xs, ys, pair_maps, node_rs, half_width_factor, tol, num_threads)
  -> list[int]` (GIL released around the parallel region, per
  `plot_coords_puzzler_batch`'s pattern; `half_width_factor=0.75` reproduces
  pipeline_qc's `0.75*node_r`).

Python-side thin wrappers in a NEW module `rna_draw/overlap_native.py`:
`check_overlaps_native(x,y,pair_map,params) -> int` and
`check_overlaps_batch_native(coords_list, pair_maps, node_rs, num_threads) -> list[int]`,
guarded by a `_native_available()` import-try (mirror `native.py`'s import guard). Keeps
`rna_draw/overlap.py` untouched.

---

## Style notes
- Follow `~/.claude/standards/cpp-style.md`: `snake_case` funcs, `PascalCase` types,
  RAII, `const`-correctness, `[[nodiscard]]`, `enum class`, structured bindings, ranged
  loops. Each function one responsibility, <=3 nesting, <=4 params (params grouped into
  `OverlapParams`).
- **FIDELITY RULE (the whole point):** port each predicate EXPRESSION-FOR-EXPRESSION.
  Preserve operator order, the exact `required = r1 + r2` / `separation = required - depth`
  round-trip (do NOT shortcut to `separation = dist`), the branch order in
  `closest_params`/`segment_segment_distance`, and the `< required - tol` (strict) test.
  Use `std::hypot(dx,dy)` where Python calls `hypot`, `std::floor`/`std::ceil` where Python
  calls `floor`/`ceil`. Every file gets a header comment stating the Python source and the
  fidelity rule (mirror `geometry.hpp`'s header).
- Build under `-ffp-contract=off` (already the project default -- apply
  `RNA_DRAW_FP_FLAGS` to every new target/lib addition).
- `test_pair`/`check_overlaps` may run slightly long (the kind dispatch); if a function
  reaches for "and" in its description, split (e.g. keep `test_pair` to dispatch-only and
  factor the three kind branches into `test_disk_disk`/`test_disk_capsule`/
  `test_capsule_capsule` helpers). Likely NONE exceed ~30 lines after that split.
- Cell coordinates: use `long` (or `std::int64_t`) for `floor(coord/cell)`; production
  coords are bounded so no overflow, but state the assumption in a comment.

---

## Files
| File | Action | Lines Est. | What |
|------|--------|-----------:|------|
| include/rna_layout/overlap_geometry.hpp | create | ~90 | predicate decls + fidelity header |
| src/layout_core/overlap_geometry.cpp | create | ~150 | port of geometry.py math |
| include/rna_layout/spatial_hash.hpp | create | ~60 | `SpatialHash` decl |
| src/layout_core/spatial_hash.cpp | create | ~120 | port of spatial_hash.py |
| include/rna_layout/overlap_check.hpp | create | ~120 | value types + check decls |
| src/layout_core/overlap_check.cpp | create | ~260 | primitives, exclusion, check |
| include/rna_layout/overlap_batch.hpp | create | ~45 | batch decl |
| src/layout_core/overlap_batch.cpp | create | ~90 | parallel fan-out (mirror batch.cpp) |
| src/layout_core/bindings.cpp | edit | +~80 | 3 new pybind functions |
| rna_draw/_layout_core.pyi | edit | +~12 | stub signatures |
| rna_draw/overlap_native.py | create | ~70 | guarded Python wrappers |
| CMakeLists.txt | edit | +~8 | add 4 sources to lib + 3 ctest targets |
| src/layout_core/tests/overlap_geometry_test.cpp | create | ~140 | predicate parity (hardcoded Py values) |
| src/layout_core/tests/spatial_hash_test.cpp | create | ~110 | superset + dedupe + tiling |
| src/layout_core/tests/overlap_check_test.cpp | create | ~150 | exclusion + hash==bruteforce |
| tests/test_overlap_native_parity.py | create | ~320 | DIFFERENTIAL harness (load-bearing) |
| benchmarks/qc_throughput.py | create | ~120 | Python-loop vs C++-batch 1M speedup |

Total new C++ ~1.1k LOC (port ~900 + tests). No file exceeds the 300-500 line guidance.

---

## DIFFERENTIAL ACCEPTANCE (load-bearing) -- how EXACT agreement is proven

`tests/test_overlap_native_parity.py` is the acceptance gate. For every input it computes
the PYTHON `check_overlaps(x,y,pair_map,params)` (golden) and the C++
`check_overlaps_report(...)` / `check_overlaps_count(...)`, and asserts:

1. **pass/fail EXACT**: `py_report.passed == (cpp_count == 0)`. No tolerance. A mismatch
   here is a hard failure (or a documented STOP-class tie -- see below).
2. **count EXACT**: `py_report.num_overlaps == cpp_count`; and per-kind
   `py_report.counts_by_kind[k] == cpp_counts[k]` for all three kinds.
3. **witness key-set EQUAL**: build
   `py_keys = {(w.kind.value, w.id_a.kind, w.id_a.index, w.id_b.kind, w.id_b.index) for w in
   py_report.witnesses}` and the analogous `cpp_keys` from `check_overlaps_report`; assert
   `py_keys == cpp_keys` (exact set equality -- no missing, no extra witness).
4. **witness coords within tol**: for each shared key, `abs(sep_py - sep_cpp) <=
   WITNESS_TOL` and `abs(depth_py - depth_cpp) <= WITNESS_TOL` with a DOCUMENTED
   `WITNESS_TOL = 1e-9` (well above `std::hypot` vs `math.hypot` ULP noise ~1e-13 at
   coordinate magnitudes ~1e2-1e3, well below the `tol=1e-6` decision margin).

Input corpora (all three required green):
- **(a) Production corpus / hard_set**: layout each structure with the production pipeline
  (`layout_guaranteed`, as `pipeline_qc.py` does) at its own `result.node_r`, build params
  `node_r=result.node_r, half_width=0.75*node_r, tol=1e-6`, and run the compare. Also run
  a size-stratified sample of `benchmarks/hard_gate.CORPUS` `.dbn` files (reuse
  `parse_dbn` + `is_pseudoknot_free`) so LONG structures with long diagonal chords (the
  `insert_segment` tiling path) are exercised. Sample size a CLI/env knob (default a few
  hundred; a "full" mode for a pre-merge soak).
- **(b) The checker's own existing tests**: pull the fixtures already in
  `tests/test_overlap.py` / `tests/test_overlap_oracle.py` (named structures from
  `hard_set.json`/`worst_set.json`, the hairpin/random layouts) and assert agreement on
  each. This reuses the Python arbiter's own trusted inputs.
- **(c) ADVERSARIAL near-boundary generator** -- the crux, because tol=1e-6 protects the
  decision only if geometry matches; these deliberately sit ON the knife-edge:
  - Two disks with center distance set to EXACTLY `required` (touch -> not flagged),
    `required - tol` (boundary), `required - tol - eps`, `required - tol + eps` for
    `eps in {1e-4, 1e-7, 1e-10, 1e-13}`.
  - Disk-capsule and capsule-capsule pairs placed at the analogous clearance edges,
    including NEAR-TANGENT and NEAR-PARALLEL capsules (where `closest_params` picks
    different branches) and shared-endpoint / collinear degenerate segments (drive the
    `denom==0`, `c_dot_c==0`, `a_dot_a==0` guards).
  - Excluded-pair edge cases: backbone-adjacent (`|i-j|==1`), base-paired partners, and
    capsule/disk sharing an endpoint -- assert BOTH sides exclude identically (no witness).
  - Random jitter: for many seeds, perturb a clean layout by `~1e-13..1e-6` so distances
    land in the boundary band; assert pass/fail still agrees.
  Each adversarial case is a synthetic `(x, y, pair_map, params)` fed to both checkers.

**Interpretation policy (written into the test docstring):**
- pass/fail (#1) and counts (#2, #3) MUST be exact. A difference is a PORT BUG -- fix the
  C++ (almost always a fidelity slip: reordered ops, `sqrt` vs `hypot`, `separation=dist`
  shortcut) until green.
- If a single adversarial case shows a pass/fail flip that survives verified
  expression-for-expression fidelity (i.e. a genuine libm `hypot`/`sqrt` last-ULP
  difference AT the exact `required - tol` boundary), it is a documented FLOAT-TIE: log it,
  add it to a small `KNOWN_TIES` allowlist WITH the measured distance and the ULP argument,
  and it does NOT fail the harness -- but it triggers the STOP criterion below for that
  class (the Python checker stays arbiter there).

C++-only self-oracle (ctest, no Python): `overlap_check_test.cpp` asserts C++
`check_overlaps == check_overlaps_bruteforce` (spatial hash drops no true overlap), mirroring
`check_overlaps_bruteforce`'s role in `tests/test_overlap.py`. This isolates spatial-hash
candidate-set bugs from predicate bugs.

---

## Batch integration (the throughput win)
- `benchmarks/qc_throughput.py`: size-stratified sample from `CORPUS` (reuse
  `pipeline_qc._sample`-style logic or import it); lay out all via
  `NativePuzzlerEngine.layout_batch` (existing, `native.py:141`); then
  (i) time a PYTHON loop of `check_overlaps(...).num_overlaps`, (ii) time the single
  `check_overlaps_batch(...)` C++ call (GIL released, `num_threads=0`); assert per-structure
  counts IDENTICAL between the two and report wall-time + speedup. Runs at a scaled N by
  default with a `--full`/`1000000` mode.
- `benchmarks/pipeline_qc.py` KEEPS its `check_overlaps` (Python) leak check -- it remains
  the definitional 0-silent-overlap gate. The C++ twin's proven exact agreement is what
  lets the fast batch path stand in for throughput without weakening that contract.
- Normal single-structure pipeline: UNCHANGED; Python `overlap.py` stays the arbiter.
  `overlap_native.py` is opt-in and only used by the batch/QC path.

---

## Steps (each independently verifiable)

1. [ ] **Port geometry predicates.** Create `overlap_geometry.{hpp,cpp}`
   (`rna_layout::overlap`), expression-for-expression from `geometry.py:99-286`.
   - Test: `overlap_geometry_test.cpp` -- hardcode Python outputs for a fixed set of
     inputs (compute them once from `geometry.py`, paste as `expect_near` targets, tol
     1e-12) covering interior/endpoint/degenerate/near-tangent. Add target to CMake foreach.
   - Verify: `ctest -R overlap_geometry_test` green; clang-tidy clean.
2. [ ] **Port spatial hash.** Create `spatial_hash.{hpp,cpp}` from `spatial_hash.py:33-113`;
   `candidate_pairs` DEDUPED + ascending.
   - Test: `spatial_hash_test.cpp` -- superset property (every brute-force AABB-overlapping
     pair is present), dedupe (no pair twice), `insert_segment` tiling (long diagonal ->
     thin strip), zero-length fallback. Add to CMake foreach.
   - Verify: `ctest -R spatial_hash_test` green.
3. [ ] **Port the checker.** Create `overlap_check.{hpp,cpp}` (value types, `build_*`,
   `is_excluded`, `test_pair` split into 3 kind helpers, `check_overlaps`,
   `check_overlaps_bruteforce`) from `overlap.py:36-468`. Preserve the disk+backbone+pair
   ordering, `separation = required - depth`, and the sorted `(id_a,id_b)`.
   - Test: `overlap_check_test.cpp` -- exclusion rules (adjacent/paired/shared-endpoint),
     small hand-computed overlaps, and `check_overlaps == check_overlaps_bruteforce` on
     several random layouts. Add to CMake foreach.
   - Verify: `ctest -R overlap_check_test` green.
4. [ ] **Wire library + bindings.** Add the 4 sources to `RNA_LAYOUT_CORE_SOURCES`
   (CMakeLists.txt:171-198); add `check_overlaps_count`/`check_overlaps_report`/
   `check_overlaps_batch` to `src/layout_core/bindings.cpp` (GIL release on the batch, per
   281-301); update `rna_draw/_layout_core.pyi`.
   - Test: `pip install -e .` (or `cmake --build build`) succeeds;
     `python -c "from rna_draw import _layout_core; _layout_core.check_overlaps_count(...)"`
     returns on a tiny input.
   - Verify: module imports; `ctest` (all targets) green.
5. [ ] **Port the batch fan-out.** Create `overlap_batch.{hpp,cpp}` mirroring
   `batch.cpp` (atomic index, per-element `-1` sentinel on failure). Add
   `rna_draw/overlap_native.py` guarded wrappers.
   - Test: a small `check_overlaps_batch` call returns per-structure counts equal to
     looping `check_overlaps_count`; a malformed element yields the sentinel, not a raise.
   - Verify: unit assertion in the parity test module.
6. [ ] **Differential harness.** Create `tests/test_overlap_native_parity.py` implementing
     sections (a)/(b)/(c) above with the 4 agreement assertions and the `KNOWN_TIES`
     policy. Skip-guard on `_native_available()` like `test_overlap.py`'s
     `requires_production`.
   - Test: `pytest tests/test_overlap_native_parity.py` -- EXACT pass/fail + count
     agreement across corpus + existing fixtures + adversarial; witness sets equal; coords
     within 1e-9.
   - Verify: green with `KNOWN_TIES` empty (goal); if non-empty, each entry documented.
7. [ ] **Throughput benchmark + full-suite gate.** Create `benchmarks/qc_throughput.py`;
     run Python-loop vs C++-batch at scaled N, assert identical counts, report speedup.
   - Test: `python -m benchmarks.qc_throughput` prints a speedup and 0 count-mismatches;
     `python -m benchmarks.pipeline_qc` still reports SILENT OVERLAPS == 0 (Python gate
     unchanged); full `ctest` + full `pytest` green.
   - Verify: speedup reported (expect 1M-QC: ~25 min -> seconds); all suites green.

---

## Verification checklist (definition of done)
- [ ] Differential harness green: pass/fail EXACT, counts EXACT, witness sets EQUAL,
      coords within 1e-9, over corpus + existing tests + adversarial near-boundary set;
      `KNOWN_TIES` empty (or every entry documented + STOP-classed).
- [ ] C++ self-oracle: `check_overlaps == check_overlaps_bruteforce` in ctest.
- [ ] `benchmarks/pipeline_qc.py`: SILENT OVERLAPS == 0 (Python arbiter unchanged) -- the
      never-silent contract; the C++ twin's exact agreement guarantees it never MISSES an
      overlap the Python one catches.
- [ ] Throughput: Python-loop vs C++-parallel-batch 1M (or scaled) benchmark; report the
      before/after and speedup.
- [ ] `ctest --test-dir build` green (incl. 3 new targets); full `pytest` green.
- [ ] Built with `-ffp-contract=off`; clang-format + clang-tidy clean on new files.

---

## Risks + honest scope
- **R1 -- float-order fidelity (BIGGEST).** A reordered op, `std::sqrt(dx*dx+dy*dy)` where
  Python uses `hypot`, or the `separation=dist` shortcut would make the twin disagree at
  the boundary. Mitigation: expression-for-expression porting + the adversarial
  near-boundary suite that deliberately probes the `required - tol` knife-edge for every
  predicate/branch. `math.hypot` (correctly-rounded, Py3.8+) vs `std::hypot` (not
  guaranteed correctly-rounded) can differ by ~1 ULP; at magnitudes ~1e2-1e3 that is
  ~1e-13, three orders below the `tol=1e-6` decision margin -- so a pass/fail flip needs a
  TRUE distance within ~1e-13 of `required - tol`, which real corpus data effectively never
  hits and the adversarial suite explicitly hunts.
- **R2 -- spatial-hash candidate-set equivalence.** The twin need not reproduce the exact
  candidate SET, only a superset that yields the identical final decision (see
  `spatial_hash.py` module docstring's superset argument). Guarded by the C++ self-oracle
  (hash==bruteforce) and by the differential witness-set equality. Must dedupe candidate
  pairs (Python uses a `set`) or witnesses double-count.
- **R3 -- per-structure params in batch.** `node_r` varies per structure in production;
  batch API takes per-structure `node_r` (+ `half_width_factor=0.75`, `tol=1e-6`) to match
  `pipeline_qc`'s params exactly. Verified by the throughput bench's identical-count assert.
- **Scope:** ~900 LOC Python -> ~900 LOC C++ + ~400 LOC tests + ~200 LOC bench/bindings.
  Estimate **3-5 focused sessions** (Steps 1-3 one each; 4-5 one; 6-7 one, plus a soak).

## STOP criterion
If, after verified expression-for-expression fidelity, some near-boundary CLASS still shows
a pass/fail flip attributable to genuine cross-libm `hypot`/`sqrt` last-ULP behavior at the
exact `required - tol` boundary (not a fixable port bug): STOP trying to force bit-equality
there. Document the class + the measured ULP argument in the harness's `KNOWN_TIES`, and
KEEP THE PYTHON CHECKER AS ARBITER for it -- the C++ twin remains the fast BATCH-QC triage
tool (counts for throughput), while `pipeline_qc.py`'s definitional 0-silent-overlap gate
stays on Python. Do NOT modify `overlap.py`/`geometry.py`/`spatial_hash.py` under any
circumstance.
