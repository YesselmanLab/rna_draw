# Phase 2 — C++ engine port with layout options and measured defaults

Owner plan for the Phase 2 line of `electron-migration-plan.md`. Written 2026-10-28 for
execution by Opus agents, one work package (WP) per agent run. Every WP ends with a
test gate that must pass before the next WP starts. Nothing here is committed by an
agent: the user commits (CLAUDE.md). Branch: `cpp-layout-core`.

User direction this plan serves (verbatim, 2026-10-28):
- "we will need some more layout options like circle instead of straight line"
- "we also want to really make sure we have good defaults for each type of RNA size etc"
- "make a plan and implement with opus 5.5 … a very detailed plan that opus can follow
  with testing etc"

## 0. Ground rules for every agent

Read before writing code: `~/.claude/standards/leanness.md`, `~/.claude/standards/cpp-style.md`
(C++ work), `~/.claude/standards/python-style.md` (Python work). Reuse before adding; delete
what a change makes obsolete; no new docs beyond this plan and docstrings.

Build and test commands (repo root, `py3` env is the active Python):

```
cmake --build build                      # native library + pybind11 module + ctest binaries
ctest --test-dir build --output-on-failure
pip install -e . --no-deps -q            # only if the module's install path is stale
pytest -q tests/<file>                   # Python-side tests and parity harnesses
emcmake cmake -B build-wasm -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build-wasm   # WASM (WP5)
```

Native build artefact: `build/_layout_core.cpython-311-darwin.so`, imported as
`rna_draw._layout_core` (the editable install copies/symlinks it; if `python -c "import
rna_draw._layout_core"` shows a stale path, re-run the `pip install -e` line).

Conventions that already exist and must be matched:
- Headers in `include/rna_layout/*.hpp`, sources in `src/layout_core/*.cpp`, namespace
  `rna_layout` (checker in `rna_layout::overlap`). Types: `rna_layout::Coords{x,y}` in
  `types.hpp`; checker API in `overlap_check.hpp` (`OverlapParams{node_r,
  backbone_half_width, pair_half_width, tol}`, `check_overlaps(x,y,pair_map,params) ->
  OverlapResult{witnesses, num_overlaps()}`, `Witness{kind,id_a,id_b,separation,
  overlap_depth}`, `PrimitiveId{kind,index}`).
- ctest tests: one `src/layout_core/tests/<name>_test.cpp` per module, plain
  `assert`/`expect_true` with a `main()` returning the failure count (see
  `overlap_check_test.cpp`); register the name in the `foreach(rna_layout_test_name …)`
  list in `CMakeLists.txt`; add new sources to `RNA_LAYOUT_CORE_SOURCES`.
- pybind11 exports live in `src/layout_core/bindings.cpp` (`m.def(...)` with `py::arg`
  names and a docstring). Python↔C++ parity tests are pytest files modelled on
  `tests/test_overlap_native_parity.py`: Python implementation is the arbiter, exact or
  1e-9 agreement, mismatches are port bugs.
- Floating point: the library is built with `RNA_DRAW_FP_FLAGS` (`-ffp-contract=off`).
  Port expressions operation-for-operation (same order, `std::hypot` where Python uses
  `math.hypot`, `std::atan2` for `math.atan2`) so 1e-9 parity holds.
- Never-silent contract: every coordinate set the engine returns is either checker-clean
  at the node radius it reports, or `flagged=true`. Tests assert this.

Python sources being ported (do not modify them; they are the golden oracle until WP9):
`rna_draw/layout/{base,structure_tree,postpass,production,pipeline,fallback,arc_compact}.py`,
`rna_draw/layout/constructive/*`, `rna_draw/layout/pseudoknot/*`, `rna_draw/overlap.py`
(frozen forever), `rna_draw/gui/model/geometry.py::principal_angle`,
`rna_draw/gui/model/arrange.py::orient_layout`.

Key constants (verify in source before use):
- `OverlapParams()` defaults: node_r 10, half widths 7.5/7.5, tol 1e-6.
- Adaptive radius ladder `base.iter_adaptive_params`: target → floor 0.8·target in
  steps of 0.25; half widths scale with node_r (`params_at_node_r`).
- `postpass.POSTPASS_PARAMS`: node_r 8, half widths 6/6. `PostPassConfig` defaults:
  max_moves 40, angle_steps_deg (10,-10,20,-20,5,-5,30,-30), translate_fractions
  (0.5,1.0), exterior_translate_steps (0.5,1.0), inflate_factors
  (1.1,1.2,1.35,1.5,1.75,2.0), time_budget_s None.
- `production`: clearance ladder (1.0,1.25,1.5), rescale to median backbone step
  `DrawParameters().PRIMARY_SPACE` = 20, `POSTPASS_MAX_WITNESSES` 20, post-pass budget 2 s,
  empty-loop guard (`has_empty_loop`) before any puzzler call.
- `arc_compact`: `_BASE_STEP` 20 (BUG at node_r 10: below the 17.5 clearance; the port
  derives the step, see WP5), `domain_spread` 2.4, `psi_total` π.

Benchmark corpora: `benchmarks/hard_set.json` (450, 300–3000 nt, fields `name`,
`bucket`, `structure`), `benchmarks/worst_set.json` (40), `benchmarks/pseudoknot_set.json`
(200), full bpRNA corpus at `/Users/jyesselman2/Downloads/dbnFiles` (102k `.dbn`,
`benchmarks.hard_gate.parse_dbn`). Mock scene for the mockup: `.claude/mockups/
web_editor_scenes.json` key `layouts` (241-nt seven-domain demo).

Machine: 12 cores. Multi-process runs use 10 workers and skip pseudoknots unless the WP is
about pseudoknots (user's standing preference).

## 1. Work packages and order

| WP | What | Depends on | Agent |
|----|------|-----------|-------|
| WP1 | Layout-defaults study (Python, measurement only) | — | A |
| WP0 | Golden fixture generator for the port | — | B |
| WP2 | C++ `structure_tree` + parity | WP0 | B |
| WP3 | C++ `postpass` + parity | WP2 | B |
| WP4 | C++ pipeline orchestration (escalation, post-pass gate, adaptive radius, circle fallback) | WP3 | C |
| WP5 | C++ layout options (exterior Line/Arc/Circle, circle plot, arc plot, orientation, Auto defaults) + WASM export | WP1, WP4 | D |
| WP6 | Constructive engine port | WP4 | E |
| WP7 | Pseudoknot engine port | WP6 | F |
| WP8 | Rebind Python to C++ entry, delete Python implementations, gates unchanged | WP5, WP7 | G |

WP1 and WP0–WP3 run in parallel (disjoint files). WP4 starts when WP3's gate is green.

## 2. WP1 — Layout-defaults study (Python)

Goal: replace taste with measurement. Decide, per structure size and shape, which
exterior shape the engine should pick when the user leaves it on Auto, and record the
per-size display defaults the editor will ship with.

Deliverables:
1. `benchmarks/layout_defaults.py` (new; follow `benchmarks/pipeline_qc.py` for the
   process-per-structure pattern, 10 workers, 60 s kill per structure, skip pseudoknots
   and empty-loop structures).
2. `benchmarks/layout_defaults_result.json` (committed data, ≤ 2 MB: per-structure rows,
   no coordinates).
3. A results section appended to THIS file under "WP1 results" with the chosen rule and
   the per-bucket table, and the same rule written into `electron-migration-plan.md`
   Phase 2 item 3 (replace the sentence that begins "`exterior = Line | Arc | Circle`"
   with the measured Auto rule).

Sample: stratified by length from the full corpus, pseudoknot-free, `has_empty_loop`
false, deduplicated by structure string: buckets `<120`, `120–300`, `300–600`,
`600–1200`, `1200–3000`, 80 structures each, seeded `random.Random(7)`. Also include all
of `hard_set.json` and `worst_set.json` (they are the hard tail). Record `source`.

Per structure, compute with the current Python code (no new engine code):
- `n`, `n_domains` (`arc_compact.top_level_domains`), `n_exterior_unpaired`, `max_depth`
  (nesting depth), `n_multiloops` (from `structure_tree.build_structure_tree`).
- `line`: `pipeline.layout_guaranteed(ss)` → `engine_name`, `flagged`, `node_r`, bbox
  width/height, `aspect = max(w,h)/min(w,h)`, `area_per_nt = w·h/n`, seconds.
- `arc` and `circle`: from the line coordinates, `arc_compact.curl_exterior_onto_arc`
  with `psi_total = π` and `psi_total = 2π·0.93`, with `arc_compact._BASE_STEP`
  monkeypatched to `1.2 × median backbone step` (24 at the production step 20; this
  mirrors what WP5 will hard-wire). Then `postpass.remove_overlaps(x, y, pair_map,
  PostPassConfig(time_budget_s=2.0))`, then `pipeline._largest_clean_node_r` with
  `OverlapParams()`. Record for each: `clean` (found a radius), `node_r`, overlaps at the
  floor radius if not clean, `moves_applied`, aspect, area_per_nt, seconds.
- `circle_plot` and `arc_plot`: no measurement needed (clean by construction); record
  only the aspect they would have (1.0 and n·20/(max chord)), for the table.

Analysis (in the same script, `--report` mode reading the JSON):
- Per bucket and per `n_domains` class (1, 2, 3–5, 6–10, >10): clean rate and median
  aspect for line/arc/circle; fraction of structures where arc or circle both stays clean
  and cuts aspect below 2.0.
- Grid-search a rule of the form
  `Auto = Line if n_domains ≤ D_MIN or line_aspect ≤ A_LINE; else Circle if line_aspect ≥
  A_CIRCLE and circle clean; else Arc if arc clean; else Line`
  over D_MIN ∈ {1,2,3}, A_LINE ∈ {1.5,2,2.5,3}, A_CIRCLE ∈ {3,4,5,6}. Objective: maximise
  the share of structures with final aspect ≤ 2.0 subject to final clean rate ≥ line
  clean rate (Auto must never lose cleanliness, because Auto falls back to Line).
  Report the top 5 rules and the chosen one.
- Time: median and p95 seconds for arc/circle including the post-pass, per bucket; flag
  any bucket where p95 > 3 s (WP5 then needs a budget).

Tests (`tests/test_layout_defaults.py`): the rule function `choose_exterior(n_domains,
line_aspect, arc_clean, circle_clean)` lives in `benchmarks/layout_defaults.py` and is
unit-tested on hand cases (tRNA-like → Line; 7 domains aspect 4.2 clean circle → Circle;
circle dirty arc clean → Arc; both dirty → Line). The script's `--report` must run on the
committed JSON in < 5 s (tested).

Display defaults table (no measurement; fill from the editor conventions, keep in the
results section for WP5/Phase 4): numbering interval 10 (<300 nt), 20 (<1000), 50
(<3000), 100 otherwise; initial zoom = fit; letters shown when node radius ≥ 6 px, disks
≥ 1.8 px, lines otherwise (mockup renderer's LOD); default node size 100% = node_r 10 in
engine units; pseudoknots default to Standard with routed lines, and the dock offers
Circle plot as the one-click alternative.

Gate: script runs end to end on the sample in < 30 min on 10 workers; JSON committed-size
checked; unit tests green; results section written with the chosen constants named
`AUTO_D_MIN`, `AUTO_A_LINE`, `AUTO_A_CIRCLE`.

## 3. WP0 — Golden fixtures for the port

Goal: freeze Python outputs so the C++ port is tested against fixed data, not against a
Python run that drifts with the environment.

Deliverables: `benchmarks/golden_port_fixtures.py` (generator) and
`tests/resources/golden_port/` containing:
- `structures.json`: 60 structures: the 4 in `tests/resources/layout_baseline.json`,
  tRNA-Phe (`(((((((..((((........)))).((((.........)))).....(((((.......))))))))))))....`),
  the 241-nt seven-domain demo from `.claude/mockups/web_editor_scenes.json` key
  `layouts`, 30 from `hard_set.json` (10 per 300–600, 600–1200, >1200), 10 from
  `worst_set.json`, and 14 hand-written edge cases: `""`, `"."`, `".."`, `"()"` (empty
  loop), `"(.)"`, `"(((...)))"`, dangling ends only, two hairpins with no linker, a
  5-way junction, a bulge, a 1-nt interior loop, a 40-nt hairpin loop, consecutive
  stems `"((((...))))((((...))))"`, and a 3,995-nt hard-set entry (`bpRNA` id recorded).
- `structure_tree.json`: for each structure, the tree summary produced by Python:
  loops in creation order with `closing_pair`, `members`, `children` (branch
  `closing_pair,start,end`), `enclosing_pairs` per nucleotide, and for 20 random `(ka,kb)`
  pairs per structure the `lca_loop_and_branches` result (`loop.closing_pair`, branch A,
  branch B or null) and `collapse_stem` output for every loop's children.
- `postpass.json`: for every pseudoknot-free, non-empty-loop structure, the INPUT
  coordinates = `production.EscalatingClearanceEngine(PRODUCTION_CLEARANCE_LADDER)`
  output (so the fixture pins the pre-post-pass layout), the `check_overlaps` report at
  `POSTPASS_PARAMS` (count and witness keys in Python order), and the
  `remove_overlaps(..., PostPassConfig())` output: `x`, `y`, `moves_applied`,
  `report_after` count. Unbounded time budget so it is deterministic. Also record the
  sequence of accepted moves if `postpass` exposes it; if it does not, add a
  `trace: list[str]` field to `PostPassResult` populated with one line per accepted move
  (`"rotate 27-43 about (x,y) by 10deg"`, etc.) — this is the ONE permitted edit to the
  Python oracle, additive and covered by `tests/test_postpass.py`.
- `pipeline.json`: `layout_guaranteed(ss)` for every structure: `x`, `y`, `node_r`,
  `flagged`, `engine_name`, `report.num_overlaps`, with
  `PRODUCTION_POSTPASS_BUDGET_S` monkeypatched to `None` for determinism.

Python double repr with 17 significant digits (`repr(float)`); file sizes are fine
(largest structure 3,995 nt × 4 arrays).

Gate: generator is idempotent (run twice → identical files, assert with a checksum in
`tests/test_golden_port_fixtures.py`); the fixture set loads and every structure's
`pipeline.json` entry obeys never-silent (`flagged or num_overlaps == 0`).

## 4. WP2 — C++ `structure_tree`

Files: `include/rna_layout/structure_tree.hpp`, `src/layout_core/structure_tree.cpp`,
`src/layout_core/tests/structure_tree_test.cpp`, bindings in `bindings.cpp`, parity test
`tests/test_structure_tree_parity.py`.

API (mirror the Python names so the port reads side by side):

```cpp
namespace rna_layout::tree2 {   // "tree" is taken by the puzzler config tree (tree.hpp)
struct Branch { std::pair<int,int> closing_pair; int start; int end; };
struct Loop {
  std::optional<std::pair<int,int>> closing_pair;   // nullopt = exterior
  std::vector<int> members;
  std::vector<Branch> children;
};
struct StructureTree {
  Loop exterior;                                   // == loops[0]
  std::vector<Loop> loops;                         // creation order == Python
  std::vector<std::vector<std::pair<int,int>>> enclosing_pairs;   // per nucleotide
  const Loop* loop_for(std::optional<std::pair<int,int>> closing) const;
};
StructureTree build_structure_tree(const std::vector<int>& pair_map);
std::pair<int, const Loop*> collapse_stem(const StructureTree&, std::pair<int,int> start_pair);
std::pair<double,double> loop_center(const std::vector<int>& members, const std::vector<double>& x, const std::vector<double>& y);
struct LcaResult { const Loop* loop; std::optional<Branch> branch_a; std::optional<Branch> branch_b; };
LcaResult lca_loop_and_branches(const StructureTree&, int ka, int kb);
}
```

Pick the namespace name after checking `tree.hpp`; if `rna_layout::tree` is free, use
`rna_layout::structure_tree` and drop the `2`. Recursion in `_descend` must become an
explicit stack (a 3,995-nt structure can nest > 1,000 deep; the WASM stack is small).
Loop creation order, member order and children order must equal Python's — the post-pass
candidate order depends on them.

Bindings: `structure_tree_summary(structure) -> dict` (same shape as
`structure_tree.json`), `lca_loop_and_branches(structure, ka, kb) -> dict`,
`collapse_stem(structure, i, j) -> (int, dict)`.

Tests:
- ctest: hand-built hairpin, bulge, 3-way, exterior with dangling ends, consecutive stems;
  deep nesting (2,000 bp staircase) does not overflow; `lca` on same-loop, parent/child
  and exterior cases; `collapse_stem` length.
- pytest parity: every structure in `structure_tree.json` compared field by field, exact.

Gate: ctest + parity green; `cmake --build build` warning-free for the new files.

## 5. WP3 — C++ `postpass`

Files: `include/rna_layout/postpass.hpp`, `src/layout_core/postpass.cpp`,
`src/layout_core/tests/postpass_test.cpp`, bindings, `tests/test_postpass_parity.py`.

API:

```cpp
namespace rna_layout::postpass {
struct PostPassConfig {
  overlap::OverlapParams params{8.0, 6.0, 6.0, 1e-6};
  int max_moves = 40;
  std::vector<double> angle_steps_deg{10,-10,20,-20,5,-5,30,-30};
  std::vector<double> translate_fractions{0.5,1.0};
  std::vector<double> exterior_translate_steps{0.5,1.0};
  std::vector<double> inflate_factors{1.1,1.2,1.35,1.5,1.75,2.0};
  std::optional<double> time_budget_s;     // wall clock via std::chrono::steady_clock
};
struct PostPassResult { Coords coords; int overlaps_before; int overlaps_after; int moves_applied; std::vector<std::string> trace; };
PostPassResult remove_overlaps(const Coords&, const std::vector<int>& pair_map, const PostPassConfig& = {});
// building blocks, exported for tests: rotate_range, translate_range, inflate_loop,
// witness_nucleotides, resolve_witness, candidate generators.
}
```

Port rules:
- Follow `postpass.py` top to bottom; keep function names; keep the candidate order
  (side A: exterior → translate away, interior → rotations then radial translations;
  side B; then inflations of loops containing ka/kb) and the strict-decrease acceptance
  (`_apply_first_improving`). Each candidate is evaluated on a COPY; the first strictly
  better one is kept.
- Witness selection order must match Python exactly. FIRST TASK of this WP: write a
  throwaway check that for the 60 fixtures the C++ checker's witness ORDER equals the
  Python order recorded in `postpass.json` (the parity harness only compares sets). If
  the order differs, replicate Python's ordering in a `sorted_like_python()` step inside
  the post-pass (do not touch the checker); document the finding in this file.
- `time_budget_s` is checked where Python checks it; parity fixtures run unbounded.
- **Witness-order finding (2026-10-28):** the orders differ. Python sorts witnesses by
  `(kind, id_a, id_b)` with `OverlapKind` a `str` Enum, so kinds rank by STRING
  (`capsule_capsule < disk_capsule < disk_disk`); the C++ checker ranks by the enum's
  integer (`disk_disk` first). On the 56 postpass fixtures with ≥2 nt (404 witnesses)
  the raw C++ order matched Python on 36 and differed on 20 (every mixed-kind dirty
  input, incl. `edge/large_3995`); after the Python-style re-sort all 56 match. Fixed by
  `sorted_like_python()` in the post-pass; checker untouched;
  `test_witness_order_matches_python_after_resort` pins it.
- No recursion; no allocation inside the per-candidate loop beyond the coordinate copy
  (keep two scratch buffers).

Bindings: `remove_overlaps(x, y, pair_map, node_r=8, bb_hw=6, pair_hw=6, tol=1e-6,
max_moves=40, time_budget_s=None) -> dict(x, y, before, after, moves, trace)`.

Tests:
- ctest: `rotate_range`/`translate_range` on a square, `inflate_loop` keeps stem chords
  rigid (distance between each closing pair unchanged to 1e-12), a two-hairpin
  hand-case where one rotation of 10° clears the single witness and `moves_applied == 1`,
  monotonicity (random perturbations never return more overlaps than before; 200 seeds),
  `max_moves` respected, `time_budget_s = 0` returns the input unchanged with
  `moves_applied == 0`.
- pytest parity on `postpass.json`: `moves_applied` equal, `trace` equal line for line,
  coordinates within 1e-9, `overlaps_after` equal. Also a speed line in the test output:
  C++ vs Python seconds on the 3,995-nt entry (informational).

Gate: all green. Expected speed-up ≥ 20× on the large entry; if less, profile before
closing the WP (the checker call dominates; make sure the C++ post-pass calls the C++
checker once per candidate, not once per witness).

## 6. WP4 — C++ pipeline orchestration

Files: `include/rna_layout/pipeline.hpp`, `src/layout_core/pipeline.cpp`,
`src/layout_core/fallback.cpp` (+ header), tests `pipeline_test.cpp`,
`fallback_test.cpp`, bindings, `tests/test_pipeline_parity.py`.

API:

```cpp
namespace rna_layout {
struct LayoutOptions;            // defined in WP5; WP4 adds a forward decl + default-constructible stub with only `overlap::OverlapParams target{10,7.5,7.5,1e-6}`
struct LayoutResult {
  Coords coords; double node_r; bool flagged; std::string engine_name;   // "production" | "fallback" | "empty" (+ later "constructive" | "pseudoknot")
  int num_overlaps; std::vector<overlap::Witness> witnesses;             // at node_r
  std::vector<int> pair_map;
};
LayoutResult layout_guaranteed(const std::string& structure, const LayoutOptions& = {});
}
```

Port, in this order, each with its own ctest:
1. `base`: `is_pseudoknot_free`, `has_empty_loop`, `params_at_node_r`,
   `adaptive_params(target) -> std::vector<OverlapParams>` (descending radii).
2. `rescale_coords` (median consecutive step → 20); median via `nth_element` on a copy,
   matching Python's `statistics.median` for even counts (mean of the two middles).
3. `EscalatingClearanceEngine::layout` → `escalating_layout(structure, ladder)`: calls
   `layout_puzzler` (already in C++) per level, `min_witnesses` over the adaptive ladder,
   keep fewest, stop at 0. Throws `EngineError` (define in `types.hpp` if absent) on
   pseudoknot/empty loop.
4. `PostPassEngine` gate: check at POSTPASS_PARAMS; skip if clean or > 20 witnesses; else
   `remove_overlaps` with the 2 s budget (options field, default 2.0; parity tests pass
   `nullopt`).
5. `largest_clean_node_r` (target → floor), returns params + result.
6. `SafeFallbackEngine`: unit-circle positions, initial radius, analytic scale
   `max(1 + depth/separation)` with the `_MAX_SEGMENT_PIECES` cap and `max_passes=3`.
7. `layout_guaranteed`: empty → "empty"; primary (tiers 2 and 3 are stubs returning
   nullopt until WP6/WP7, with a `TODO(WP6)` comment); fallback.

Bindings: `layout_guaranteed_native(structure, node_r=10, postpass_budget_s=2.0) -> dict`
(x, y, node_r, flagged, engine_name, num_overlaps). Also `escalating_layout(structure)`
for the fixture comparison.

Tests:
- ctest: adaptive ladder values (10, 9.75, …, 8.0: 9 entries), `rescale_coords` median
  on odd/even counts, empty-loop guard throws before any layout, fallback analytic scale
  on a hand case (two disks 1 unit apart at node_r 10 → factor exactly 20), never-silent
  property over 50 random structures (generate with a seeded random dot-bracket
  generator in the test helper): `flagged || num_overlaps == 0` at the reported radius,
  re-checked with the checker.
- pytest parity on `pipeline.json`: for entries whose Python `engine_name` is
  "production" or "fallback", C++ `engine_name` equal, `node_r` equal, `flagged` equal,
  coordinates within 1e-9 (1e-6 for the 3,995-nt entry, libm drift, see
  `electron-migration-plan.md` Phase 1). Entries whose Python tier is "constructive" or
  "pseudoknot" are asserted to come back `flagged=true` from C++ (tiers not yet ported)
  and are listed in the test output as "pending WP6/WP7".
- Gate run: `python -m benchmarks.hard_gate` has an engine registry in
  `benchmarks/engines.py`; add `native_pipeline` there (wrapping the binding) and run the
  gate on the hard set with 10 workers. Clean rate per bucket must equal the Python
  `production` engine's within 1 structure per bucket (differences = libm ties; list
  them). Record the table in this file under "WP4 results".

## 7. WP5 — Layout options in C++ (+ WASM)

Files: `include/rna_layout/layout_options.hpp`, `src/layout_core/exterior_shape.cpp`
(curl), `src/layout_core/diagrams.cpp` (circle plot, arc plot), `src/layout_core/orient.cpp`,
tests for each, bindings, `bindings_wasm.cpp` export, `tests/test_layout_options_parity.py`.

```cpp
namespace rna_layout {
enum class Exterior { Auto, Line, Arc, Circle };
enum class Diagram { Standard, CirclePlot, ArcPlot };
enum class Orientation { Auto, Wide, Tall };
struct LayoutOptions {
  overlap::OverlapParams target{10, 7.5, 7.5, 1e-6};
  std::optional<double> postpass_budget_s = 2.0;
  Exterior exterior = Exterior::Auto;
  Diagram diagram = Diagram::Standard;
  Orientation orientation = Orientation::Auto;
};
// LayoutResult gains: Exterior exterior_used; Diagram diagram; double aspect;
}
```

Semantics:
- `Diagram::CirclePlot`: residue i at angle `π/2 + 2πi/n` (clockwise from 12 o'clock,
  matching the mockup), radius `n·20/(2π)`; pairs are chords (renderer draws the normal
  rung). `Diagram::ArcPlot`: residue i at `(20·i, 0)`; pairs drawn as arches by the
  renderer (no coordinates needed beyond the line). Both: `engine_name = "circle_plot" /
  "arc_plot"`, `flagged = false`, checker run on disks + backbone only (pairs excluded:
  pass a pair_map of all −1 to the checker and keep the real pair_map in the result).
  Pseudoknots are allowed (no nesting needed).
- `Exterior` applies only to `Standard`. `Line` = WP4 pipeline unchanged. `Arc`/`Circle`:
  take the WP4 primary coordinates BEFORE the post-pass gate, curl, then run the
  post-pass gate and the adaptive radius search. Port `curl_exterior_onto_arc` with
  `psi_total = π` (Arc) or `2π·0.93` (Circle), `domain_spread = 2.4`, and the lone-base
  step = `1.2 × median backbone step` (never the hard-coded 20; WP1 confirms 24 is clean
  on the demo and measures the corpus). If the curled layout is not clean at the floor
  radius and `exterior == Auto`, return the Line result; if the user asked explicitly,
  return the curled result `flagged = true` (never silent).
- `Exterior::Auto`: the WP1 rule with the constants `AUTO_D_MIN`, `AUTO_A_LINE`,
  `AUTO_A_CIRCLE` copied from WP1's results section (comment cites the JSON). Requires
  `n_domains` (top-level domains) and the Line aspect, both cheap.
- `Orientation`: port `principal_angle` (PCA of coordinates) and `orient_layout`: `Wide`
  rotates the drawing so the principal axis is horizontal, `Tall` vertical, `Auto` leaves
  the engine's orientation. Rigid rotation about the centroid; isometry, so no re-check
  needed (assert count unchanged in a test anyway). Circle plot/arc plot ignore it.
- `pair_map` in `LayoutResult` is the real one; `aspect` is bbox aspect of the result.

Bindings: `layout_guaranteed_native` gains `exterior="auto"|"line"|"arc"|"circle"`,
`diagram="standard"|"circle_plot"|"arc_plot"`, `orientation="auto"|"wide"|"tall"`.
WASM: `rl_layout_guaranteed(structure, node_r, exterior, diagram, orientation,
postpass_budget_s, out_x, out_y, out_meta[8])` with `out_meta = {n, flagged, engine_code,
exterior_used, diagram, num_overlaps, node_r×1000, aspect×1000}`; add it to
`EXPORTED_FUNCTIONS`; extend the spike harness `wasm/harness.mjs` (scratchpad copy → move
it to `web/spike/harness.mjs` in the repo so it survives) to call it on the three fixtures.

Tests:
- ctest: curl on the 241-nt demo (coordinates from `web_editor_scenes.json` `layouts.
  variants.line`) reproduces the `arc` and `circle` variants within 1e-6 (they were
  generated with step 24 = 1.2 × 20); circle plot spacing equals 20 between neighbours
  (1e-9); arc plot x spacing 20; orientation `Wide` makes bbox width ≥ height and keeps
  overlap count; `Auto` picks Line for tRNA and Circle for the demo (per WP1 constants);
  explicit dirty curl comes back flagged.
- pytest parity: Python `curl_exterior_onto_arc` (with `_BASE_STEP` monkeypatched to 24)
  vs C++ on the 60 fixtures, 1e-9; `orient_layout` parity vs the Python model on 10
  structures.
- Gate: re-run the WP4 hard-gate table with `exterior=auto`; clean rate must be ≥ Line's
  (Auto falls back to Line), and report the median aspect per bucket before/after. Update
  `electron-migration-plan.md` Phase 2 item 3 status and this file ("WP5 results").

## 8. WP6 — Constructive engine port (outline; detail when WP4 closes)

Modules in order: `geometry_helpers` → `envelope` → `compaction` → `area_min` → `engine`.
Same pattern: header/source/ctest per module, pybind11 dump functions for parity, golden
fixture `constructive.json` added by extending `golden_port_fixtures.py` (inputs: the
structures; outputs: `ConstructiveEngine().layout(ss)` coordinates and intermediate
envelopes for 10 structures). Gate: parity 1e-9, hard-gate clean rate with the
constructive tier enabled equals Python's, `test_constructive_*.py` logic mirrored in
ctest. Delete nothing yet.

## 9. WP7 — Pseudoknot engine port (outline)

Modules: `parsing` → `extraction` → `placement` → `proximity` → `routing` → `validate` →
`engine`. `LayoutResult` gains `crossing_pairs` and `crossing_lines`
(`std::vector<RoutedLine{int i,j; std::vector<Point> points}>`). Fixture
`pseudoknot.json` from `pseudoknot_set.json` (all 200). Gate: `benchmarks/
pseudoknot_gate.py` numbers unchanged; the WASM mockup's pseudoknot scene re-generated
from C++ matches the Python one.

## 10. WP8 — Rebind and delete

`rna_draw/layout/__init__.py` exposes `layout_guaranteed(ss, *, exterior, diagram,
orientation, node_r) -> LayoutResult` backed by the C++ entry; `EditorModel.from_ss`
and the CLI pass options through; `compact_layout`/`orient_layout` in
`gui/model/arrange.py` become one-line calls or are deleted with their tests;
`rna_draw/layout/{structure_tree,postpass,production,fallback,arc_compact,constructive/,
pseudoknot/}.py` deleted with their unit tests (`test_postpass.py`, `test_arc_compact.py`,
`test_constructive_*.py`, `test_pseudoknot_*.py`, `test_production_engine.py`,
`test_perf_fallback.py`), keeping `overlap.py` + `test_overlap*.py` + all parity tests
(which now compare C++ against the frozen golden JSON instead of live Python). Gates:
full `pytest`, `ctest`, hard gate, pseudoknot gate, `bench_speed.py` ≥ golden.

## 11. Definition of done for the phase

- ✓ One C++ entry `layout_guaranteed(structure, LayoutOptions)` serves Python
  (`rna_draw.layout.layout_guaranteed`) and WASM (`rl_layout_guaranteed`).
- ✓ Auto defaults are the measured WP1 rule; the table lives in this file (WP1 results).
- ✓ Never-silent asserted in C++ tests (`pipeline_test`, `pseudoknot_engine_test`), Python
  tests (`test_layout_guaranteed.py`, the parity tests, `test_golden_port_fixtures.py`)
  and the WASM harness.
- ✓ Python layout package = bindings + types + frozen checker: `rna_draw/layout/` is
  `__init__.py` (the entry) and `base.py` (types); the checker is `rna_draw/overlap.py`.
  Note: the GUI keeps a Python structure tree (`gui/model/structure_tree.py`) for editing
  drawn pair maps until Phase 5 deletes the Qt GUI (WP8 results).
- ✓ `electron-migration-plan.md` Phase 2 marked done with the gate numbers.

## WP0–WP3 results

2026-10-28, branch `cpp-layout-core`, uncommitted.

**Fixtures (WP0).** 60 structures: 4 baseline, trna_phe, demo_241, 10 per hard bucket
(300–600 / 600–1200 / 1200–4000, `Random(7)`), 10 worst, 13 edge cases, `edge/large_3995`.
`structure_tree.json` 59 rows (1 pseudoknot skipped; 1,160 LCA queries, 17,530
collapse-stem rows); `postpass.json` 58 rows (pseudoknot + empty-loop refusals recorded);
28 dirty post-pass inputs, 155 accepted moves, 21 cleared to 0; `pipeline.json` engines:
production 40, constructive 14, fallback 4, pseudoknot 1, empty 1. Idempotence: one full
generation (7h37m wall under CPU throttling), a byte-identical rerun of all 40
structures ≤1,000 nt × 3 files, manifest SHA-256 checks, and a ≤250-nt regeneration test.
**Frozen (WP8).** The fixtures are now frozen: WP8 deleted both the Python layout code and
the generator `benchmarks/golden_port_fixtures.py`, so they cannot be regenerated. They came
from that generator running the Python tiers with every budget unbounded (`pipeline.json`
predates the unbounded constructive budgets, see WP6), 10 workers. `manifest.json` pins
their SHA-256 and `test_golden_port_fixtures.py` checks it.

**Parity.** `test_structure_tree_parity.py`: 60 passed (exact). `test_postpass_parity.py`:
114 passed, 3 skipped (skips: <2-nt witness check ×2, opt-in speed test). Every move
count, trace line and after-count is exact; coordinates ≤1e-9 (observed diff 0.0).
Witness order: see the finding in §5.

**Timings (3,995 nt, under heavy throttling).** Post-pass: C++ 29.2 s, Python 387.2 s,
**13×**, short of the ≥20× expectation. Profiled: the C++ post-pass makes one checker call
per candidate and its own overhead is negligible; the speed-up equals the checker ratio
on this input (Python `check_overlaps` 2.3–3.1 s vs C++ 0.20 s, 12–16×). Where Python
post-pass overhead dominates, the gain is far larger: bpRNA_RFAM_37001 2,288 s → 10.2 s
(~225×), CRW_12855 17.6 → 1.29 s, CRW_14980 6.8 → 0.40 s. More speed needs a faster or
incremental checker, outside WP3.

**Deviations.**
- `trace` added to Python `PostPassResult` (the one allowed edit); labels carry only
  config values (`%g`), not pivot coordinates, so they format the same in both languages.
- Python appends loops in post-order, so the exterior is `loops.back()`, not `loops[0]`.
- `structure_tree.json` stores the innermost enclosing pair per nucleotide (3.8 MB rather
  than 22 MB); the test rebuilds full stacks from it.
- Binding arg names follow the existing checker bindings (`backbone_half_width`,
  `pair_half_width`), not `bb_hw`/`pair_hw`. `make_pair_map` added to `pair_table`.
- The hand case: a +11° perturbation makes 3 witnesses (not 1); one −10° rotation clears
  them (`moves_applied == 1`). Monotonicity uses jitter σ=3 (42/200 inputs improved).
- The speed test is opt-in (`RNA_DRAW_PORT_SPEED=1`), since the Python side takes minutes.

**Summaries.** ctest: `100% tests passed out of 21`. pytest: fixtures + `test_postpass.py`
`66 passed in 122.92s`; structure-tree parity `60 passed in 85.84s`; post-pass parity
`114 passed, 3 skipped in 319.44s`; speed `1 passed, 116 deselected in 426.66s`.

## WP1 results

Run 2026-10-28: `python -m benchmarks.layout_defaults run` then `--report` (tables below are
its output; data `benchmarks/layout_defaults_result.json`, 327 KB, 606 rows, no coordinates).

**Chosen rule (grid winner): `AUTO_D_MIN = 1`, `AUTO_A_LINE = 2.0`, `AUTO_A_CIRCLE = 3.0`.**
Auto = Line if `n_domains ≤ 1` or Line aspect `≤ 2.0`; else Circle if Line aspect `≥ 3.0` and the
circle is clean; else Arc if the arc is clean; else Line. Aspect ≤ 2 goes from 43.4% (Line) to
93.1% (Auto), clean rate 100% → 100%.

Sample and deviations (read before using the numbers):
- Corpus sample **50 per bucket, not 80**: the first run went well past 30 min wall, so the
  per-bucket count was cut as allowed. The cause was outside load on the machine (load average
  20–100 from other agents' process pools plus 10 orphaned `multiprocessing.spawn` workers in
  this repo, about 3 h old, PPID 1). Our niced workers got ~1–5% of a core each. Set: 250 corpus
  + 399 unique hard-set structures (the hard set repeats some; all 40 worst are in it), 43
  overlapping, so 606 unique.
- **Budgets, timings and the kill count CPU seconds** (`_CpuClock` patches `time` in
  `postpass` and `constructive.area_min`; `RLIMIT_CPU` = 60 s per structure; 3600 s wall
  backstop). With wall-clock budgets the load would have cut post-pass repairs short and moved
  the clean rates. Wall time 1 h 42 min under that load. CPU: 2,716 s measured + ≤ 3,180 s on
  killed rows ≈ **10 min on 10 free cores** (+ ~1.5 min corpus scan), so the plan's 30-min gate
  would hold unloaded, and probably at 80 per bucket too.
- **53 structures not measured** (line + arc + circle over 60 CPU s): 37 of 115 in 1200–3000,
  16 of 17 at ≥ 3000, and **34 of the 40 worst-set structures**. The hard tail is mostly
  missing here. WP5's gate (hard set with `exterior=auto` on the C++ engine, ~20× faster) is
  where it gets measured.
- Aspect = bbox of the disks (centres + node_r 10 padding on each side), so tiny or
  all-unpaired structures have a finite aspect. `max_depth` = loops enclosing the deepest
  unpaired base (stacked pairs don't count). Line "clean" = `report.passed` at its node_r;
  22 Line results are the clean `constructive` tier. All 553 measured Line layouts are clean,
  so the "Auto never loses cleanliness" constraint does nothing extra (Auto only curls when
  the curl is clean).
- Lone-base step = 1.2 × median Line step = 24.0 in all 553 rows, as expected.

Per size bucket (L/A/C = Line/Arc/Circle; "good" = clean and aspect ≤ 2; Auto = chosen rule):

| bucket | n | clean L/A/C | median aspect L/A/C | good L/A/C | Auto good | Auto picks L/A/C |
|---|---|---|---|---|---|---|
| <120 | 50 | 100%/66%/46% | 1.64/1.35/1.28 | 60%/50%/46% | 78% | 40/7/3 |
| 120-300 | 50 | 100%/94%/86% | 2.22/1.78/1.36 | 44%/68%/68% | 76% | 30/12/8 |
| 300-600 | 212 | 100%/94%/76% | 1.85/1.47/1.24 | 56%/83%/74% | 95% | 123/38/51 |
| 600-1200 | 162 | 100%/99%/96% | 2.69/1.51/1.18 | 33%/84%/91% | 98% | 56/48/58 |
| 1200-3000 | 78 | 100%/96%/91% | 4.49/1.92/1.12 | 21%/86%/91% | 99% | 17/4/57 |
| >=3000 | 1 | 100%/100%/100% | 2.26/2.00/1.01 | 0%/0%/100% | 0% | 0/1/0 |

Per top-level domain count:

| domains | n | clean L/A/C | median aspect L/A/C | good L/A/C | Auto good | Auto picks L/A/C |
|---|---|---|---|---|---|---|
| 1 | 100 | 100%/75%/47% | 1.42/1.30/1.21 | 77%/69%/47% | 77% | 100/0/0 |
| 2 | 82 | 100%/93%/62% | 1.57/1.49/1.44 | 70%/84%/51% | 96% | 58/17/7 |
| 3-5 | 199 | 100%/99%/97% | 2.16/1.46/1.32 | 44%/84%/91% | 96% | 87/64/48 |
| 6-10 | 163 | 100%/98%/95% | 3.97/1.87/1.13 | 12%/81%/95% | 98% | 20/28/115 |
| >10 | 9 | 100%/89%/89% | 14.51/2.01/1.01 | 0%/11%/89% | 78% | 1/1/7 |

Grid search (48 rules; every one keeps 100% clean):

| rank | D_MIN | A_LINE | A_CIRCLE | aspect ≤ 2 | clean |
|---|---|---|---|---|---|
| 1 | 1 | 2.0 | 3.0 | 93.1% | 100.0% |
| 2 | 1 | 2.0 | 4.0 | 91.5% | 100.0% |
| 3 | 1 | 1.5 | 3.0 | 90.2% | 100.0% |
| 4 | 1 | 2.0 | 5.0 | 89.5% | 100.0% |
| 5 | 2 | 2.0 | 3.0 | 89.2% | 100.0% |

Time (CPU s; arc/circle include curl + post-pass + radius search):

| bucket | line med/p95 | arc med/p95 | circle med/p95 | flag |
|---|---|---|---|---|
| <120 | 0.02/0.12 | 0.09/2.14 | 0.65/3.94 | p95 > 3 s |
| 120-300 | 0.09/1.00 | 0.06/2.10 | 0.10/2.57 |  |
| 300-600 | 0.96/2.80 | 0.35/2.63 | 0.56/4.25 | p95 > 3 s |
| 600-1200 | 3.27/5.67 | 0.38/1.14 | 0.79/3.21 | p95 > 3 s |
| 1200-3000 | 8.73/18.78 | 1.99/2.97 | 2.04/4.73 | p95 > 3 s |
| >=3000 | 35.83 (n=1) | 2.77 | 2.85 |  |

Display scale for the structures Auto curls (fit-to-window scale of the curl relative to Line,
long side horizontal; > 1 means bigger nucleotides):

| bucket | curled | square window (share > 1) | 16:10 window (share > 1) |
|---|---|---|---|
| <120 | 10 | 1.05 (60%) | 0.81 (20%) |
| 120-300 | 20 | 0.77 (20%) | 0.76 (10%) |
| 300-600 | 89 | 0.98 (46%) | 0.73 (7%) |
| 600-1200 | 106 | 0.94 (39%) | 0.66 (2%) |
| 1200-3000 | 61 | 1.01 (62%) | 0.74 (0%) |

Findings:
1. On the plan's objective (aspect ≤ 2, never lose cleanliness), curling clearly helps from 3
   domains up, and Circle is the right pick for very wide layouts (6–10 domains: 95% clean,
   median aspect 1.13).
2. Curling hurts small structures. Under 120 nt only 66% of arcs and 46% of circles are clean,
   and on 1-domain structures circles are clean only 47% of the time (the post-pass grinds up
   to 25 moves and fails). This is why `AUTO_D_MIN = 1` and why Auto must keep the Line
   fallback.
3. **DECIDED 2026-10-29 by the user: Auto optimises for a compact shape (ship the measured rule; Line stays one click away).** Original caveat: a lower aspect does not
   make nucleotides bigger. The curl adds 2–4× bbox area (median area per nt ×1.8–3.9), so in
   a square window the curled drawing fits at about the same scale as Line (0.77–1.05). In a
   16:10 landscape window it fits **24–34% smaller** (Line ahead in 90–100% of cases). If the
   goal is "biggest nucleotides at fit", Auto should stay Line, with Arc/Circle as explicit
   options. If the goal is "compact, roughly square drawing" (export, thumbnails, square
   panes), ship the rule above. The measured constants are the same either way. The open
   question is whether Auto curls at all.
4. Time: circle p95 > 3 s in 4 of 5 populated buckets, and the arc reaches 2.97 s. The 2 s
   post-pass budget is overshot because `_budget_exceeded` is checked only between accepted
   moves, and one candidate sweep on a large structure takes > 1 s. **WP5 needs a budget**:
   check it per candidate in the C++ post-pass and give Auto one total budget, since Auto can
   run Line + Circle + Arc in sequence. Line itself is the slowest piece above 600 nt (p95 5.7
   s / 18.8 s), which is outside this study's scope.
5. Arc plot (plan formula n·20 / (20·max span)): median aspect 1.68. Circle plot 1.0.

Display defaults (editor conventions, no measurement; for WP5/Phase 4): numbering interval 10
(< 300 nt), 20 (< 1000), 50 (< 3000), 100 otherwise; initial zoom = fit; level of detail:
letters when node radius ≥ 6 px, disks ≥ 1.8 px, lines below that (mockup renderer); default
node size 100% = node_r 10 engine units; pseudoknots default to Standard with routed lines, and
the dock offers Circle plot as the one-click alternative.

## WP4 results

2026-10-28, branch `cpp-layout-core`, uncommitted.

**Built.** `include/rna_layout/pipeline.hpp` + `src/layout_core/pipeline.cpp` (base helpers
`is_pseudoknot_free`, `has_empty_loop`, `params_at_node_r`, `adaptive_params`;
`rescale_coords`; `escalating_layout`; the post-pass gate; `largest_clean_node_r`;
`LayoutOptions` stub {`target`, `postpass_budget_s = 2.0`}; `LayoutResult`;
`layout_guaranteed` with tiers 2/3 as `TODO(WP6)`/`TODO(WP7)` stubs returning `nullopt`),
`include/rna_layout/fallback.hpp` + `src/layout_core/fallback.cpp` (`analytic_scale`,
`safe_fallback_layout`), `EngineError` in `types.hpp`, ctests `pipeline_test` and
`fallback_test`, bindings `layout_guaranteed_native(structure, node_r=10,
postpass_budget_s=2.0)` and `escalating_layout(structure, levels=(1.0,1.25,1.5))`,
`tests/test_pipeline_parity.py`, and `native_pipeline` in `benchmarks/engines.py`.

**Parity** (`test_pipeline_parity.py`, budget unbounded). All 45 Python
`production`/`fallback`/`empty` entries: tier, `node_r`, `flagged`, `num_overlaps` equal;
coordinates max |diff| 4.4e-11 (tolerance 1e-9; the 3,995-nt entry is a
constructive row, so its 1e-6 allowance is unused). The 15 constructive/pseudoknot entries
come back `flagged` from C++ (14 constructive -> C++ `fallback`; `baseline/trna_midsize` ->
`fallback`) and print as "pending WP6/WP7". `escalating_layout` equals all 56
`postpass.json` inputs to 1e-9. Hard set beyond the fixtures: 60 structures re-run with
unbounded budgets on both sides (below) gave max coordinate diff 9.1e-13 and identical radii.

**Hard gate** (`python -m benchmarks.hard_gate run --engine X --workers 10`, WP1 idle).
Clean structures per bucket:

| bucket | n | Python `production` (gate) | `native_pipeline` (gate) | both, budget unbounded + no 30 s kill |
|---|---|---|---|---|
| 300-600 | 200 | 190 | 194 | 194 = 194 |
| 600-1200 | 150 | 141 | 146 | 146 = 146 |
| 1200-4000 | 100 | 27 | 50 | 55 = 55 |

The raw gate columns differ by more than 1 per bucket, and none of it is libm: the
production engine is wall-clock dependent (2 s post-pass budget, 30 s per-structure kill),
and C++ is ~13x faster. Every disagreement was re-run deterministically
(`postpass_budget_s=None`, no kill, Python `PostPassEngine(EscalatingClearanceEngine(
PRODUCTION_CLEARANCE_LADDER), time_budget_s=None)` + `_largest_clean_node_r`): the 32
native-clean/Python-not rows (10 Python post-pass budget cut-offs, 22 Python 30 s
timeouts) are all Python-clean at the same radius; the 60 rows non-clean in both gates
agree 60/60 (55 non-clean on both sides, 5 ~3,600-nt rows clean on both sides at 13-19 s
in C++, which the 2 s budget under 10-worker load cuts short). No structure is clean in
Python and not in C++, and no clean structure got a different radius. Deterministic clean
rate is therefore identical in every bucket (395/450 = 87.8%). A first native gate run
showed 4 spurious timeouts on 1,465-1,500-nt rows (0.3 s each when re-timed); it
overlapped with a clang-tidy run and a pytest run under a load spike; the rerun (above)
has none.

**Timings** (single process, default 2 s budget): tRNA-Phe 76 nt <0.01 s, demo_241
0.01 s, 901 nt 0.53 s, 3,640 nt (production) 3.5 s, 2,952/3,995 nt (circle fallback,
flagged) 7.6 s. C++ vs Python production on the 32 re-run rows, unbounded budget,
10 parallel workers: median 13x (7-17x); median seconds C++/Python 0.69/8.3 (300-600),
1.1/15.8 (600-1200), 2.3/27.4 (1200-4000).

**Deviations.**
- `median_backbone_step` moved from `postpass.cpp`'s anonymous namespace into the public
  `postpass.hpp` API and reused by `rescale_coords`, instead of a second (`nth_element`)
  median; same value as `statistics.median`.
- `LayoutOptions` carries `postpass_budget_s` as well as `target` (step 4 of the port order
  needs it); WP5 extends the struct.
- As in Python, the escalation scores levels over the DEFAULT radius ladder and the
  post-pass gate checks at the fixed `PostPassConfig` radius (8/6/6); only the final radius
  search and the fallback use `LayoutOptions::target`. Faithful, but when WP5 adds a node
  size option these two should probably scale with the target.
- The binding's `node_r` builds `params_at_node_r(OverlapParams{}, node_r)` (half widths
  scale at 0.75); Python's `OverlapParams(node_r=x)` keeps half widths at 7.5. Identical at
  the default 10.
- Unbalanced or pseudoknotted input goes to the fallback with a greedy matched-`()` pair map
  (unmatched brackets unpaired), so `baseline/trna_midsize` (19 `(`, 20 `)`) works. Python's
  `get_pairmap_from_secstruct` has a legacy branch for tied unmatched counts that pairs
  crossing positions; not reproduced (it only affects the advisory report of a flagged
  result).
- `LayoutResult::witnesses` keeps the checker's order (not the Python re-sort): it is
  informational, nothing walks it.
- `rescale_coords`' zero-median error propagates as `std::invalid_argument`, as Python's
  `ValueError` escapes `layout_guaranteed` (never observed).
- `native_pipeline` (`benchmarks/engines.py`) returns only production-tier coordinates and
  raises `EngineError` otherwise, because the C++ circle fallback is often clean and would
  score as clean where Python `production` scores dirty; Python-dirty rows therefore show as
  errors in its gate output. `benchmarks/hard_gate.py` was run read-only (owned by WP1).
- The fallback "factor exactly 20" ctest uses `test_pair` on two non-adjacent disks (two
  consecutive nucleotides are excluded by the checker) and asserts `20 * (1 + 1e-6)`, the
  margin Python applies.
- clang-tidy cannot parse the macOS SDK headers with the installed toolchain (system header
  errors only); it reported no warnings in the new files. clang-format applied.

**Summaries.** ctest: `100% tests passed out of 23`. pytest: `test_pipeline_parity.py`
`118 passed in 193.12s`; `test_postpass_parity.py` + `test_overlap_native_parity.py` (rerun
after the `median_backbone_step` move) `196 passed, 3 skipped in 411.68s`.

## WP5 results

2026-10-29, branch `cpp-layout-core`, uncommitted.

**Built.** `include/rna_layout/layout_options.hpp` (enums `Exterior`/`Diagram`/
`Orientation`, `LayoutOptions` moved here from `pipeline.hpp` and extended with
`total_budget_s = 6.0`, `exterior`, `diagram`, `orientation`; the curl, Auto-rule,
diagram and orientation declarations), `src/layout_core/exterior_shape.cpp`
(`top_level_domains`, `curl_exterior_onto_arc`, `bbox_aspect`, `auto_curl_order`,
`choose_exterior`; constants `auto_d_min = 1`, `auto_a_line = 2.0`, `auto_a_circle = 3.0`
with a comment citing `layout_defaults_result.json`), `src/layout_core/diagrams.cpp`,
`src/layout_core/orient.cpp` (`principal_angle`, `orient_coords`, reusing
`postpass::rotate_range`), `bracket_pair_map` in `pair_table` (replaces the pipeline's private
`round_bracket_pair_map`), the pipeline wiring (`LayoutResult` gains `exterior_used`,
`diagram`, `aspect`), the per-candidate post-pass budget, ctests `exterior_shape_test`,
`diagrams_test`, `orient_test`, bindings (`layout_guaranteed_native(..., total_budget_s=6.0,
exterior="auto", diagram="standard", orientation="auto")` now also returns `pair_map`,
`exterior_used`, `diagram`, `aspect`; `curl_exterior_onto_arc`, `orient_coords`,
`choose_exterior`), `tests/test_layout_options_parity.py`, the WASM export
`rl_layout_guaranteed`, and `web/spike/{harness.mjs, fixtures.json,
add_guaranteed_fixtures.py}`. `benchmarks/engines.py`: `native_pipeline:EXTERIOR`
(default `line`).

**Pipeline semantics as built.** Line = WP4 unchanged. Arc/Circle: escalation output →
curl (lone-base step = 1.2 × median backbone step of that output = 24) → post-pass →
radius search; an explicit curl that is still dirty at the floor comes back
`engine_name = "production"`, `flagged`, reported at node_r 8. Auto: Line first; if Line is
clean and `auto_curl_order(n_domains, line_aspect)` names curls (Circle then Arc when
aspect ≥ 3, Arc when 2 < aspect < 3, none when ≤ 1 domain or aspect ≤ 2), each curl runs
only while `total_budget_s` (measured from the call's start) has time left and its post-pass
gets `min(postpass_budget_s, remaining)`; the first clean curl wins, else Line. If Line
itself is not clean, Auto behaves like Line (later tiers). Orientation is applied last to
every Standard result. Circle/arc plots skip the tiers.

**Parity.** `test_layout_options_parity.py` `141 passed`: curl Arc + Circle on all 60
pipeline fixtures (Python `_BASE_STEP` monkeypatched to 24) ≤ 1e-9; `orient_layout`
horizontal/vertical on 10 structures (2–400 nt) ≤ 1e-9; the Auto rule agrees with
`benchmarks.layout_defaults.choose_exterior` on all 553 measured WP1 rows.
`test_pipeline_parity.py` (now pinned to `exterior="line"`) `118 passed`; post-pass parity
unchanged after the budget change.

**Hard gate** (`python -m benchmarks.hard_gate run --engine native_pipeline:{line,auto}
--workers 10`, default budgets, nothing else running). Clean structures per bucket:

| bucket | n | Line (WP4 run) | Line (this run) | Auto run 1 | Auto run 2 |
|---|---|---|---|---|---|
| 300-600 | 200 | 194 | 194 | 194 | 194 |
| 600-1200 | 150 | 146 | 146 | 146 | 146 |
| 1200-4000 | 100 | 50 | 49 | 47 | 49 |

Auto run 1 lost bpRNA_RFAM_37048 (1,875 nt) and bpRNA_RFAM_9534 (1,499 nt) as gate errors;
both are clean under Auto when re-run (in isolation through the gate's own engine +
`_min_witnesses`: 0 witnesses at node_r 8.0 / 8.5, 3.0 / 2.4 s), and in the 10-worker
measurement below. The gate is wall-clock dependent (2 s post-pass budget under load,
30 s kill, and the gate's Python checker runs up to 9 radii on a curl that is clean only at
the floor), as WP4 found for Line. Run 2 equals Line in every bucket, with no row clean in
one and not the other. In the per-structure measurement (Line and Auto in the same process
for each structure), Auto loses no structure Line has clean: **clean rate Auto = Line**.

**Aspect and picks** (per-structure measurement, scratch script, 10 workers, default
budgets; aspect = bbox padded by node_r, of the returned drawing):

| bucket | n | clean Line/Auto/Arc/Circle | median aspect Line → Auto (all) | same, Line-clean only | aspect ≤ 2 Auto (Line), Line-clean | Auto picks L/A/C |
|---|---|---|---|---|---|---|
| 300-600 | 200 | 194/194/186/158 | 1.91 → 1.34 | 1.96 → 1.35 | 183 (103) of 194 | 109/31/54 |
| 600-1200 | 150 | 146/146/145/143 | 2.69 → 1.37 | 2.76 → 1.40 | 144 (47) of 146 | 49/41/56 |
| 1200-4000 | 100 | 49/49/42/52 | 1.00 → 1.00 | 4.61 → 1.12 | 49 (3) of 49 | 3/2/44 |

(The "all" median of 1200-4000 is 1.00 because 51 rows are the flagged circle fallback.)
Radius: of the 228 curled Auto results (Line drew only 1 of them at node_r 10), 43 are
drawn at a smaller radius than Line would be (36 of 85 at 300-600, mostly by 1.25), 39 at a
larger one, 146 equal. The WP1 rule only asks for "clean at some radius on the ladder".

**Timings** (wall seconds, same measurement; Line includes escalation and the fallback for
non-clean rows, which dominates the large bucket's tail):

| bucket | Line med/p95/max | Auto med/p95/max | Auto − Line med/p95/max | explicit Arc med/p95 | explicit Circle med/p95 |
|---|---|---|---|---|---|
| 300-600 | 0.26/0.94/15.0 | 0.28/0.85/14.2 | 0.02/0.22/0.32 | 0.36/2.06 | 0.42/2.30 |
| 600-1200 | 0.78/1.83/12.4 | 0.92/2.40/12.7 | 0.13/0.75/1.26 | 0.84/1.69 | 0.90/1.97 |
| 1200-4000 | 12.1/29.6/32.2 | 11.4/30.0/32.5 | 0.62/3.32/4.39 | 4.11/17.3 | 3.25/17.4 |

The curls' own cost is bounded: Auto adds at most 4.4 s over Line (total budget 6 s). The
slow tail is Line (escalation + circle fallback on rows that end flagged), which WP5 does
not change. Explicit Arc/Circle p95 in the large bucket is high for the same reason (it
includes the escalation and the fallback of non-production rows).

**WASM** (`emcmake cmake -B build-wasm -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build
build-wasm`, then `python web/spike/add_guaranteed_fixtures.py` and `node
web/spike/harness.mjs $PWD/build-wasm/rna_layout.mjs web/spike/fixtures.json`):

```
demo      n=  41  parity OK  (max|Δ|=1.1e-13, overlaps wasm=0 py=0)  layout wasm 0.1 ms vs native 0.0 ms  check wasm 0.65 ms vs native 0.19 ms
crw1068   n=1068  parity OK  (max|Δ|=8.3e-12, overlaps wasm=10 py=10)  layout wasm 3.9 ms vs native 1.4 ms  check wasm 7.88 ms vs native 5.17 ms
hard3995  n=3995  parity OK  (max|Δ|=3.9e-9, overlaps wasm=21 py=21)  layout wasm 60.0 ms vs native 23.9 ms  check wasm 26.95 ms vs native 27.26 ms
demo      guaranteed  parity OK  (max|Δ|=9.9e-14, production/line vs production/line, overlaps 0 vs 0, flagged false)  unbounded wasm 0.00 s vs native 0.00 s  budgeted wasm 0.00 s (native default 0.00 s)
crw1068   guaranteed  parity OK  (max|Δ|=2.7e-12, production/circle vs production/circle, overlaps 0 vs 0, flagged false)  unbounded wasm 0.41 s vs native 0.42 s  budgeted wasm 0.36 s (native default 0.41 s)
hard3995  guaranteed  parity OK  (max|Δ|=1.5e-11, fallback/line vs fallback/line, overlaps 11387 vs 11387, flagged true)  unbounded wasm 9.00 s vs native 8.48 s  budgeted wasm 5.78 s (native default 5.51 s)
ALL PARITY CHECKS PASSED
```

The guaranteed pipeline runs in WASM at about native speed (0.95–1.06×); hard3995 ends in
the flagged circle fallback until WP6 ports the constructive tier.

**Deviations.**
- **Curls run the post-pass ungated.** The plan said "curl, then run the post-pass gate";
  the gate skips layouts with > 20 witnesses. WP1 measured (and chose the Auto constants on)
  curls repaired by `remove_overlaps` unconditionally. On the hard set the gate cost clean
  curls: Circle 125 → 158 (300-600), 113 → 143 (600-1200), 48 → 52 (1200-4000); Arc 173 →
  186, 145 → 145, 41 → 42; p95 time +0.0–2 s. So curls call the post-pass directly; Line keeps
  the gate (Python parity).
- `total_budget_s` bounds only Auto's curl attempts (Line's leg and explicit curls are
  bounded by `postpass_budget_s`, as before). An explicit request should not silently stop
  short of a curl it was asked for; Line keeps Python parity.
- `rl_layout_guaranteed` takes `total_budget_s` after `postpass_budget_s` (10 args, not 9),
  so the harness can run both budgets unbounded for deterministic parity. Negative budget
  = unbounded. `out_meta` is `int32[8]`; `engine_code` 0 empty, 1 production, 2 fallback,
  3 circle_plot, 4 arc_plot.
- The binding's default is `exterior="auto"` (the plan's `LayoutOptions` default), so
  `test_pipeline_parity.py` now passes `exterior="line"`, and `native_pipeline` (gate engine)
  defaults to `line`.
- Diagrams: `flagged = num_overlaps > 0` instead of always false (never-silent contract): a
  circle plot below ~7 nt puts non-adjacent disks within 2·node_r (tested with `"..."`).
  Circle-plot spacing is the plan's radius `n·20/(2π)`, so the ARC length between
  neighbours is 20 (tested to 1e-9) and the chord is `2R sin(π/n)` < 20 (19.9994 at 241 nt).
- The mockup-curl ctest uses tolerance 0.005 (+1e-6), not 1e-6: the scene JSON stores
  coordinates rounded to 2 decimals (Python's own curl of the stored line differs from the
  stored arc/circle by 0.004997 max). Exact parity is the pytest's job.
- Enumerators follow the plan (`Exterior::Auto`, ...), not the snake_case convention:
  `auto` is a keyword.
- One header for all option geometry (`layout_options.hpp`), as the plan's file list has
  no separate headers for the curl, diagrams and orientation.
- Auto measures Line's aspect padded by the target node_r (as WP1); `LayoutResult::aspect`
  is padded by the result's own node_r.
- The diagrams' pair map reads every bracket family (`bracket_pair_map`, port of
  `parse_all_pairs`); the fallback's report still uses `()` only (Python parity).
- clang-format applied; clang-tidy still cannot parse the macOS SDK headers (as in WP4).

**Summaries.** ctest: `100% tests passed out of 26`. pytest: `test_layout_options_parity.py
test_pipeline_parity.py test_postpass_parity.py test_layout_defaults.py
test_golden_port_fixtures.py test_postpass.py` `446 passed, 3 skipped in 224.28s`. Harness:
`ALL PARITY CHECKS PASSED`.

## WP6 results

2026-10-29, branch `cpp-layout-core`, uncommitted.

**Built.** Five modules in `rna_layout::constructive`, each a header, a source and a ctest
mirroring its `tests/test_constructive_*.py`: `constructive_geometry` (port of
`geometry_helpers.py`), `constructive_envelope` (`envelope.py`; class `Envelope`),
`constructive_compaction` (`compaction.py`; `compact_layout`, `rigid_transform_range`,
`Deadline`, `PassStep` traces), `constructive_area_min` (`area_min.py`; `rotate_branches`),
`constructive_engine` (`engine.py`; `layout(structure, ConstructiveBudgets)` = 
`ConstructiveEngine().layout`, plus `build_verified` / `compact_or_keep` / `ShrinkTrace`
for the stage dumps). It throws `EngineError` with Python's messages wherever Python
raises it (over `max_nucleotides`, reach cap, no clean margin scale); a packer no-fit
(`PackerNoFit`, Python's bare `RuntimeError`) becomes `EngineError("angular packer gave
up: ...")`. Shared ctest helpers in `src/layout_core/tests/constructive_test_helpers.hpp`.
`try_constructive` in `pipeline.cpp` reuses WP4's radius search (now a generic
`at_largest_clean_radius(..., engine_name)`) and is the pipeline's tier 2. Bindings:
`constructive_layout`, `constructive_envelope`, `constructive_stages` (envelopes,
compaction steps, area-min choices, final coordinates), and the two constructive budgets
on `layout_guaranteed_native`. Fixture `tests/resources/golden_port/constructive.json`
(60 structures: coordinates or the `EngineError` message, 5 error rows = 1 pseudoknot + 4
reach cap; stages for 10 structures) with its manifest line; the other four hashes are
unchanged. `tests/test_constructive_parity.py` (C++ vs fixture, vs live Python, 42
synthetic structures for the degree-2 / margin > 1 paths no fixture pins, and stage-by-stage).
`test_pipeline_parity.py`: the 14 constructive rows are now compared; only
`baseline/trna_midsize` (pseudoknot, WP7) stays pending.

**Recursion is bounded by construction.** Python recurses once per nesting level (and
raises the recursion limit). The envelope fills every cache bottom-up in
`StructureTree::loops` post-order, so each memoised lookup finds its children done;
placement uses an explicit work stack; compaction and area-min walk explicit post-order
stacks. Call depth is constant, so a 4,000-nt chain does not overflow the native or
WASM stack.

**Exterior options and the constructive tier.** The constructive tier runs only when
the Line leg of tier 1 is not clean, so Auto behaves like Line there. It always draws
its own open line (`exterior_used = Line`). Arc and Circle do not apply to it, its budgets
(`LayoutOptions::constructive_budgets`, 8 s compaction / 4 s area-min, <= 0 = unbounded)
are separate from `total_budget_s`, and orientation still applies.

**Parity.** All 60 fixture structures match `constructive.json` at 1e-9, measured max
|diff| 0.0 to 3.6e-12. Stage dumps (envelope reaches and packings, compaction and
area-min steps, intermediate coordinates) match on the 10 stage structures. Live Python
with unbounded budgets agrees on all 60 plus 42 synthetic structures. The 14 pipeline
constructive rows match at 1e-9 (tier, `node_r`, `flagged`, coordinates); 10 of them are
compared against `constructive.json` rather than `pipeline.json` (see Deviations).

**Hard gate.** Scratch per-structure script, 10 workers, pseudoknots skipped (the hard
set has none). For each of the 450 structures it runs Python `layout_guaranteed` and C++
`layout_guaranteed_native(exterior="line")` in separate processes. Each cell shows clean
structures / constructive tier:

| bucket | n | Python, default budgets | C++, default budgets | Python, unbounded | C++, unbounded |
|---|---|---|---|---|---|
| 300-600 | 200 | 200 / 10 | 200 / 6 | 200 / 6 | 200 / 6 |
| 600-1200 | 150 | 150 / 10 | 150 / 4 | 150 / 4 | 150 / 4 |
| 1200-4000 | 100 | 89 / 51 | 89 / 42 | 89 / 34 | 89 / 34 |

The two unbounded columns re-run the 82 rows that either side sent to a tier other than
production. The other 368 rows were production-clean on both sides at the same radius.

- Clean counts match in every bucket under both budget settings.
- Constructive counts match exactly with the budgets removed: 0 rows differ in tier,
  `node_r` or cleanliness, and coordinates agree to 4.7e-10 (max over the 82 rows).
- All default-budget differences are time-limit artefacts, classified as in WP4:
  - **19 rows: Python constructive, C++ production.** Python's 2 s post-pass budget cut
    tier 1 short (Python took 11-104 s per row under load). Unbounded, both sides end
    production at the same radius.
  - **8 rows: constructive on both sides by default.** Both post-passes were cut short.
    Unbounded, both sides end production.
  - **38 constructive rows with different coordinates.** Python's own default-budget
    output differs from its unbounded output on every one, so its 8 s / 4 s passes were
    truncated. C++ was truncated too on 6 of them; on the other 32 it equals its own
    unbounded output.
- No row is a port bug.

`python -m benchmarks.hard_gate run --engine native_pipeline:line --workers 10` (production
tier only, unchanged by WP6): 194 / 146 / 48 clean (WP5: 194 / 146 / 49, wall-clock noise in
the large bucket as WP4/WP5 found).

**Speed.** C++/Python wall-time ratio for the constructive engine alone, run single-process
and sequentially on the 14 pipeline constructive rows:
- Median 0.101 (range 0.074-0.147) at the default budgets.
- Median 0.099 (range 0.054-0.117) unbounded.
- For example, 3,995 nt takes 1.4-1.7 s in C++ against 16.1-17.0 s in Python, and the
  slowest row (worst/55375, 3,122 nt) 5.6 s against 37.8-48.8 s.

Hard-set constructive rows, end to end (`layout_guaranteed`, 10 workers): median 0.156
(0.040-0.492, 52 rows) at the default budgets and 0.165 (0.075-0.373, 44 rows) unbounded.

**WASM.** Rebuilt `build-wasm`. With the old `fixtures.json` the harness failed only on
hard3995 `guaranteed`, which flipped tier from fallback to constructive (as in Python), so
I regenerated it with `python web/spike/add_guaranteed_fixtures.py` (hard3995:
constructive/line, 9.5 s native unbounded). Then
`node web/spike/harness.mjs $PWD/build-wasm/rna_layout.mjs web/spike/fixtures.json`:

```
demo      guaranteed  parity OK  (max|Δ|=9.9e-14, production/line vs production/line, overlaps 0 vs 0, flagged false)  unbounded wasm 0.00 s vs native 0.00 s  budgeted wasm 0.00 s (native default 0.00 s)
crw1068   guaranteed  parity OK  (max|Δ|=2.7e-12, production/circle vs production/circle, overlaps 0 vs 0, flagged false)  unbounded wasm 0.40 s vs native 0.54 s  budgeted wasm 0.40 s (native default 0.38 s)
hard3995  guaranteed  parity OK  (max|Δ|=1.5e-11, constructive/line vs constructive/line, overlaps 0 vs 0, flagged true)  unbounded wasm 9.73 s vs native 9.51 s  budgeted wasm 6.27 s (native default 5.38 s)
ALL PARITY CHECKS PASSED
```

(The three `layout` rows are unchanged from WP5.)

**Never-silent.**
- ctest: `constructive_engine_test` asserts that every C++ engine output is checker-clean
  or an `EngineError`, over fuzz, chains and near the reach cap. It also asserts that
  the pipeline answers tiny structures with clean `constructive` rows and checks that at
  least 2 such rows occurred.
- pytest: `test_golden_port_fixtures.py::test_constructive_rows_are_clean_or_refused`
  checks every fixture row, and the parity tests check each C++ result.

**Deviations.**
- **`pipeline.json`'s 10 large constructive rows are time-truncated.** They were
  generated with Python's 8 s / 4 s wall-clock compaction and area-min passes (under
  parallel generation load). They match no deterministic run, and their areas fall between
  the bounded and unbounded outputs. They are listed as `TIME_TRUNCATED_IDS` in
  `test_pipeline_parity.py`, which compares their coordinates against `constructive.json`
  (generated unbounded) and their metadata against `pipeline.json`. The other 4
  constructive rows equal `pipeline.json` directly. `pipeline.json` itself was not
  regenerated.
- **`math.hypot` is not libm `hypot`.** CPython uses its own correctly rounded
  `vector_norm`, which differs from macOS libm on 16% of random inputs. Ported as
  `geom::python_hypot` (Dekker split; 0 mismatches on 2,000,005 inputs) and used in
  `radial_dir`. This removed a 1.4e-8 drift on worst/42865 and 3.5e-9 on hard/42877; both
  are now exact.
- **`ConstructiveBudgets` added.** `LayoutOptions` gains `constructive_budgets` (Python
  binds them as function defaults). `layout_guaranteed_native` and `constructive_layout`
  take `compaction_budget_s` and `area_min_budget_s`, with `None` meaning unbounded.
- **WASM ABI change.** `rl_layout_guaranteed` gains `compaction_budget_s` and
  `area_min_budget_s` after `total_budget_s` (12 args; negative = unbounded), and
  `engine_code` 5 is `constructive`. Updated `harness.mjs` and `add_guaranteed_fixtures.py`
  to match.
- **The envelope fills caches eagerly.** It computes lateral reaches and degree-2 run
  lengths for every loop, where Python computes them on demand. These are pure functions
  of the tree, and the parity tests check that the packings are identical.
- **clang-tidy shape changes.**
  - `Envelope` and the pass states hold `const T*` instead of references.
  - The seam arc takes an `ArcSpan{start, end}`.
  - `tangential_half_width` takes a `StemAxis{anchor, dir}`.
  - `rigid_transform_range` takes `std::pair<int,int>` `(lo, hi)`.
  - `python_float_repr` and `format_3g` use `std::array`.
  - The one remaining warning in `geometry.cpp` (`is_to_the_right_point_vector`) predates WP6.
- **The fixture generator patches `__defaults__` to remove the budgets.**
  `golden_port_fixtures._unbounded_worker_init` sets `compact_layout.__defaults__` and
  `rotate_branches.__defaults__` to `(1.0, 0.0)`, because those budgets are bound at
  definition time. `test_constructive_parity.py`'s `unbounded_python` fixture does the
  same through monkeypatch.
- **No Python `area_min` test exists**, so `constructive_area_min_test` is contract-based:
  it checks that areas never grow, results stay clean or are kept, and the `PassStep`
  trace is consistent.
- **The compaction ctest does not assert a globally clean result.** Python's compaction
  does not promise one (the engine re-checks), so the ctest matches what the Python tests
  assert.
- `pipeline_test`: `"((()))"` now answers `constructive` (flagged, clean), as Python does.

**Summaries.**
- ctest: `100% tests passed out of 31`, after the clang-tidy fixes and clang-format.
- pytest on `test_constructive_parity.py test_pipeline_parity.py
  test_layout_options_parity.py test_postpass_parity.py test_structure_tree_parity.py
  test_golden_port_fixtures.py test_constructive_compaction.py
  test_constructive_engine.py test_constructive_geometry.py`: `1 failed, 1062 passed,
  3 skipped in 741.25s`.
  - The failure is
    `test_constructive_engine.py::TestNeverSilentOverlap::test_pinned_chain_near_ceiling_never_returns_silent_overlap`,
    a pure-Python test with a 20 s pytest-timeout.
  - It also fails alone: it ran 20.10 s, because Python's engine took 15.4 s and its
    checker 3.4 s.
  - No C++ is involved, and the Python files it exercises are unchanged from HEAD.
  - On the same structure, C++ `constructive_layout` gives identical coordinates (0.0
    difference) in 2.1 s.
- clang-tidy on `constructive_*.cpp`: no warnings.
- WASM harness: `ALL PARITY CHECKS PASSED`.

**Files.**
- New:
  - `include/rna_layout/constructive_{geometry,envelope,compaction,area_min,engine}.hpp`
  - `src/layout_core/constructive_{geometry,envelope,compaction,area_min,engine}.cpp`
  - `src/layout_core/tests/constructive_{geometry,envelope,compaction,area_min,engine}_test.cpp`
  - `src/layout_core/tests/constructive_test_helpers.hpp`
  - `tests/test_constructive_parity.py`
  - `tests/resources/golden_port/constructive.json`
- Edited:
  - `CMakeLists.txt`
  - `include/rna_layout/geometry.hpp`, `src/layout_core/geometry.cpp` (`python_hypot`)
  - `include/rna_layout/layout_options.hpp`
  - `include/rna_layout/pipeline.hpp`, `src/layout_core/pipeline.cpp`
  - `src/layout_core/bindings.cpp`, `src/layout_core/bindings_wasm.cpp`
  - `src/layout_core/tests/pipeline_test.cpp`
  - `benchmarks/golden_port_fixtures.py`
  - `tests/resources/golden_port/manifest.json` (one line)
  - `tests/test_pipeline_parity.py`, `tests/test_golden_port_fixtures.py`
  - `web/spike/harness.mjs`, `web/spike/add_guaranteed_fixtures.py`
  - `web/spike/fixtures.json` (regenerated)

## WP7 results

2026-10-29, branch `cpp-layout-core`, uncommitted.

**Built.** Seven modules in `rna_layout::pseudoknot`, each a header, a source and a ctest
mirroring its `tests/test_pseudoknot_*.py`: `pseudoknot_parsing` (`parsing.py`; reuses
`bracket_pair_map`), `pseudoknot_extraction` (`extraction.py`; exact branch-and-bound up to
`exact_cover_limit = 22`, greedy above), `pseudoknot_placement` (`placement.py`; PK-B then
PK-A, `max_pk_b_length = 6`, `cheap_routing_above_nt = 400`), `pseudoknot_proximity`
(`proximity.py`; reuses `structure_tree` branches), `pseudoknot_routing` (`routing.py`;
direct / staple / offset-staple ladders, `check_deadline` on `constructive::Deadline`),
`pseudoknot_validate` (`validate.py`; wraps the checker's `is_excluded`,
`disk_capsule_overlap`, `capsule_capsule_overlap`) and `pseudoknot_engine` (`engine.py`;
`layout_pseudoknot(structure, LayoutOptions, PseudoknotTrace*)`, `assert_round_trip`,
`clean_routed_lines`). The only checker change is two `PrimKind` labels, `pkbrung` and
`pkline` (string-sort order kept). `LayoutResult` gains `crossing_pairs` and
`crossing_lines` (`RoutedLine{i, j, points}` in `types.hpp`). `try_pseudoknot` in
`pipeline.cpp` is tier 3: `layout_pseudoknot`, or nothing on `EngineError` or
`std::invalid_argument` (Python's `ValueError`), as `_try_pseudoknot`. The time-budget
ctests take the budget as a parameter (`1e-9` s plus a sleep for "already past", since
`<= 0` means unbounded).

Bindings: `pseudoknot_stages` (every intermediate: pairs, stems, nested split, nested
layout and tier, biased coordinates, placement, result), `pseudoknot_bias`,
`pseudoknot_place_crossings`; `layout_guaranteed_native` gains `pseudoknot_budget_s`
(`None` = unbounded) and returns `crossing_pairs` and `crossing_lines = [(i, j, [(x, y),
...])]`. Fixture `tests/resources/golden_port/pseudoknot.json`: 208 rows (all 200
`pseudoknot_set.json`, the mockup's H-type demo `h_type_demo`, the 7 structures of
`tests/test_pseudoknot_engine.py` for PK-B coverage), every budget unbounded, stages for
10 rows (`PSEUDOKNOT_STAGE_IDS`). 0 error rows; nested tier `production` on all 208. One
manifest line added, the other five hashes unchanged. Generation: 4 min 15 s wall at 10
workers; no capping (Python unbounded per structure: median 5.4 s, max 56 s on
bpRNA_CRW_1328).

**Options and the pseudoknot tier.**
- Reached only for input that is not pseudoknot-free (as Python), after tiers 1 and 2.
- The nested subset goes through the whole C++ `layout_guaranteed` with `Exterior::Line`
  and `Diagram::Standard` (Python's `layout_guaranteed` has no exterior); `exterior_used`
  is Line. Arc / Circle / Auto do not apply, so `total_budget_s` is irrelevant here.
- Orientation is applied to the nested layout (inside its own `layout_guaranteed`), and the
  outer call skips `orient_coords` for `engine_name == "pseudoknot"`, so the routed staples
  stay axis-aligned and the lines stay on their nucleotides.
- Post-pass and constructive budgets pass through to the nested call;
  `LayoutOptions::pseudoknot_budget_s` (default 2 s, `<= 0` unbounded) bounds the
  placement, started after the nested layout and the bias, as in Python.
- `aspect` counts nucleotides only (routed lines can leave the bounding box).

**Parity.** All 208 fixture rows match at 1e-9: coordinates max |diff| 2.3e-13 (201 rows
bit-exact), routed vertices bit-exact (41 lines), pair maps, crossing pairs (2), flags,
`node_r`, overlap counts and nested tier exact. The 10 stage rows match every intermediate,
and the bias and placement alone match when fed Python's own inputs. Live Python
(unbounded) agrees on the 8 small rows and 28 synthetic structures (invalid characters, a
tied H-type, an unbalanced string, brackets without a crossing, a 420-nt repeat, 20 random
pseudoknots reaching PK-B, PK-A and unplaced). `test_pipeline_parity.py`: the
`baseline/trna_midsize` row now compares as a ported tier (it has no crossing; crossing
data also checked against live Python). Mockup: `pseudoknot_engine_test` reproduces
scene `pk` of `web_editor_scenes.json` (x, y within 0.005 of the 2-decimal scene, max
0.00496 = rounding; 7 pairs; 4 routed lines bit-exact; 0 overlaps; flagged).

**Pseudoknot gate.** `benchmarks/pseudoknot_gate.py run` gained `--engine native`
(`layout_guaranteed_native(exterior="line")`), `--unbounded`, `--out`, a fallback count and
per-structure seconds. 200 structures, 10 workers:

| run | errors | clean (unflagged) | flagged | fallback | silent | PK-B | PK-A routed | unplaced |
|---|---|---|---|---|---|---|---|---|
| Python, default budgets | 0 | 0 | 200 | 0 | 0 | 0 | 17 | 583 |
| C++, default budgets | 0 | 0 | 200 | 0 | 0 | 0 | 22 | 578 |
| Python, unbounded | 0 | 0 | 200 | 0 | 0 | 0 | 22 | 578 |
| C++, unbounded | 0 | 0 | 200 | 0 | 0 | 0 | 22 | 578 |

600 crossing pairs in all runs. Unbounded, 0 rows differ (flag, cleanliness, PK-B, PK-A,
unplaced, tier). By default 4 rows differ, all time-limit artefacts: bpRNA_CRW_10660
(Python 1 routed / C++ 3), 3920, 3921, 3925 (1 / 2). Python's 2 s placement budget ran out
(4.2-6.2 s per row under 10-worker load); Python unbounded gives exactly C++'s numbers, and
C++ default equals C++ unbounded on every row. No row is a port bug.

**Speed.** Per-structure wall time inside the gate (10 workers), C++/Python: median 0.069
(0.032-0.161) at the default budgets, 0.077 (0.013-0.150) unbounded. Medians: Python 5.96 s
/ 6.69 s, C++ 0.48 s / 0.51 s.

**WASM.** ABI additions:
- `rl_layout_guaranteed` gains `double pseudoknot_budget_s` after `area_min_budget_s` (13
  args; negative = unbounded); `engine_code` 6 = `pseudoknot`; `out_meta` grows to
  int32[11]: `[8]` crossing pairs, `[9]` routed lines, `[10]` total routed points.
- `int rl_last_crossing_pairs(int* out, int max_pairs)`: writes `(i, j)` pairs of the last
  call, returns the total.
- `int rl_last_crossing_lines(int* out_lines, double* out_points, int max_lines, int
  max_points)`: writes `(i, j, n_points)` per line and every vertex as `x, y`; returns the
  line count, or -1 if a buffer is null or too small.
- Both exported in `CMakeLists.txt`. `add_guaranteed_fixtures.py` adds three pseudoknot
  fixtures (`h_type_demo`, `trna_midsize`, `pk_b_rung`) and stores crossing data; the
  harness skips the puzzler check for them and compares crossing pairs exactly and routed
  vertices at 1e-6.

```
h_type_demo  guaranteed  parity OK  (max|Δ|=2.8e-14, pseudoknot/line vs pseudoknot/line, overlaps 0 vs 0, flagged true, crossing pairs 0, routed lines 4 max|Δ|=0.0e+0)
trna_midsize guaranteed  parity OK  (max|Δ|=2.4e-13, pseudoknot/line vs pseudoknot/line, overlaps 0 vs 0, flagged false, crossing pairs 0, routed lines 0 max|Δ|=0.0e+0)
pk_b_rung    guaranteed  parity OK  (max|Δ|=0.0e+0, pseudoknot/line vs pseudoknot/line, overlaps 0 vs 0, flagged true, crossing pairs 1, routed lines 0 max|Δ|=0.0e+0)
ALL PARITY CHECKS PASSED
```

**Never-silent.** `assemble` flags any routed line, unplaced stem, dropped line or dirty
full pair map. `pseudoknot_engine_test` checks seven structures with an independent oracle
(full pair map plus every line against the layout and each other); the parity tests assert
it on every C++ result; `test_golden_port_fixtures.py` on every fixture row; 0 silent in
all four gate runs.

**Deviations.**
- **Greedy extraction tie-break.** Above 22 involved stems the greedy pass breaks ties by
  ascending index (deterministic). Unreachable on the corpus (max 9 involved), so untested
  against Python.
- **Orientation skipped on the outer call** for the pseudoknot tier (see Options); Python
  has no orientation, and `Auto` is the identity for parity.
- **Fixture extras.** `pseudoknot.json` also holds the 7 engine-test structures (no corpus
  row draws a straight crossing connector).
- **`pipeline_test`.** `((..[[..))..]]` now answers `pseudoknot` (2 routed lines, keeps the
  tied later stem) and `((..))))..` answers an unflagged `pseudoknot`, as Python does.
- **The gate's native path** counts crossing pairs with Python's parser (pure, parity-tested).
- `test_pending_tiers_come_back_flagged` deleted (no pending tier left).

**Summaries.**
- ctest: `100% tests passed out of 38` (31 + 7), after clang-format; clang-tidy on
  `pseudoknot_*.cpp`: no warnings (SDK header noise aside).
- pytest on the WP7 gate list (`test_pseudoknot_parity.py test_pipeline_parity.py
  test_constructive_parity.py test_layout_options_parity.py test_postpass_parity.py
  test_structure_tree_parity.py test_golden_port_fixtures.py test_pseudoknot_*.py`,
  `-n 10`): `1 failed, 1032 passed, 3 skipped in 464s`. The failure is pure Python,
  `test_pseudoknot_time_budget.py::...::test_completes_within_budget[840nt]` (13.3 s against
  its 8 s wall-clock limit under 10-worker load); alone it passes (`3 passed in 12.7s`).
- WASM harness: `ALL PARITY CHECKS PASSED`.

**Unverified.** The greedy extraction path (above); a nested tier other than `production`
(all 208 rows and the synthetic set are production); an `EngineError` row
(`assert_round_trip` is only reachable through a bug, tested directly in ctest).

**Files.**
- New:
  - `include/rna_layout/pseudoknot_{parsing,extraction,placement,proximity,routing,validate,engine}.hpp`
  - `src/layout_core/pseudoknot_{parsing,extraction,placement,proximity,routing,validate,engine}.cpp`
  - `src/layout_core/tests/pseudoknot_{parsing,extraction,placement,proximity,routing,validate,engine}_test.cpp`
  - `tests/test_pseudoknot_parity.py`
  - `tests/resources/golden_port/pseudoknot.json`
- Edited:
  - `CMakeLists.txt`
  - `include/rna_layout/types.hpp` (`RoutedLine`)
  - `include/rna_layout/overlap_check.hpp`, `src/layout_core/overlap_check.cpp`,
    `src/layout_core/postpass.cpp` (`PrimKind::pkbrung`, `pkline`)
  - `include/rna_layout/layout_options.hpp`, `include/rna_layout/pipeline.hpp`,
    `src/layout_core/pipeline.cpp`
  - `src/layout_core/bindings.cpp`, `src/layout_core/bindings_wasm.cpp`
  - `src/layout_core/tests/pipeline_test.cpp`
  - `benchmarks/golden_port_fixtures.py`, `benchmarks/pseudoknot_gate.py`
  - `tests/resources/golden_port/manifest.json` (one line)
  - `tests/test_pipeline_parity.py`, `tests/test_golden_port_fixtures.py`
  - `web/spike/harness.mjs`, `web/spike/add_guaranteed_fixtures.py`,
    `web/spike/fixtures.json` (regenerated, 3 pseudoknot fixtures added)

## WP8 results

2026-10-30, branch `cpp-layout-core`, uncommitted.

**Entry.** `rna_draw/layout/__init__.py` is `layout_guaranteed(structure, *, exterior="auto",
diagram="standard", orientation="auto", node_r=10.0, **budgets) -> LayoutResult` over
`_layout_core.layout_guaranteed_native`, plus `UNBOUNDED` (all five budgets `None`). The
report is rebuilt from the C++ witnesses with the frozen `overlap.py` types
(`_build_report`). The only C++ change is in `bindings.cpp`: `layout_guaranteed_native` returns
`witnesses` (`witnesses_to_tuples`, shared with `check_overlaps_report`), and the docstrings
no longer point at the deleted Python pipeline.

**Callers.**
- CLI: `--exterior`, `--diagram`, `--orientation` replace `-engine`; the single-dash spellings
  are kept. `draw.py` and `document_render.relayout` use the entry defaults, so the CLI now
  draws Auto (it was always Line).
- GUI: `EditorModel.from_ss` / `relayout` take `layout_options` over
  `GUI_LAYOUT_OPTIONS = {"exterior": "line"}`; the GUI stays Line so its opt-in Compact toggle
  keeps meaning something. `compact_layout` is now `relayout(layout_options={"exterior": "arc"})`,
  behind the old no-op floors. `orient_layout` and `principal_angle` are kept: "radial"
  restores the baseline angle, which the C++ orientation option has no value for.
- The `engine` field is gone from the document schema; an old document's key lands in `extra`.

**Deleted** (by usage; nothing imports them):
- `rna_draw/layout/{structure_tree,postpass,production,fallback,arc_compact,pipeline,legacy,
  puzzler,native}.py`, `constructive/`, `pseudoknot/`.
- From `base.py`: `LayoutEngine`, `EngineError`, `EngineUnavailableError`,
  `iter_adaptive_params` and its constants.
- `resolve_engine`, `default_engine`, `production_engine`.
- 20 unit-test files. The contract tests are folded into `tests/test_layout_guaranteed.py`.
- `benchmarks/golden_port_fixtures.py`, and the live-Python halves of the parity tests.

**Moved, not deleted.** The polyline validator now lives in `rna_draw/validate.py`, because
the persistence check uses it. `rotate_range` and `witness_nucleotides` moved to
`gui/model/geometry.py`. The structure tree moved to `gui/model/structure_tree.py`: drawn
pair maps can hold PK-B pairs, which the C++ tree rejects.

**Benchmarks.** `engines.py` is only `native_pipeline[:EXTERIOR]` (the production tier of
the entry). `hard_gate.run_gate`, `pseudoknot_gate` and `quality_metrics` use `run_killable`.
`pseudoknot_gate` is C++ only. It counts crossing pairs as written pairs minus
(pair-map pairs − PK-B), which equals the old parser's count on every row (600 total).
`pipeline_qc` uses the entry. `qc_throughput` calls `plot_coords_puzzler_batch` directly.
`layout_defaults` now measures the three shapes through the entry and gains
`--limit`/`--out`; `AutoRule` and the Auto constants are kept, the curl constants deleted.

**Gates.**
- pytest `-n 10`: `1 failed, 1601 passed, 2 skipped, 22 subtests passed in 1933.41s`.
  - The failure is `test_overlap.py::TestPerformance::test_five_thousand_nt_completes_quickly`:
    6.4 s against its 5 s limit under load, with an unchanged test body.
  - Alone, `TestPerformance` gives `2 passed in 2.64s`.
  - 1,604 tests are collected, down from 2,736.
- ctest: `100% tests passed out of 38`.
- Hard gate, 10 workers, clean per bucket (300-600 / 600-1200 / 1200-4000):
  - Line 194 / 146 / 49 (WP6 48, WP5 49, WP4 50).
  - Auto 194 / 146 / 49 (WP5 47 and 49).
  - Unbounded, the 1200-4000 bucket has 55 production-tier rows under both Line and Auto.
    Every gate-clean row is among them; the other 6 are cut by the 2 s post-pass budget.
    So 48–50 is wall-clock noise, as WP4–WP6 found.
- Pseudoknot gate, C++ default and unbounded: 0 errors, 0 clean, 200 flagged, 0 fallback,
  0 silent, 0 PK-B, 22 PK-A routed, 578 unplaced, 600 crossing pairs (equal to WP7).
- `bench_speed check`: `golden check: 173/173 bit-identical`.
- WASM: `ALL PARITY CHECKS PASSED` (9 fixtures).
- `layout_guaranteed('((..))').engine_name` returns `production`.
- `layout_defaults --help` and `run --limit 5 --out <scratch>` both pass;
  `layout_defaults_result.json` is unchanged.

**Line counts.**
- `rna_draw/layout`: 8,027 → 283.
- `tests/*.py`: 16,833 → 12,362.
- `layout_defaults.py`: 615 → 561.

