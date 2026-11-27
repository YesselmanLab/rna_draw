# Plan v2: web editor with NO Python backend (C++ → WASM, TypeScript UI, Electron shell)

Status: APPROVED direction (user, 2026-10-27): "the large part should be in c++ and the bindings for
python and compile for typescript." Supersedes v1 (Python sidecar), which the user rejected.
Svelte and the mockup list are my defaults; the user has not objected. Execution starts with Phase 0 + Phase 1.

## Where we are (handoff, 2026-11-27)

Read this first on a new machine. Memory files under `~/.claude/projects/` do NOT sync between
machines; this section and the two plan files are the durable record.

**State.** Phases 0, 1 and 2 are done. Phase 2 (port every Python layout tier to C++) was executed
as work packages WP0–WP8 by Opus agents from `.claude/plans/phase2-engine-port-plan.md`; every WP
has a "WP… results" section there with exact gate totals, deviations from the plan, and the files it
touched. Phases 3–5 have not started. Nothing of Phase 3 exists yet (no `web/src`, no `package.json`);
`web/spike/` holds only the WASM parity harness.

**What exists now.**
- One C++ entry `rna_layout::layout_guaranteed(structure, LayoutOptions)` (`include/rna_layout/
  pipeline.hpp`, `layout_options.hpp`) serving all four tiers (production + post-pass, constructive,
  pseudoknot, circle fallback), exterior Line/Arc/Circle with the measured Auto rule, circle plot, arc
  plot, orientation, and per-stage wall-clock budgets (≤0 = unbounded).
- Python: `rna_draw.layout.layout_guaranteed(ss, *, exterior="auto", diagram="standard",
  orientation="auto", node_r=10.0, …budgets)` backed by pybind11 `_layout_core.layout_guaranteed_native`.
  `rna_draw/layout/` is 283 lines (`__init__.py`, `base.py`). The Python engines and their unit tests are
  deleted; the frozen checker `rna_draw/overlap.py` and all `tests/test_*_parity.py` remain, comparing
  C++ against the frozen golden JSON in `tests/resources/golden_port/` (17 MB, never regenerate; the
  generator was deleted with its Python oracle, provenance in the phase-2 plan "WP0–WP3 results").
- WASM: flat C ABI in `src/layout_core/bindings_wasm.cpp`. `rl_layout_guaranteed(structure, node_r,
  exterior, diagram, orientation, postpass_budget_s, total_budget_s, compaction_budget_s,
  area_min_budget_s, pseudoknot_budget_s, out_x, out_y, out_meta[11])`; engine codes 0 empty,
  1 production, … 5 constructive, 6 pseudoknot (table in the header comment); `rl_last_crossing_pairs`,
  `rl_last_crossing_lines` for pseudoknot connectors; `rl_check_overlaps_count/_report`, `rl_last_error`.
  Harness: `node web/spike/harness.mjs $PWD/build-wasm/rna_layout.mjs web/spike/fixtures.json`.
- GUI (PySide6, to be deleted in Phase 5) still works and is rebound: `EditorModel.from_ss` pins
  exterior Line (`GUI_LAYOUT_OPTIONS`), Compact = relayout with exterior "arc". CLI default exterior is Auto.
  `engine` field dropped from the document schema. Structure tree kept in `rna_draw/gui/model/
  structure_tree.py` (GUI pair maps may hold PK-B pairs the C++ tree rejects).
- Mockups (approved 2026-10-28): `.claude/mockups/web_editor_template.html` + `web_editor_scenes.json`
  (keys `trna`, `big`, `pk`, `layouts`) → `web_editor_batch3.html`. Design decisions in "Decisions" below
  and Phase 4.

**Toolchain used (macOS, Oct 2026).** Python 3.11 (`py3` env), CMake 4.4, Ninja, Emscripten 6.0
(`emcc` from Homebrew), Node 26, pybind11 via pip. Build and verify on a fresh clone:

```
pip install -e . --no-deps -q
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build
ctest --test-dir build                                      # expect 38/38
pytest -q -n 10                                             # expect ~1601 passed; one 5 s perf test
                                                            # in test_overlap.py is load-sensitive
emcmake cmake -B build-wasm -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build-wasm
node web/spike/harness.mjs $PWD/build-wasm/rna_layout.mjs web/spike/fixtures.json   # ALL PARITY CHECKS PASSED
python -m benchmarks.bench_speed check                       # 173/173 identical
python -m benchmarks.hard_gate run --engine native_pipeline:line --workers 10   # 194/146/49 clean
python -m benchmarks.pseudoknot_gate run --engine native --workers 10          # 22 routed, 0 silent
```

**Final Phase 2 gate numbers (2026-10-30).** ctest 38/38; pytest 1601 passed / 1 load-sensitive;
hard gate Line and Auto 194 / 146 / 49 clean per bucket (300–600 / 600–1200 / 1200–4000 nt), identical
to Python once Python's time budgets are removed; pseudoknot gate identical to Python (200 structures,
22 routed, 578 unplaced, 0 silent); speed vs Python 7–17× production, ~10× constructive, ~14× pseudoknot;
WASM runs at native speed.

**Open items / known caveats.**
- Auto sometimes settles on a node radius one step smaller than Line would (43 of 228 curls on the
  hard set); the WP1 rule only asks "clean at some radius". Candidate tie-break: prefer the larger radius.
- Greedy stem-extraction path above 22 involved pseudoknot stems is untested (corpus max 9).
- `quality_metrics.py` and `pipeline_qc.py` were only smoke-tested after the rebind (2 structures/bucket).
- The GUI was not exercised by hand after the rebind; automated GUI tests pass.
- Leanness debt: provenance comments in `bindings.cpp` ("C++ port of rna_draw.layout.X") refer to deleted
  modules.

**Next step: Phase 3** (below). Start with `web/` scaffolding (Vite + TypeScript + vitest, Svelte per
"Decisions"), load the WASM module from `build-wasm`, port `rna_draw/gui/model/` module by module with
golden fixtures exported from the Python model, and gate on the never-silent invariant through the WASM
checker. The same agent pattern as Phase 2 (one detailed WP plan, one Opus agent per WP, each gated by
tests, agents never commit) worked well.

## Goal

- The editor is a **static web app**: TypeScript UI + the layout/checker core compiled to
  **WebAssembly**. No server, no Python process. The same files run in a browser tab (any
  static host, including GitHub Pages) and inside an **Electron** shell that only adds native
  menus, file dialogs and an installer.
- **Python shrinks to library + CLI + static Jupyter output** (PNG/SVG via the existing
  matplotlib path). No widget, nothing interactive. Python calls the same C++ core through
  pybind11, as it does today.
- **Mockups first.** Every screen is agreed as an HTML mockup before it is built.
- Delete all PySide6 code and tests.

## The question that decides everything: where does layout run?

| Code | Today | LOC | WASM-ready? |
|---|---|---|---|
| Turtle + puzzler resolver + overlap checker (native twin) + batch | C++17, `src/layout_core`, pybind11 bindings | ~9,700 (+3,200 tests) | **Yes, as is.** Only standard headers; the sole non-portable bit is `std::thread` in the two `*batch*` files (QC harness), excluded from the web build |
| Post-pass, constructive fallback engine, pseudoknot engine, arc compaction, structure tree, circle fallback, tier orchestration + adaptive node_r | Python, `rna_draw/layout/` | ~7,000 to port (postpass 828 · constructive 3,377 · pseudoknot 1,664 · arc_compact 268 · structure_tree 295 · fallback 245 · pipeline/production ~400) | Must be ported: to C++ (one engine) or TypeScript (second engine) |
| Frozen Python reference checker (`overlap.py`, `geometry.py`, `spatial_hash.py`) | Python | 918 | Stays Python as the CI arbiter; the C++ twin is already parity-tested (`test_overlap_native_parity.py`) |
| Editor model (selection, rigid moves, hinge, undo, style, document IO, reactivity, pair symbols, scope) | Python, `rna_draw/gui/model/` + `hinge.py` | ~3,500 | Port to TypeScript (it is UI state logic; only the never-silent check calls the core) |
| Parsers: `.dbn/.ct/.bpseq/FASTA`, reactivity sniffing loader, `.rnadoc.json` schema, style presets | Python | ~1,500 | Port to TypeScript (trivial, data-shaped); Python keeps its copies for the CLI |

**Answer to "convert the C++ to TypeScript or take the compiled version?": take the compiled
version.** Emscripten compiles the existing core to WASM with an `embind` binding file that
mirrors `bindings.cpp` (~150 LOC). Hand-porting 9,700 LOC of C++ to TS would be slower to
write, slower to run, and would fork the engine.

**The real choice is the 7,000 LOC of Python layout tiers. Recommendation: port them to
C++, once.** Then there is exactly one layout engine. Python gets it through pybind11, the
web through WASM, and the 7,000 LOC of Python are deleted. Porting them to TypeScript
instead would ship the web app a little sooner but leave two engines (Python and TS) that
must agree forever; the lab's CLI figures and editor figures must match, so that is a
standing cost, not a one-time one. The roadmap already lists this ("Portable core: C++ →
native + WASM").

Verification of the port is strong: Python outputs are the golden reference
(`tests/resources/layout_baseline.json`, `benchmarks/hard_set.json`,
`benchmarks/pseudoknot_set.json`, `hard_gate.py`), and the frozen Python checker re-gates
every C++ result in CI. The core already pins `-ffp-contract=off`; WASM has no FMA, so
native and web coordinates should agree to ~1e-12 (compare with a tolerance, never bitwise:
libm `sin`/`cos` may differ in the last ulp).

## Target architecture

```
web/                              one static bundle (Vite + Svelte + TypeScript)
  src/engine/   rna_layout.wasm + embind glue: layout(ss, params) → coords, check(x,y,pairs) → report
  src/model/    EditorModel port: selection · rigid moves + hinge · undo · style · document · reactivity · pairs · scope
  src/render/   Painter interface → Canvas2D (screen, layered) + SVG builder (export): spheres/letters, rungs, routed lines, rings/halos, numbers, legend
  src/ui/       mode shell (Stylize · Arrange · Build), panels, popovers — built from the approved mockups
  src/io/       parsers (.dbn/.ct/.bpseq/FASTA/.rnadoc.json/.rnastyle.json/reactivity), SVG/PNG export
electron/                         thin shell: BrowserWindow → web/dist, native menus, dialogs, electron-store, electron-builder
src/layout_core/ + include/       the ONE C++ engine (today's core + the ported tiers)
  bindings.cpp (pybind11)  ← Python   |   bindings_wasm.cpp (embind) ← web
rna_draw/                         Python = thin: parse args → C++ layout → matplotlib PNG/SVG (CLI + Jupyter static)
```

Runtime path in the editor: open file → parse in TS → `engine.layout()` in WASM (worker
thread for large structures, progress to the UI) → model holds coords → every committed
edit calls `engine.check()` in WASM (sub-millisecond for 5,000 nt; the drag loop stays
in-process exactly like Qt today, no socket) → dynamic canvas layer redrawn.

## Decisions

| # | Decision | Why |
|---|---|---|
| D1 | No backend process. Core = C++ compiled to WASM; UI + editor model = TypeScript | User requirement; also the fastest possible drag loop (in-process) and a static deploy |
| D2 | Port the Python layout tiers to C++ (not TS); delete the Python versions after golden parity | One engine for CLI and editor; −7,000 LOC Python; aligns with the 1M-QC throughput goal |
| D3 | Svelte 5 + Vite + TypeScript for the chrome; the drawing is a **Canvas2D renderer** behind a small `Painter` interface with two backends (Canvas2D for the screen, an SVG string builder for export) | User: "speed is going to be important for large structures." 5,000 nt is ~20k primitives: Canvas draws that in a few ms, an SVG DOM of 20k nodes does not stay smooth under drag. Same draw calls feed both backends, so the export cannot drift from the screen. The mockups' HTML/CSS still port verbatim into Svelte for the panels |
| D4 | WASM runs in a Web Worker for `layout()`; `check()` runs on the main thread from a second instance; coordinates live in typed arrays on the WASM heap | Layout of a 3,000-nt structure can take seconds and must not freeze the UI; the check is microseconds and is needed synchronously per frame; no per-frame copying. No SharedArrayBuffer (it needs COOP/COEP headers a static host may not set) |
| D5 | Exports in the browser through the same `Painter` calls: SVG backend for vector, Canvas at a scale for PNG; editor-only marks skipped | Deletes `svg_export.py`/`raster_export.py`; what you see is what you export |
| D6 | Electron = shell only (menus, dialogs, `electron-store`, installer). Browser build = the same `web/dist` | No sidecar to manage; one bundle, two hosts |
| D7 | Jupyter = static. `rna_draw.draw(...)` as today, plus a tiny `_repr_svg_`/`display()` helper only if wanted | User: "doesn't have to be interactive" |
| D8 | Mockups before code, every phase, published as Artifacts | User: "lots of mockups in the web format"; matches how decisions have been made on this project |
| D9 | Repo layout: `web/`, `electron/`, one root `package.json` workspace; `rna_draw/gui/` deleted outright (nothing of it survives in Python) | Single clone, single CI |

Resolved: D2 confirmed by the user (C++ engine, pybind11 for Python, WASM for TypeScript).
Still open, defaults in force: Svelte over React; the mockup list below.

## Speed budget for large structures (user requirement, 2026-10-27)

Target: 5,000 nt (the locked upper bound) stays interactive; 3,024 nt (the benchmark rRNA)
feels instant.

| Stage | Budget | How |
|---|---|---|
| Initial layout | < 2 s for 3,000 nt, < 5 s for 5,000 nt, never blocking the UI | All tiers in C++/WASM (today's Python tiers are the slow part: the ~8 s load was Python); runs in a worker with progress and cancel |
| Per-frame overlap check during a drag | < 1 ms at 5,000 nt | The existing C++ checker (spatial hash, ~O(n)); optional later: incremental check of only the moved slice against the rest (the core already has `deltas`/broad-phase pieces) |
| Rigid move + hinge redistribution | < 0.5 ms | TS over typed arrays; touches only the selected slice and its loop |
| Redraw during drag | < 4 ms at 5,000 nt (60 fps with headroom) | Two canvas layers: a cached static bitmap of everything not moving, and a dynamic layer redrawn each frame with only the selected slice + loop + its rungs. Drag cost becomes independent of n |
| Pan / zoom | GPU-composited | Transform the cached bitmap during the gesture; re-rasterize at the new scale on gesture end |
| Hit-testing | O(1) per event | Uniform grid over nucleotide centers in TS, rebuilt on commit (not per frame) |
| Full redraw (style change, relayout) | < 20 ms at 5,000 nt | Single pass over typed arrays; letters mode caches glyph metrics per font size |
| Memory | trivial | 5,000 nt × (x, y, fill, flags) in typed arrays; no per-nucleotide objects in the hot path |

Phase 1 measures the layout and check numbers; Phase 4 measures the render numbers on the
3,024-nt and a synthetic 5,000-nt structure before any panel work starts. A number over
budget blocks the phase.

## Phases

Branch `web-editor` off `cpp-layout-core`. Phases 1 and 2 are independent and can run in
parallel; Phase 3 needs Phase 1; Phase 4 needs the mockups.

### Phase 0 — Mockup sprint (1–2 sessions, no code)

Seed: `.claude/mockups/modes_interactive.html`, `stylize_redesign.html`,
`stylize_styles.html` (authoritative tokens and the Stylize spec). Produce, as interactive
HTML Artifacts for sign-off:

1. App shell × 3 modes (Stylize / Arrange / Build) at desktop width, dark and light.
2. Landing / empty state: drop a file or paste a structure; recent files (Electron).
3. Arrange in action: helix selected with pivot, rotation arc, nudge pad, versions list.
4. Overlap flagged state: red halos + status verdict + "highlight only after drag".
5. Large structure (3,000 nt): zoom levels, minimap or none, residue numbers.
6. Stylize details: style gallery thumbnails, LW popover, selection card + breadcrumb,
   Data overlay loader with column mapping, color-bar legend.
7. Build mode: structure + sequence input, Draw, future stubs greyed.
8. Export dialog (SVG/PNG/scale/transparent) and Open flow (browser file picker vs Electron).
9. Electron chrome (native title bar, menus) vs browser chrome (in-app menu bar).
10. Loading state during WASM layout (progress, cancel).

Status 2026-10-28: all ten screens exist in ONE switchable artifact
(https://claude.ai/artifact/LvAUaKoPxoQhLjmsoHvffx; source `.claude/mockups/web_editor_template.html` +
`web_editor_scenes.json` → `web_editor_batch3.html`). Batch 1 was rejected as packed/confusing with a
poor RNA; batches 2–3 draw real engine scenes (tRNA-Phe, 1,068-nt CRW_7546, a 52-nt H-type pseudoknot)
and cut each dock page to one selection line + ≤3 sections. All ten approved 2026-10-28; an eleventh screen, Layouts, added the same day for the layout-options request (awaiting verdict).

Gate: user approves each; approved files move into `.claude/mockups/` as the spec.

### Phase 1 — WASM build of the existing core (1 session) — SPIKE DONE 2026-10-27

1. DONE. `brew install emscripten` (emcc 6.0.13, tracked in the yadm Brewfile). `CMakeLists.txt`
   now has an `if(EMSCRIPTEN)` branch: target `rna_layout_wasm` → `rna_layout.mjs` + `.wasm`
   (`-O3 -ffp-contract=off -fwasm-exceptions`, `-sMODULARIZE -sEXPORT_ES6
   -sEXPORT_NAME=createRnaLayout -sALLOW_MEMORY_GROWTH`); the pybind11 module, ctest loop and
   the std::thread batch files are native-only. Build: `emcmake cmake -B build-wasm -G Ninja
   -DCMAKE_BUILD_TYPE=Release && cmake --build build-wasm`.
2. DONE, as a flat C ABI instead of embind (zero-copy, no C++ runtime bindings):
   `src/layout_core/bindings_wasm.cpp` exports `rl_layout_puzzler`, `rl_check_overlaps_count`,
   `rl_check_overlaps_report`, `rl_last_error`, `rl_structure_length`; the caller owns every
   buffer on the module heap (`_malloc`/`HEAPF64`/`HEAP32`), errors return -1 + message.
3. Node harness (scratchpad `wasm/harness.mjs`, to become the vitest in `web/src/engine/`)
   against fixtures dumped from `_layout_core.plot_coords_puzzler_full` /
   `check_overlaps_count`.
4. Measured (Apple Silicon, node 26, single run, native = the pybind11 module):

   | Structure | n | Coord parity max abs delta | Overlap count parity | Layout wasm / native | Full check wasm / native |
   |---|---|---|---|---|---|
   | DEMO | 41 | 1.1e-13 | 0 = 0 | 0.1 ms / 0.04 ms | 1.5 ms / 0.19 ms |
   | bpRNA_CRW_7546 | 1,068 | 8.3e-12 | 10 = 10 | 10.6 ms / 1.4 ms | 18.4 ms / 5.2 ms |
   | hard_set 3,995 nt | 3,995 | 3.9e-9 | 21 = 21 | 128 ms / 24 ms | 70 ms / 27 ms |

   Module size: 125 KB wasm (52 KB gzipped) + 10 KB loader. The 3.9e-9 drift on the 3,995-nt
   case is libm (musl sin/cos in Emscripten vs. macOS libm) accumulating over a long exterior
   chain, not logic: witness counts match exactly. Parity gate for the TS tests: 1e-6
   absolute on coordinates, exact on witness keys. WASM is ~5x slower than native on layout
   and ~2.5x on the check; both sit far inside the budget (5,000 nt layout < 5 s; the per-frame
   drag check is the incremental slice check, not this full pass). The 1,068-nt check at
   18 ms is the number to beat with the incremental path before Phase 4's drag loop.

Gate met for the numbers. Still open from this phase: the throwaway Canvas2D draw of a
5,000-nt result (the mockup page draws 1,068 nt in ~3 ms with level-of-detail; the 5,000-nt
measurement moves to the Phase 4 renderer spike).

### Phase 2 — Port the Python layout tiers to C++ (4–6 sessions) — DONE 2026-10-30

Done (WP0–WP8, `phase2-engine-port-plan.md`). `rna_draw.layout.layout_guaranteed` now
runs on the C++ entry, and the Python tiers are deleted. Final gates:
- **Hard gate** (10 workers, pseudoknots skipped), clean per bucket (300-600 / 600-1200 /
  1200-4000):
  - Line 194 / 146 / 49.
  - Auto 194 / 146 / 49.
  - The large bucket moves between 48 and 50 across runs because of the 2 s post-pass
    budget. Unbounded, 55 rows reach production under both shapes.
- **Pseudoknot gate**, C++ default and unbounded: 200 flagged, 0 silent, 0 fallback,
  0 PK-B, 22 PK-A routed, 578 unplaced, 600 crossing pairs.
- **Speed, C++ vs Python:**
  - Post-pass (WP3): 13× on 3,995 nt.
  - Production (WP4): median 13×.
  - Options (WP5): WASM runs at 0.95–1.06× native.
  - Constructive (WP6): median 0.10×, i.e. about 10× faster.
  - Pseudoknot (WP7): median 0.069×, i.e. about 14× faster.
- **Tests:**
  - ctest: 38/38.
  - pytest: 1601 passed, 2 skipped. One load-timing failure in `test_overlap`'s 5,000-nt
    check passes when run alone.
  - `bench_speed check`: 173/173 bit-identical.
  - WASM harness: all parity checks pass.


Order by dependency and by how often each tier fires:

1. `structure_tree` + `postpass` (tier-1 polish, fires on every clean layout).
2. Adaptive node_r search + tier orchestration (`pipeline.layout_guaranteed`,
   `production.EscalatingClearanceEngine`/`PostPassEngine`) → one C++ entry
   `layout_guaranteed(ss, params) → LayoutResult{x, y, node_r, flagged, engine_name,
   pair_map, crossing_pairs, crossing_lines, report}`.
3. Layout options (NEW 2026-10-28, user: "we will need some more layout options like
   circle instead of straight line"). One `LayoutOptions` struct on the single entry,
   identical through pybind11 and WASM:
   - `exterior = Auto | Line | Arc | Circle` — shape of the exterior loop in the standard drawing.
     Auto (measured, WP1 results in `phase2-engine-port-plan.md`): Line if ≤ 1 top-level
     domain or Line aspect ≤ 2.0; else Circle if Line aspect ≥ 3.0 and the circle is clean;
     else Arc if clean; else Line (aspect ≤ 2: 43% → 93%, clean 100% → 100%; caveat: in a
     16:10 window curls fit ~30% smaller than Line, so whether Auto curls is a user call).
     Line is today's pipeline. Arc and Circle port `arc_compact.curl_exterior_onto_arc`
     (psi = π, and 2π minus a 5′/3′ gap) and run it INSIDE the pipeline: tier layout →
     curl → post-pass → frozen check. Today's Python "Compact layout" curls after the
     pipeline with no repair, which is why it leaves witnesses (CRW_7546: 2 at arc and
     circle; RFAM_40397: 51/76). The post-pass is what makes these first-class options. Measured 2026-10-28 on a
     241-nt seven-domain demo: at node_r 10 the curl's 20-unit exterior base step
     breaks the 17.5 disk/backbone clearance (38 arc / 56 circle witnesses, all depth
     0.3); step 24 is clean with no post-pass. The port must derive the step from the
     pipeline's spacing (≥ 2.4 node_r), not hard-code 20.
   - `diagram = Standard | CirclePlot | ArcPlot` — circle plot (residues on one circle,
     pairs as chords) and arc plot (residues on a line, pairs as arches). Pure O(n)
     geometry, spacing clean by construction; chords/arches cross by design so only the
     disk/backbone part of the checker applies. Both show pseudoknots without routing.
   - `orientation = Auto | Wide | Tall` — rigid principal-axis rotation of the result
     (port of `gui/model/arrange.orient_layout`; replaces `LAYOUT_TEMPLATES`
     radial/horizontal/vertical, which were never engine templates).
   Delete `arc_compact.py`, `LayoutOpsMixin.compact_layout/orient_layout` once rebound.
   Status 2026-10-29: DONE in C++ (WP5, `phase2-engine-port-plan.md` "WP5 results"):
   `LayoutOptions{exterior, diagram, orientation, total_budget_s}` through pybind11 and the
   WASM export `rl_layout_guaranteed`; Auto ships WP1's rule (user decision: compact shape);
   hard-set clean rate Auto = Line, median aspect 1.91/2.69 → 1.34/1.37 at 300-600/600-1200.
   Python deletions wait for the rebind (WP8).
4. Circle `SafeFallbackEngine` (analytic radius).
5. Constructive engine (envelope, geometry_helpers, compaction, area_min, engine).
   Status 2026-10-29: DONE in C++ (WP6, `phase2-engine-port-plan.md` "WP6 results"): tier 2 of
   the C++ pipeline and WASM; 1e-9 parity on all 60 fixtures. With budgets removed, the
   hard-set clean and constructive counts equal Python's in every bucket. About 10x faster.
6. Pseudoknot engine (parsing, extraction, placement, proximity, routing, validate).
   Status 2026-10-29: DONE in C++ (WP7, `phase2-engine-port-plan.md` "WP7 results"): tier 3 of
   the C++ pipeline and WASM (crossing pairs and routed lines exported); 1e-9 parity on all 208
   fixture rows; unbounded pseudoknot-gate counts equal Python's on every row. About 13x faster.
7. Rebind through pybind11; `rna_draw.layout` becomes a thin shim; delete the Python
   implementations and their unit tests once golden tests pass; keep the frozen Python
   checker and the parity/gate tests.
   Status 2026-10-30: DONE (WP8, `phase2-engine-port-plan.md` "WP8 results").

Each step: golden test against Python output on `layout_baseline.json` + the benchmark sets
(tolerance 1e-9), frozen-checker gate, ctest unit tests in the existing style. The never-
silent contract is asserted in C++ tests and re-asserted from Python.

Gate: `benchmarks/hard_gate.py` numbers unchanged (clean rate per size bucket); Python
layout package reduced to bindings + types.

### Phase 3 — TypeScript editor model (2–3 sessions)

Port `rna_draw/gui/model/` + `hinge.py` module by module (same names: `selection`,
`transform`, `arrange`, `style`, `history`, `io`, `reactivity`, `pairs`/`basepair`,
`scope`, `hinge`), `scene.py`, `document_schema.py`, `io_formats.py`,
`reactivity/*`, `style_presets.py`. Golden tests: the Python model's `scene()` for a set of
(structure, ops) sequences is exported as fixtures; the TS model must reproduce them.
Matplotlib colormaps used for data coloring (`Reds` etc.) → `d3-scale-chromatic`
equivalents or embedded 256-entry tables.

Gate: TS model passes the exported fixtures; never-silent invariants tested (a committed
move can never report clean while the WASM checker has witnesses).

### Phase 4 — UI from the mockups (4–6 sessions)

Renderer first, measured against the speed budget before any panel work: `Painter`
interface + Canvas2D backend with the static/dynamic layer split + SVG backend for export
(spheres/letters, rungs from the `DrawSpec` table, routed lines, rings/halos, numbers,
highlights, legend, dot grid, themes) → view (pan, wheel/pinch zoom with the `[0.05, 50]`
clamp, `+`/`−`, Fit, Zoom to selection) → gestures gated by mode flags
(click/widen/shift/box/pair, rotate-drag with clamp, residue drag, nudge keys, undo/redo)
→ shell and panels exactly per the approved mockups → export → open/save.
Arrange dock "Layout" section per the Layouts mockup screen (2026-10-28): Drawing
(Standard / Circle plot / Arc plot), Exterior loop (Line / Arc / Circle, greyed unless
Standard), Node size, Orientation (Auto / Wide / Tall), Re-layout; the "Compact layout"
toggle is gone (it is Exterior = Arc). Renderer pair styles gain "arch" for the arc plot.
Tests: vitest for renderer/model, Playwright for gestures (asserting the canvas obeys the
mode flags, per the mutation-testing lesson).

Gate: parity checklist (below) ticked against the Qt build on the same `.rnadoc.json`.

### Phase 5 — Hosts and deletion (2 sessions)

1. Electron: `main.ts`/`preload.ts`/`menu.ts`, native dialogs (contents in/out), geometry
   persistence, `electron-builder` dmg/zip. Browser: `web/dist` deploy (GitHub Pages).
2. `git rm -r rna_draw/gui/` (desktop + model + hinge: all 56 files), the 29 Qt test files
   and the 5 model-only test files (their logic now lives in TS fixtures), `rna-draw-gui`
   script, PySide6 anywhere. `pyproject.toml`: no new extras needed (no server, no widget).
3. README / ROADMAP / memory updated; CI added (ruff, mypy, pytest, ctest, `npm test`,
   wasm build, Playwright smoke, electron build).

Gate: `git grep -i -E "pyside|qtcore|qtwidgets|anywidget|fastapi"` empty; Python test suite
≈1,400 → fewer after the layout port (deleted Python unit tests replaced by ctest +
golden tests); wheel still builds `_layout_core`.

## Feature parity checklist (Phase 4 gate)

- Open `.dbn` / `.ct` / `.bpseq` / FASTA / `.rnadoc.json`; Save / Save As; Export SVG / PNG
- Mode switch with per-mode gating; default landing = Arrange
- Selection: residue, helix, motif, box, pair; widen ladder + breadcrumb; survives mode switch
- Rotate about junction with clamp + loop redistribution; translate; move residue; flip
  (terminal/whole only); nudge; reset; orient; compact layout; relayout; scale spacing
- Undo / redo (one entry per gesture); version snapshots / restore
- Styles: four presets with live thumbnails; Color by none/base/paired/data; render row;
  element folds; percent sliders; base-pair quick picks + LW popover + per-pair overrides;
  selection recolor / highlight / clear; `.rnastyle.json`
- Reactivity: liberal loader, overlay, palette, vmin/vmax, ignore-restype, legend
- Never-silent: halos, status verdict, load note, highlight-after-drag option
- Zoom: wheel, pinch, `+`/`−`, fit, to-selection; trackpad pan
- Dark / light; dot grid; window geometry (Electron)

## Risks

| Risk | Mitigation |
|---|---|
| The C++ port of 7,000 LOC Python is the long pole | Phase 1 ships tier 1 + circle fallback first, so the editor works for the ~90% of small/medium structures while tiers 2–3 are ported; golden tests per module |
| WASM vs native FP drift | Tolerance tests (1e-9), `-ffp-contract=off` on both builds, same libm behaviour checked on the benchmark sets |
| Render speed at 5,000 nt | Canvas2D with layer caching from day one (speed budget above); numbers measured before panel work; WebGL only if Canvas misses the budget, which it should not at 20k primitives |
| Letters-mode gaps depend on font metrics | Measured in-browser; fonts embedded in SVG export |
| Two renderers remain (web SVG vs matplotlib CLI) | Acceptable now; later option: Python emits SVG with the same rules as the TS renderer |

## Rough effort

Mockups 1–2 · WASM build 1 · C++ port 4–6 · TS model 2–3 · UI 4–6 · hosts + deletion 2.
About 14–20 focused sessions; mockups and the WASM build can start immediately and in
parallel.
