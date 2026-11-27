# rna_draw modernization + guaranteed non-overlap layout — vetted strategy

Status: **APPROVED** by adversarial review (3 rounds: REVISE → REVISE → APPROVED; final scores 5/4/4/4).
This is a strategy/milestone handoff, not per-feature coder instructions. Each milestone should be
re-planned in detail (planner → plan-critic → coder → reviewer) when it is picked up.

## Goal (one line)
A modernized `rna_draw` that produces **provably non-overlapping** RNA secondary-structure layouts in the
**conventional naview/RNAplot aesthetic**, powered by a **fast C++ core with pybind11 bindings**, plus an
**offline desktop GUI** for non-programmers, validated on a **1M-structure QC corpus**, with
**user-controllable helix orientation**.

## Locked constraints / decisions (from the user)
1. The 1M-RNA run is a **QC/validation harness** — output is pass/fail + overlap statistics, NOT 1M images.
2. GUI = **installable offline desktop app** for non-programmers.
3. Overlap bar = **hard guarantee of zero overlaps AND keep the conventional look**.
4. **C++ core + pybind11**; existing Python API/CLI/outputs must keep working (back-compat).
5. RNAs range up to **~5,000 nt** — collision handling must scale (no naive O(n²)).
6. **Reusing OSS code is permitted/encouraged.**
7. **Axis-aligned helix mode = strict 90° (horizontal/vertical).** Applied to junctions of **degree ≤ 4**
   (each helix → a distinct cardinal direction; 4-way junctions incl. tRNA cloverleaf ARE feasible).
   Junctions of **degree ≥ 5** cannot be strict-H/V → **fall that junction back to octilinear (45°, up to 8
   directions), keep the rest strict-90, and flag the structure as "partially aligned"** with the offending
   junction reported. Keep octilinear (45°) as a second selectable mode = the graceful-degradation target.
8. **Preserve ALL current styling + coloring/highlighting, and expand it.** The layout change touches ONLY
   nucleotide coordinates — the existing rendering/coloring layer (`colorer.py`, `data.py`, `render.py`) is
   reused wholesale, so every current option keeps working: per-render-type colors, single color codes,
   custom colors, xkcd colors, changing default color, overwriting render-type colors, experimental-data
   coloring with min/max and ignore-by-restype. The GUI (M7) must surface these richly ("tons of options"):
   color pickers, per-residue and per-region highlighting, palette selection, data-file coloring with
   min/max sliders. This is a first-class parity + usability requirement, not an afterthought.

## Success criteria (the rubric) + how the approach scores
1. **Overlap-free rate (5/5):** an independent, footprint-complete checker gates *every* output; anything it
   flags routes to a safe fallback bucket → 0 silent overlaps. Residual: checker *completeness* is
   empirically validated (vs pixel-rendered adversarial cases), not proven — permitted by "flag every failure".
2. **Speed (4/5):** C++ core + spatial-hashed checker; 5000-nt tail + total wall-clock budgeted via M0 spike.
3. **Fidelity + axis-aligned (4/5):** reuses conventional radial; strict-90 delivers real H/V control with
   honest reporting; global uniform alignment (compaction) kept off the critical path.
4. **Usability + parity (4/5):** PySide6 offline GUI + preserved CLI/API; signed cross-platform packaging is
   the acknowledged long pole (local-web fallback available).

## Core bets
1. Don't gamble on novel geometry for the guarantee — reuse RNApuzzler/RNAturtle, or reimplement its
   **published algorithm**; never re-derive it from intuition.
2. An **independent footprint-complete checker is the arbiter** of no-overlap — decoupled from the layout
   engine, built first, protects criterion 1 even against a buggy engine.
3. Helix orientation ships with a **guaranteed overlap-free floor**; alignment quality is measured/reported,
   not guaranteed. Strict-90 removes the continuous relax knob, so overlap resolution uses discrete DOF
   (cardinal permutation at each junction, helix/loop spacing, subtree translation) → expect a higher flagged-
   fallback rate than octilinear; this is the top algorithmic risk. The checker + safe fallback keep it safe.

## Milestones (each independently shippable + reversible)

### M0 — GATE (2–3 wks)
- **License GO/NO-GO:** WAIVED by user (2026-07-10) — "don't worry about the license, we can rebuild the code
  if necessary." Proceed using ViennaRNA/RNApuzzler as the engine; treat a clean-room port as a later option
  only if it ever becomes necessary, not a gate.
- **Stratified perf/overlap spike:** run on deep-multiloop, long-helix, many-way-junction, near-5000 nt cases
  to characterize p99 — not one structure.
- **Coordinate-unit calibration:** one shared geometric model so "overlap-free in engine" ⟺ "checker-pass".
- Decision point: 20-line spike renders an overlap-free structure through the existing renderer; large-structure
  latency within budget. Contingency: license fails → firewall port; coords don't map → index-mapping shim.

**M0 spike results (2026-07-10, `scratchpad/spike_overlap.py`, ViennaRNA 2.7.0):**
- Environment: Python 3.11 (micromamba `py3`), `ViennaRNA` 2.7.0 + `RNAplot`/`RNAfold` CLIs present, `rna_draw`
  imports. Puzzler coords NOT readable via the `RNA` Python binding (`get_xy_coordinates` = default layout
  only, `plot_layout_puzzler` returns an opaque SWIG object) — CONFIRMS the plan's need for our own C++
  binding to `vrna_plot_coords_puzzler`. For the spike, puzzler coords are extracted from `RNAplot -t 4` eps
  `/coor` block.
- **Problem confirmed + scale-dependent:** on random RNAfold structures, the current naive engine overlaps
  0/20 (50nt) → 2/20 (100) → 7/20 (200) → 13/20 (400) → **20/20 (800nt, 3114 clashes)**. Overlaps grow fast
  with length; the 5000-nt target would be catastrophic.
- **Reuse spine validated:** puzzler is ~27× cleaner (116 vs 3114 flags at 800nt); on inspection its residual
  is ~7 near-contacts/structure, min distance ~0.6× threshold, mostly LOCAL loop/helix geometry — i.e. checker
  false positives, not engine overlaps. Puzzler is effectively overlap-free as advertised.
- **Calibration is load-bearing (skeptic issue #2 confirmed empirically):** the checker must (a) scale any
  engine's coords into rna_draw's unit system (backbone = PRIMARY_SPACE), (b) pick a NODE_R/backbone ratio
  matching the engine's guaranteed clearance, (c) exclude backbone-adjacent AND base-paired partners AND
  small-loop-local geometry. This is the crux of M2, not a formality.
- **Speed:** even via Python + subprocess (~7ms spawn overhead/call), puzzler does 800nt in ~50ms, naive
  ~30ms. In-process C++ binding removes the subprocess cost → the ≥100 layouts/sec target is comfortably
  reachable. 5000-nt timing still needs a dedicated spike.

### M1 — Modernization + baseline
- `pyproject.toml` + scikit-build-core, pinned deps, 3-OS CI, delete dead code (`Test`/`test_1`).
- Fix confirmed bugs: hardcoded `render.py:46 savefig("secstruct.png")` (ignores filename);
  per-render `curve_fit` (`draw.py:141`); `line=True` stub branch (`render_rna.py:337-342`);
  swapped `ConnectionPatch` coords (`render_rna.py:368-374`); dangling-end loop iterating a 3-tuple (`:274`).
- **Regression-lock the layout COORDINATE arrays (OS-stable), not PNG pixels.** Rendered output → tolerance
  diff on one reference OS only. (No golden baseline exists today; M1 authors it for legacy mode.)

### M2 — Footprint-complete independent checker (before any new engine)
- Models all drawn primitives: nucleotide disks (radius `NODE_R`), backbone/pair lines as thick capsules
  (width = linewidth), letter glyphs; tests all primitive-pair types (disk-disk, disk-capsule, capsule-capsule)
  via a **uniform-grid spatial hash (~O(n), keeps the 5000-nt tail within p99 budget)**.
- **Completeness is a tested property:** adversarial set with overlaps confirmed by pixel rendering must ALL be
  caught; cross-validated against the ViennaRNA oracle (different codebase).

### M3 — Radial engine behind a pluggable `LayoutEngine` interface
- Dev-wrapped ViennaRNA oracle first; begin clean-room port if license was NO-GO.
- **Firewall (written rule):** licensed tool used ONLY as a black-box I/O oracle (dot-bracket in, coords out);
  its GPL layout source is NEVER read by the implementer — port is from the published papers
  (Wiegreffe et al. 2018/2019) only. Fallback own-engine: extend rna_draw's own radial code with a
  geometry-first collision-resolution pass.
- Every flagged structure → **safe exploded fallback** so the no-silent-overlap floor always holds.

### M4 — 1M QC harness
- Streams the corpus (up to 5K nt) through engine + checker. **SLA = total wall-clock budget + p99
  per-structure cap** (not median); 5000-nt tail explicitly budgeted. Buckets incl. *fallback-used*; dumps
  failing dot-brackets; a random subsample is additionally **render-validated at pixel level** each run.
- Success: 0 silent overlaps (hard); ≥99.9% overlap-free within aesthetic; <0.1% flagged fallback, never
  counted as an aesthetic pass.

### M5 — C++ core + pybind11
- Thin C++ TU (cleared wrap or firewalled port) becomes the default engine; re-run 1M harness for speed;
  preserve API/CLI surface; re-baseline coordinate tests.

### M6 — Helix-orientation control (strict-90 committed)
- Assign each helix at a ≤4-way junction to a distinct cardinal direction; render as pure H/V ladders.
  Overlap resolution via discrete DOF (cardinal permutation, helix/loop spacing, subtree translation).
- **Bounded iterations; on non-convergence, unsnap the offending junction/structure to the proven-clean
  radial layout and flag it** — termination + overlap-freeness independently guaranteed by checker + fallback.
- ≥5-way junctions → octilinear (45°) for that junction, rest stays strict-90, structure flagged
  "partially aligned". Report achieved-alignment fraction per structure.
- Optional stretch (OFF critical path): global octilinear compaction for tighter uniform alignment
  (acknowledged novel research; general octilinear compaction is NP-hard).

### M7 — Desktop GUI (long pole)
- PySide6 window embedding the existing matplotlib canvas; inputs: sequence/structure, layout-mode +
  helix-orientation controls; PNG/SVG export. Packaged offline with PyInstaller/briefcase per-OS
  (Apple notarization + Windows signing = schedule risk). Fallback: local-web (pywebview/Flask), still offline.
- **Full styling/highlighting UI (constraint 8):** expose the complete `colorer.py`/`data.py` capability set —
  render-type colors, single color codes, custom colors, xkcd palettes, default-color override, render-type
  color override, and experimental-data coloring (load data file, min/max sliders, ignore-by-restype). Provide
  color pickers and per-residue / per-region highlighting. The GUI drives the SAME coloring API as the CLI, so
  the two never diverge and parity is structural. This is a headline feature of the app, not a settings panel.

## Effort (honest range)
- Minimum-shippable (overlap-free radial default + checker + 1M harness + preserved CLI/API + basic GUI):
  **~4–6 months solo part-time.**
- Full rubric (incl. strict-90 orientation + C++ core + signed packaging): **~9–14 months.**
- Global octilinear compaction (M6 stretch) is outside this estimate (open-ended research).
- Long poles: the strict-90 axis-aligned engine and cross-platform signed packaging.

## Alternatives considered (kept, not discarded)
- **Wrap-only ViennaRNA:** fastest; still the shipping engine IF M0 license clears. Downgraded because bundling
  a non-OSI, redistribution-restricted lib in an end-user installer likely fails.
- **From-scratch certified C++ engine:** max upside (per-structure machine-checkable non-overlap certificates
  with exact predicates). Rejected as primary (solo-dev risk); its certifier idea folded into M2.
- **Collision-resolution on the naive engine:** rejected as primary; IS the R3 firewall fallback.
- **VARNA / R2R / forna:** M0 shortlist references (all GPL → source-firewalled); VARNA's line mode is a
  behavioral reference for axis-aligned.
- **Web-only app:** rejected — user wants an offline desktop app.

## Top risks
1. **M0 license likely NO-GO** → own-engine port becomes the primary path (widens effort).
2. **Strict-90 overlap resolution** (M6) is combinatorially harder than octilinear → higher flagged-fallback
   rate; the top algorithmic risk. Safety preserved by checker + fallback; aesthetic success rate is the cost.
3. **Cross-platform signed offline packaging** with a bundled C++ extension (M7) is the schedule long pole.
4. **Checker completeness** is empirical, not proven — mitigated by pixel-validated adversarial set + per-run
   subsample render-validation.
