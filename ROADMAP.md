# rna_draw — Roadmap

The plan for the editor: a **three-mode** desktop app (Stylize · Arrange · Build) on one
shared, overlap-safe structure, plus the cross-cutting work each mode leans on.

**The invariant that never moves:** every drawing is checked by the frozen overlap checker
(a native twin runs it ~50× faster in-process) and is either clean or explicitly flagged —
**never a silent overlap, in any mode**. Arrange and Build re-check on every committed edit.
This constrains the design; it is not a trade-off.

---

## Status

### Shipped (committed on `cpp-layout-core`, not yet pushed)

| Change | Commit | What |
|---|---|---|
| Layout perf | `6e6b9545a` | Large-structure load was ~100% layout cost. Fixed the circle fallback's O(n²) radius doubling (analytic solve) + moved layout off the UI thread. **~160s → ~8s.** |
| Cleanup | `000526ffc` | Retired the vendored ViennaRNA oracle + the Jupyter widget once the native C++ port became the verified primary. **−15,786 LOC.** |
| **Zoom** | `fac020920`, `f898c8b96` | **`+` / `−` buttons** (Ctrl+= / Ctrl+−), **zoom-to-selection** (Ctrl+E), mouse wheel, and a min/max scale clamp. |
| `model.py` refactor | `13417c5dc` | The 1,323-line God-object split into a mode-aligned `model/` package (mixin facade). Behavior-identical (1404 tests). **This is what unblocks the modes.** |
| SVG export | `5efd22a42`, `f26c9847b` | File → *Export as SVG…*. Vector figures, transparent background, no editor tints. |

Already in the editor before this: undo/redo, dark/light theming, drag-to-rotate, box-select,
region styling, RFview letter mode, % sliders, multi-format open, documents + versions,
save/load, floating selection inspector.

### In progress

**The three-mode shell** — the top mode switch, the left dock that swaps its panel per mode,
and canvas interactions gated by mode. Existing tools get routed into their mode; Build is
stubbed. Visual spec: `.claude/mockups/modes_interactive.html`.

---

## The three modes

You are always in exactly one mode. The active segment in the top switch is **subtly accented**
in the mode's color (not a full-chrome recolor); menus live on the **left**; each mode swaps in
its own docked panel. Advanced tools hide behind ⌘K / right-click.

### Stylize — *style & present* (blue `#3aa0ff`)
The structure and its arrangement are fixed; this is the figure-making mode.

- Render style: spheres · letters (RFview)
- Nucleotides, letters, colors & schemes, per-region color
- **Selection styling** (color / highlight the selection)
- Numbering · backbone · canvas · sizes (%)
- Reactivity overlay: ● SHAPE + ◆ DMS dual-marker + legend — *next*
- Base-pair style: quick picks (Large · −/= · ○) + the **LW…** sub-menu — *next*
- Annotation layer (element/motif labels, domain lines, ligands, 5′/3′) — *later*
- Export: **SVG ✓** · PNG (CLI)

### Arrange — *arrange the layout* (teal `#2bd4c2`)
The molecule is fixed; the drawing's geometry changes. Always overlap-checked.

- Selection scope: residue · helix · motif · box
- Drag a helix to rotate about its junction; drag any element to move it freely, pivoting from
  wherever you grab it. Flip · nudge · reset
- **Zoom: to-selection, `+` / `−`, wheel ✓**
- Junction / loop: resize + style (Circle · **Coaxial-stack** · Even) — *later*
- Bring together · align · distribute · snap — *next*
- Layout templates · fit · relayout · undo/redo

### Build — *change the molecule* (orange `#f0a94c`)
The structure/sequence changes and the layout re-derives.

- Structure & sequence input (the Draw flow lives here)
- Insert / delete residues; edit the sequence in place
- Drop a new sequence onto the 5′ or 3′ end; select a region → delete or rewrite/splice
- Add / remove base pairs
- **Refold is manual, on request only — never automatic**
- Re-layout after every change, always overlap-checked

---

## Cross-cutting workstreams

- **Model refactor along mode lines** — ✓ done. `model/{selection, transform, style, history, io}.py`.
- **Zoom & navigation** — ✓ done.
- **Export & interop** — SVG ✓ done. Still ahead: **RNA-2D-JSON** import/export (incl.
  `basePairType`), to interoperate with the wider RNA-2D tooling ecosystem.
- **Base-pair style & Leontis–Westhof** — quick picks + the full edge-to-edge set
  (WC ○ / Hoogsteen □ / Sugar ▷ × cis/trans). **Honest limit:** full LW type needs
  interaction-edge + cis/trans data from 3D (DSSR/FR3D) or an annotation import — it is *not*
  inferable from dot-bracket. Auto = base composition only (GC `=` / AU `−` / GU `○`);
  full LW = manual per-pair or imported.
- **Annotation layer** — publication figures need element labels (H1/P1), motif boxes,
  dashed domain boundaries, ligand blobs, strand-crossing arrows, 5′/3′ labels.
- **Portable core (C++ → native + WASM)** — the engine + checker already run native.
  Compiling the same core to WASM opens web and Jupyter frontends off the same overlap-safe
  base, and serves the ~1M-RNA QC throughput goal.

---

## Sequenced plan

**P0 — Foundation.** ✓ Done. Cleanup, perf, zoom, the `model.py` refactor, SVG export.

**P1 — Make modes real.** *In progress.* The mode switch + per-mode docked panels; route
existing tools into their modes. (Later: ⌘K palette, right-click menus.)

**P2 — Stylize + Arrange depth.** Reactivity dual-marker (● SHAPE + ◆ DMS) + legend;
Arrange's bring-together / align / distribute / snap; base-pair style + LW sub-menu
(manual per-pair first).

**P3 — Build.** Sequence editing, 5′/3′ drop-in, region rewrite/splice, add/remove pairs;
manual refold; junction styles (Circle / Coaxial / Even); RNA-2D-JSON import.

**P4 — Reach.** The full annotation layer; WASM core → web + Jupyter frontends; the
high-throughput QC path.

---

## Decisions

### Settled
- Three non-interchangeable modes: **Stylize / Arrange / Build**. ("Design" was rejected for
  the middle one; **Arrange** is the name.)
- Active mode shown by a **subtle accent on its switch button**, not a full-chrome recolor.
- Menus on the **left**. One dock, swapping its panel per mode.
- **Build never auto-refolds.**
- Default landing mode: **Arrange**.
- Structure/sequence input + Draw live in **Build**, hidden on launch.
- Selection styling (color/highlight) lives in **Stylize**. *(Note: the mockup shows it in
  Arrange — this decision supersedes it.)*

### Still open
1. **Which mode gets depth first** after the shell — Stylize & Arrange (fastest path to a
   figure tool), or Build?
2. **Reactivity dual-marker** is the next P2 win now that SVG is done — confirm, and decide how
   SHAPE/DMS values get supplied (file format / column mapping).
3. **LW base-pair types** — manual per-pair first, RNA-2D-JSON import later? (Auto-detection
   beyond GC/AU/GU is impossible from dot-bracket.)
4. **Coaxial-stack junction layout** — P2 or P3? It's the biggest visual differentiator but
   real layout work.
5. **RNA-2D-JSON** — import first, export, or both?
