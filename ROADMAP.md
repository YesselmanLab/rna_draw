# rna_draw — Roadmap

The plan for the editor: a **three-mode** desktop app (Stylize · Arrange · Build) on one
shared, overlap-safe structure, plus the cross-cutting work each mode leans on.

**The invariant that never moves:** every drawing is checked by the frozen overlap checker
(a native twin runs it ~50× faster in-process) and is either clean or explicitly flagged —
**never a silent overlap, in any mode**. Arrange and Build re-check on every committed edit.
This constrains the design; it is not a trade-off.

---

## Status

The layout engine is one C++ core serving Python (pybind11) and the web (WebAssembly). The editor
is a static web app (`web/`) that also runs in an Electron shell (`electron/`); the old Qt
desktop editor is gone. Python is the library and command line only.

The working plan, with phases, gates and the handoff notes, is
[`.claude/plans/electron-migration-plan.md`](.claude/plans/electron-migration-plan.md).

| Phase | What | State |
|---|---|---|
| 0 | Mockups of every screen | done |
| 1 | WebAssembly build of the core | done |
| 2 | All layout tiers in C++ | done |
| 3 | TypeScript editor model (`web/`) | done |
| 4 | UI from the mockups | working editor; see the plan for what is left |
| 5 | Electron shell, Qt editor deleted | done, except installers in CI and signing |

### Build and test

```
pip install -e ".[dev]"
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build
ctest --test-dir build                 # 38 tests
pytest -q -n 8
cd web && npm install && npm run wasm && npm test && npm run test:render && npm run dev
cd electron && npm install && npm start    # desktop shell over web/dist; npm test, npm run dist
```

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

## Decisions

### Settled
- **2026-11-29: the three modes are replaced by two canvas tools** (this supersedes every mode
  decision below). **Select** only selects, so styling never moves anything; **Move** drags
  helices and nucleotides. All settings sit in one right-hand panel, selection actions float by
  the selection, and the structure box is a sheet under the drawing's name.
- Three non-interchangeable modes: **Stylize / Arrange / Build**. ("Design" was rejected for
  the middle one; **Arrange** is the name.)
- Active mode shown by a **subtle accent on its switch button**, not a full-chrome recolor.
- Menus on the **left**. One dock, swapping its panel per mode.
- **Build never auto-refolds.**
- Default landing mode: **Build** (mode order Build / Arrange / Stylize).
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
