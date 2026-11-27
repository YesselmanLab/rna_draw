# Plan: SVG export for the rna_draw desktop editor

## Goal
Add a headless-testable "Export as SVG…" action to the desktop editor that writes a
publication-quality, tint-free SVG that pixel-faithfully matches the on-screen RNA drawing.

## Research findings (verified in this env)
- **`PySide6.QtSvg.QSvgGenerator` is importable** here (PySide6 6.x, py3.11). Confirmed
  by import and by an end-to-end render probe below.
- **There is NO existing PNG/raster export in the desktop editor.** The only `savefig`
  paths are the matplotlib CLI (`rna_draw/draw.py:175`, `rna_draw/document_render.py:378`) —
  a different render backend, not the Qt editor. The roadmap's "Export PNG today" refers to
  that CLI. So this is the FIRST image export in the editor; there is no PNG action to mirror
  exactly. Instead mirror the existing **document-save UX**: `MainWindow._save_document_as`
  (`main_window.py:877`) uses `QFileDialog.getSaveFileName`, and File-menu/toolbar actions are
  wired in `_build_file_menu` (`main_window.py:191`) and `_build_toolbar` (`main_window.py:124`).
- **The single source of on-screen rendering is `RnaScene.build`** (`scene_view.py:73`). It
  draws everything (spheres OR letters render style, colored fills, backbone path, base-pair
  lines/symbols, routed PK polylines, highlight halos, residue numbers) from the portable
  `EditorModel.scene()` dict. It takes `selection` and `show_overlaps` args that control the
  teal selection tint and red overlap tint (`scene_view.py:222-234`).
- **The themed dot-grid background lives on the VIEW, not the scene.**
  `drawBackground` is `RnaGraphicsView.drawBackground` (`scene_view.py:569`, class starts 442),
  NOT `RnaScene`. So rendering a bare `RnaScene` naturally yields NO background → a clean
  transparent/white publication figure with zero extra work.
- **Coordinate system:** engine space is y-up; the scene already stores display coords as
  `(x, -y)` (`scene_view.py:130`). The painter/`QSvgGenerator` share those scene coords, so
  **no extra y-flip is needed** — scene coords ARE the SVG coords.
- **Bounds:** `fit()` uses `itemsBoundingRect().adjusted(-20,-20,20,20)` (`scene_view.py:599`);
  reuse the same +20 padding for the export viewBox.
- **Fonts:** `QSvgGenerator` emits glyphs as `<text>` elements (font-family REFERENCED, not
  outlined). Fine for publication (Arial/Helvetica), but note it: exact typeface depends on the
  viewer's fonts. (Outlining to `<path>` is not done by default and is out of scope for v1.)
- **Both `scene_view.py` (967 lines) and `main_window.py` (1042 lines) are already well over
  the 300-line guideline** → put the render logic in a NEW small module, don't grow them.

### Verified render probe (offscreen)
Building a fresh `RnaScene`, `build(model.scene(), None, False)`, then rendering to
`QSvgGenerator` for the 41-nt DEMO structure produced a well-formed SVG:
- root tag `{http://www.w3.org/2000/svg}svg` with `width`, `height`, `viewBox` attrs
- **exactly 41 `<circle>`** (one per nucleotide, spheres style) + 47 `<text>` + 12 `<polyline>`
  (pairs) + 1 `<path>` (backbone). ~92 KB file.
These are the concrete test markers below.

## Decision: which approach

**Chosen: Approach A (render the QGraphicsScene to SVG via `QSvgGenerator`), in the specific
form of rendering a FRESHLY-BUILT offscreen `RnaScene` (not the live view).**

Rationale — this captures A's fidelity while gaining B's headless portability:
- **Zero drift:** reuses `RnaScene.build` verbatim, so the SVG is exactly what the editor draws.
  Approach B would re-implement every render-style path (spheres, letters, pair symbols, halos,
  numbers) and inevitably drift from the on-screen look — unacceptable for the FIRST export,
  whose whole point is "match the editor exactly".
- **Headless & testable:** a fresh `RnaScene` needs no `QGraphicsView`, no window, no visible
  pixels — it renders fully under `QT_QPA_PLATFORM=offscreen`. (Grabbing the live view would
  couple export to zoom/pan/viewport size; building our own scene is deterministic.)
- **Clean output for free:** the fresh scene has no view, so no themed dot-grid background
  (transparent), and we pass `selection=None, show_overlaps=False` so NO teal/red editor tints
  bleed into the figure. Bounds come from the full structure, not the current viewport.
- **Minimal code:** ~3 tiny functions, ~90 lines total.
- **Future web/Jupyter reuse:** the function's input is the portable `scene` dict, matching the
  "Scene is the render document" direction; a future non-Qt SVG serializer (Approach B) can be
  added later behind the same call site without disturbing this one.

Approach B (hand-built SVG string from `rna_draw.scene.Scene`) is explicitly deferred: higher
code volume, real drift risk, and no near-term payoff since we still ship Qt in the editor.

## Style notes (per ~/.claude/standards/python-style.md)
- Keep the render orchestrator split into ≤30-line helpers (see functions below).
- Full type hints + docstrings; `from __future__ import annotations`.
- New module ~90–120 lines — well under 300.
- No function is expected to exceed 30 lines or complexity 10.

## Files
| File | Action | Lines Est. | What |
|------|--------|------------|------|
| rna_draw/gui/desktop/svg_export.py | create | ~110 | pure `export_scene_svg(scene, path)` + helpers |
| rna_draw/gui/desktop/main_window.py | edit | ~+25 | `_export_svg` handler + File-menu (and toolbar) action wiring |
| tests/test_editor_svg_export.py | create | ~110 | headless offscreen tests (pure render + menu wiring) |

Do NOT touch `.claude/plans/current-plan.md`.

## Design (concrete names)

### New module `rna_draw/gui/desktop/svg_export.py`
Pure, view-free, Qt-only-for-`QSvgGenerator`. Public entry point takes the portable scene dict.

- `SVG_PADDING: float = 20.0` — module constant, matches `fit()`.
- `export_scene_svg(scene: dict, path: str, padding: float = SVG_PADDING) -> None`
  Orchestrator (~18 lines). Builds a fresh `RnaScene`, calls
  `build(scene, selection=None, show_overlaps=False)` (tint-free, background-free), computes
  bounds, makes the generator, paints, ends the painter. Raises `ValueError` if the scene is
  empty (null bounding rect) so the caller can surface a message.
- `_export_bounds(scene_obj: RnaScene, padding: float) -> QtCore.QRectF`
  (~6 lines) `itemsBoundingRect().adjusted(-padding, -padding, padding, padding)`; the caller
  checks `isNull()` before use.
- `_make_generator(path: str, rect: QtCore.QRectF) -> QSvgGenerator`
  (~10 lines) set `fileName`, `size = QSize(ceil(rect.width()), ceil(rect.height()))`,
  `viewBox = rect`, `title`/`description` = "rna_draw export". Return it.

Import `RnaScene` from `.scene_view`. Guard the painter with try/finally so `painter.end()`
always runs even if `render` raises.

### `main_window.py` changes
- New handler `_export_svg(self) -> None` (~15 lines), mirroring `_save_document_as`:
  1. `if self._model is None: return`
  2. `path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export as SVG", "drawing.svg",
     "SVG image (*.svg)")`
  3. `if not path: return`; append `.svg` if missing.
  4. `try: export_scene_svg(self._model.scene(), path)` / `except (OSError, ValueError) as exc:`
     set `self._overlap_label.setText(...)` and return.
  5. `self.statusBar().showMessage(f"Exported {path}", 4000)`.
- In `_build_file_menu` (after the Save As action, `main_window.py:211`): add
  `menu.addSeparator()` then an `export_svg_act = QtGui.QAction("Export as &SVG...", self)`,
  `triggered.connect(self._export_svg)`, `menu.addAction(...)`. (No standard shortcut; leave
  unbound or use a non-conflicting custom one — do NOT reuse Save/SaveAs sequences.)
- Optional (nice-to-have, mirrors the request's "menu/toolbar"): also add an "Export SVG"
  action to `_build_toolbar` near Save (`main_window.py:143`) connected to the same
  `_export_svg`. Keep it as ONE handler shared by both entry points.
- Add `from .svg_export import export_scene_svg` to the imports.

## Bounds / background / fonts / y-flip — how each is handled
- **Bounds:** full-structure `itemsBoundingRect` + 20-unit pad (same as `fit()`), NOT the
  viewport — export is independent of current zoom/pan.
- **Background:** none baked in (the dot-grid is a view concern) → transparent SVG, ideal for
  figures. (If a future request wants the themed background, add an opt-in that fills `rect`
  with the canvas color before `scene.render`; not in v1.)
- **Fonts:** `<text>` elements with referenced font-family (verified). Documented limitation;
  no embedding/outlining in v1.
- **Y-flip:** none — scene already holds display-space `(x, -y)`; painter/generator inherit it.

## Steps
1. [ ] Create `svg_export.py` with `export_scene_svg` + `_export_bounds` + `_make_generator`.
   - Verify: `ruff` + `mypy` clean; each function ≤30 lines, complexity ≤10.
   - Test: `test_export_writes_wellformed_svg` (below).
2. [ ] Wire `_export_svg` handler + File-menu action (and optional toolbar action) in
   `main_window.py`; add the import.
   - Test: `test_menu_action_exports_via_dialog` (monkeypatched dialog).
3. [ ] Add `tests/test_editor_svg_export.py`; confirm coverage ≥90% for `svg_export.py`.
   - Verify: `QT_QPA_PLATFORM=offscreen pytest tests/test_editor_svg_export.py`.

## Test strategy (`tests/test_editor_svg_export.py`, offscreen)
Header mirrors the other GUI tests: `os.environ.setdefault("QT_QPA_PLATFORM","offscreen")`,
`PySide6 = pytest.importorskip("PySide6")`, a `win` fixture from `build_app(ss=DEMO_SS)`
(see `tests/test_editor_zoom.py:25`). Use `tmp_path` for output.

Pure-render test (no dialog) — the primary coverage:
- `test_export_writes_wellformed_svg(win, tmp_path)`:
  - `out = tmp_path / "fig.svg"`; `export_scene_svg(win._model.scene(), str(out))`.
  - Assert `out.exists()` and `out.stat().st_size > 0`.
  - `tree = xml.etree.ElementTree.parse(out)` (also proves well-formed XML — no exception).
  - `root.tag.endswith("svg")`; `root.attrib` has `width`, `height`, `viewBox`.
  - Count elements via `Counter(el.tag.split('}')[-1] for el in root.iter())`:
    **`counts["circle"] == len(win._model.scene()["nucleotides"])`** (41 for DEMO, spheres
    style) and `counts["text"] >= 1` (letters present).
- `test_export_has_no_selection_or_overlap_tint(win, tmp_path)`: select a helix
  (`win._model.select(...)` / drive a click) THEN export; assert the SVG still has the full
  circle count and that no fill equals the teal `#1fb6a6`/overlap `#e5484d` hex (grep the file
  text) — proves `selection=None, show_overlaps=False` took effect.
- `test_export_empty_scene_raises(win, tmp_path)`: build a model/scene with no nucleotides (or
  call `export_scene_svg({"nucleotides": [], ...})`) → expect `ValueError` (null bounds).

Menu-wiring test:
- `test_menu_action_exports_via_dialog(win, tmp_path, monkeypatch)`: monkeypatch
  `QtWidgets.QFileDialog.getSaveFileName` to return `(str(tmp_path/"m.svg"), "")`; find the
  "Export as SVG…" action (search `win.menuBar()` actions by text) and `.trigger()`; assert the
  file now exists and is non-empty. Also test the cancel path (dialog returns `("", "")`) writes
  nothing and does not raise.

## Constraints (must hold)
- **Display-only.** Export is a pure read of `EditorModel.scene()`; it must NOT mutate the
  model, selection, layout, zoom, or history.
- **Do NOT touch the frozen overlap checker** `rna_draw.overlap*` — export neither imports nor
  re-runs it; the scene dict already carries the overlap set and we simply don't tint it.
- **PySide6 only** (no new dependencies; `QtSvg` ships with PySide6, confirmed importable).
- Reuse `RnaScene.build`; do NOT re-implement any drawing logic (no Approach-B serializer).
- Keep `svg_export.py` under 300 lines; do not add SVG code into the already-oversized
  `scene_view.py` / `main_window.py` beyond the ~25 lines of action wiring.

## Risks
- **Render-style dependence of the circle marker:** the `circle == n_nt` assertion holds for
  the default **spheres** style; the **letters** style draws no disks (0 circles, more text).
  Keep the count test on the default spheres scene, or assert
  `circles + relevant text >= n_nt` if a letters-mode test is added.
- **QSvgGenerator element names** (`circle`/`polyline`/`text`) are what THIS PySide6 emits
  (verified). If a future PySide6 changes them, the marker assertions may need a refresh — keep
  a resilient fallback assertion (`size>0` + well-formed + has a `viewBox`).
- **Fonts referenced, not embedded:** viewers lacking the family substitute a face; acceptable
  for v1, documented. Outlining is a future enhancement.
