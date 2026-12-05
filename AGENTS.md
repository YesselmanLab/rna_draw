# AGENTS.md

Instructions for a coding agent (and for a person) working with this repository: how to set it up,
run it, use it for someone, and change it. User-facing documentation is in `docs/`
(<https://yesselmanlab.github.io/rna_draw/docs/>); this file does not repeat it.

rna_draw draws nucleic acid secondary structures. One C++17 layout engine is built two ways: as a
Python extension (figures, notebooks, command line) and as WebAssembly (the browser editor, which is
also the desktop app and the embeddable `<rna-draw>` element).

## Pick the task

| The user wants | Do this |
|---|---|
| A figure of a structure | [Draw a figure](#draw-a-figure). Nothing to build if a wheel exists for their platform. |
| To use the editor | Send them to <https://yesselmanlab.github.io/rna_draw/>. No setup. A link can open a drawing: `…/rna_draw/#structure=((..))&sequence=GGCC`. |
| The editor running on their own computer or server | [Run the editor locally](#run-the-editor-locally). |
| Drawings made by their own JavaScript | `npm install rna-draw`; `docs/javascript.md`. |
| A structure shown on their web page | `docs/embed.md`: one `<script>` line and an `<rna-draw>` tag. To serve it themselves, build the editor and copy `web/dist/`. |
| A change to the code | [Set up for development](#set-up-for-development), then [Rules for changes](#rules-for-changes). |

## Draw a figure

```shell
# Linux (and Google Colab): prebuilt wheel, no compiler
python -m pip install rna_draw --find-links https://github.com/YesselmanLab/rna_draw/releases/expanded_assets/wheels
# macOS, Windows: compiles the engine (needs a C++17 compiler; CMake is fetched)
python -m pip install git+https://github.com/YesselmanLab/rna_draw.git
```

```python
import rna_draw as rd

drawn = rd.figure("(((((....)))))", "GGGACUUCGGUCCC")   # color=, style=, data=: see docs/python.md
drawn.save("hairpin.svg")
assert not drawn.flagged   # flagged means nucleotides overlap; they are ringed in red. Tell the user.
```

`rd.grid(structures, sequences, names=...)` draws many at one scale. For PNG, the command line is
`rna_draw -ss "(((....)))" -seq GGGAAAACCC -out hairpin`.

## Run the editor locally

Needs Node.js 22 or newer, CMake, Ninja and Emscripten (`brew install emscripten cmake ninja` on
macOS; <https://emscripten.org/docs/getting_started/downloads.html> elsewhere).

```shell
cd web
npm install
npm run wasm      # compiles the layout engine to web/src/engine/wasm/ (not in git); rerun after C++ changes
npm run dev       # development server with reload: http://localhost:5173
```

To serve it for other people, build once and serve the folder; it is static files, with no backend,
and works from any path:

```shell
npm run build     # writes web/dist/
npm run preview   # serves web/dist/ at http://localhost:4173; any static file server does the same
```

Desktop app: after `npm run build`, run
`npm install && npm start` in `electron/`.

The folding module (`web/src/engine/fold/`, ViennaRNA compiled to WebAssembly) is committed built.
Rebuild it only to change the ViennaRNA version or `src/fold_wasm/rna_fold.c`: `npm run wasm:fold`
(downloads the ViennaRNA source, about 65 MB, into `build-fold/`).

## Set up for development

```shell
pip install -e ".[dev]"                 # builds the Python extension
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build
cd web && npm install && npm run wasm && cd ..
```

Tests, in the order CI (`.github/workflows/ci.yml`) runs them:

```shell
ctest --test-dir build                  # C++ unit tests
pytest -q -n auto                       # Python tests, including C++ parity checks
ruff check .
node web/spike/harness.mjs "$PWD/build-wasm/rna_layout.mjs" web/spike/fixtures.json   # native and WebAssembly agree

cd web
npm run check                           # type check
npm test                                # editor model, file readers, rendering
npm run build && npm run test:render    # the built app in headless Chromium, about 2 minutes
npm run build:lib                       # the npm package, into web/npm/dist/
cd ../electron && npm install && npm test   # desktop app smoke test
```

`npm run test:render` needs Chromium once (`npx playwright install chromium`) and tests `web/dist`,
so build first. `npm run test:render -- edit` runs only the editing checks. `npm run test:audit` is
a slower visual audit, run by hand. `uvx mkdocs build --strict` checks the documentation;
`uvx mkdocs serve` previews it.

## Where things are

| Path | Contents |
|---|---|
| `include/rna_layout/`, `src/layout_core/` | C++ layout engine, overlap checker, SVG renderer, Python (`bindings.cpp`) and WebAssembly (`bindings_wasm.cpp`) bindings, unit tests |
| `src/fold_wasm/` | The editor's folding module: a one-function wrapper around ViennaRNA and its build script |
| `rna_draw/` | Python package: `figure.py` (figures, grids, the notebook editor), the matplotlib PNG renderer, reactivity readers, command line |
| `web/src/` | Editor (Svelte 5, TypeScript, Vite): `App.svelte` (the interface), `engine/` (WebAssembly and workers), `model/` (the drawing and its edits), `render/` (canvas and SVG), `io/` (file readers), `help.ts` (in-app help and tour) |
| `web/public/embed.js` | The `<rna-draw>` element |
| `web/src/lib.ts`, `web/npm/` | The `rna-draw` npm package: its API, and its `package.json` and README. `npm run build:lib` builds it into `web/npm/dist/` |
| `web/bench/` | Browser tests against the built app |
| `electron/` | Desktop shell around the built editor |
| `tests/`, `benchmarks/` | Python tests; layout quality and speed benchmarks |
| `docs/`, `mkdocs.yml` | Documentation site; `docs/layout_algorithm.md` explains the layout engine |
| `examples/` | Demo notebook |

## Rules for changes

- **No silent overlap.** Every layout is clean under the independent overlap checker or returned
  `flagged`. Never weaken the checker to make a layout pass.
- **Two renderers, one picture.** A figure is drawn in C++ (`src/layout_core/render_svg.cpp`, for
  Python) and in TypeScript (`web/src/render/paint.ts` for the canvas, `svg.ts` for export). A change
  to how anything is drawn goes into both, with a test in each.
- **Layout and geometry are C++.** TypeScript and Python call the engine; they do not reimplement
  it. A new layout option is added to `LayoutOptions`, both bindings, `web/src/engine/core.ts`, and
  `rna_draw/figure.py` with its stub `rna_draw/_layout_core.pyi`.
- **The layout engine contains no ViennaRNA code.** Folding stays in its own module, under
  ViennaRNA's licence (`web/src/engine/fold/VIENNARNA_LICENSE.txt`).
- **Generated files are not edited**: `web/src/engine/wasm/`, `web/src/engine/fold/rna_fold.*`,
  `web/dist/`, `build*/`.
- A change a user would notice gets a line under **Unreleased** in `CHANGELOG.md`.
- A feature of the editor gets a line in `web/src/help.ts`, a section in `docs/`, and a check in
  `web/bench/render.mjs`.
- Run the tests for what you touched before reporting it done; C++ changes need both the native
  build and `npm run wasm`. Format touched C++ files with `clang-format -i`; do not reformat others.
- An option added to the Python `figure` is added to `draw` in `web/src/lib.ts` too, under the same
  name in camelCase, and to `docs/javascript.md`.
- Do not push, publish a release or an npm version, or change CI without the maintainer's say-so. Pushing to `main`
  publishes the editor and the documentation.
