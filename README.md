<h1 align="center">rna_draw</h1>

<p align="center">
  Draw, edit and compare nucleic acid secondary structures.<br>
  One C++ layout engine behind an interactive editor, a Python library for notebooks and a command line.
</p>

<p align="center">
  <a href="https://yesselmanlab.github.io/rna_draw/"><b>Open the editor in your browser</b></a>
  &nbsp;·&nbsp;
  <a href="https://colab.research.google.com/github/YesselmanLab/rna_draw/blob/main/examples/rna_draw_demo.ipynb"><b>Try the Python library in Google Colab</b></a>
</p>

<p align="center">
  <a href="https://github.com/YesselmanLab/rna_draw/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/YesselmanLab/rna_draw/actions/workflows/ci.yml/badge.svg"></a>
  <img alt="Python 3.9+" src="https://img.shields.io/badge/python-3.9%2B-3776ab">
  <img alt="C++17" src="https://img.shields.io/badge/C%2B%2B-17-00599c">
  <img alt="WebAssembly" src="https://img.shields.io/badge/engine-WebAssembly-654ff0">
</p>

![The rna_draw editor showing tRNA-Phe colored by base](docs/images/editor.png)

## Why rna_draw

- **No hidden overlaps.** Every layout is tested by an independent overlap checker. A drawing is
  either clean or visibly flagged; this holds from a 13 nt hairpin to a 4,000 nt rRNA and for
  pseudoknots.
- **One engine everywhere.** The layout code is C++17. It is built natively for Python and as
  WebAssembly for the editor, so the editor, the library and the command line draw the same picture.
- **Fast.** A typical structure is laid out in milliseconds, and the editor runs entirely in the
  browser with no server.
- **Made for data.** Color by base, pairing, structural element, position, strand or per-nucleotide
  values such as DMS and SHAPE reactivity.
- **At home in a notebook.** One call draws a figure, another a grid of many structures, and a third
  opens the editor inside the notebook.

## The editor

A static web app (`web/`) that also runs as a desktop app (`electron/`).

| | |
|---|---|
| **Edit** | Type a sequence or dot-bracket structure and the drawing follows. A `+` or `&` separates strands. Add or remove pairs and nucleotides on the canvas. **Fold** predicts the structure of a sequence and its free energy, once or again after every change. Full undo and redo. |
| **Arrange** | Move a helix with everything attached to it, rotate it about its junction, mirror, tighten or loosen the layout. The overlap check reruns on every change. |
| **Style** | Disks, rings, letters or a trace; seven colorings, one of them by strand; numbering, backbone and pair styles; light and dark themes. |
| **Export** | SVG and PNG figures. Drawings save as `.rnadoc.json` and reopen exactly as left. |

### Tables of structures

Open a table with one structure per row and page through it, search it, or view many rows at once at
a shared scale. A reactivity column colors each drawing, and sequence shared by every row (for
example primer sites) can be trimmed.

![Twelve designs from a CSV file drawn side by side and colored by reactivity](docs/images/table-grid.png)

### Files it reads

| Kind | Formats |
|---|---|
| Structure | dot-bracket (`.dbn`, `.db`, `.txt`), FASTA, CT, BPSEQ |
| Drawing | `.rnadoc.json` |
| Table | CSV, TSV, JSON, JSON Lines, Parquet |
| Reactivity | `.shape`, `.map`, ShapeMapper profiles, delimited text |

A table needs a `structure` column (also read: `dot_bracket`, `secondary_structure`, `ss`). The
columns `sequence`, `name` and `data` (or `reactivity`, `dms`, `shape`) are used when present. JSON
may be a list of rows or any orientation written by `pandas.DataFrame.to_json`.

### Run it

The editor is published at <https://yesselmanlab.github.io/rna_draw/>. Nothing is uploaded: files
are read and drawn in the browser.

A link can open a drawing. The editor reads `structure`, `sequence`, `name` and `theme` (`light` or
`dark`) after the `#` of its address, a part of a link that browsers do not send to the server:

```text
https://yesselmanlab.github.io/rna_draw/#structure=((((....))))&sequence=GGCAGAAAUGCC&theme=light
```

To run it locally:

```shell
cd web
npm install
npm run wasm     # builds the engine; needs Emscripten
npm run dev      # http://localhost:5173
```

For the desktop app, build the web app first (`npm run build` in `web/`), then:

```shell
cd electron
npm install
npm start
```

## Python library and command line

### Install

On Linux, which includes Google Colab, a prebuilt wheel installs in seconds with no compiler. Wheels
are built for Python 3.10 to 3.13 on every change to `main`.

```shell
python -m pip install rna_draw --find-links https://github.com/YesselmanLab/rna_draw/releases/expanded_assets/wheels
```

Elsewhere, install from source. The engine is compiled during installation, which takes under a
minute and needs a C++17 compiler; CMake is fetched automatically.

```shell
python -m pip install git+https://github.com/YesselmanLab/rna_draw.git
```

### In a notebook

The [demo notebook](examples/rna_draw_demo.ipynb) walks through everything below.
[Open it in Google Colab](https://colab.research.google.com/github/YesselmanLab/rna_draw/blob/main/examples/rna_draw_demo.ipynb)
to try it with nothing installed on your computer.

| Function | What it does |
|---|---|
| `rd.figure` | Draws one structure as an SVG figure. |
| `rd.grid` | Draws many structures in one figure, at one scale. |
| `rd.editor` | Opens a structure in the interactive editor, inside the notebook. |

#### One figure

`rna_draw.figure` lays out a structure and draws it as SVG in C++. A Jupyter cell that ends in a
figure shows it inline.

```python
import rna_draw as rd

rd.figure("(((((....)))))", "GGGACUUCGGUCCC")
```

| Argument | Purpose |
|---|---|
| `color` | `base`, `paired`, `element`, `position`, `data`, `strand` or `plain`. |
| `style` | `disks`, `rings`, `letters` or `trace`. |
| `data` | One value per nucleotide, for example reactivity. `None` marks a missing value. |
| `numbers` | `False` for no position numbers, or the interval between them. |
| `dark`, `background` | Colors for a dark page, and a fill behind the drawing. |
| `exterior`, `diagram`, `orientation` | Layout options, as in the options table below. |
| `dock_pseudoknots` | `True` moves one strand of each pseudoknot stem next to its partner and draws the stem as a helix, stretching the linkers either side. A stem that cannot be moved cleanly keeps its line. The editor has the same switch, *Pseudoknots as helices*, under Layout. |

```python
drawn = rd.figure(structure, sequence, data=reactivity, style="rings")
drawn.flagged             # False: the layout passed the overlap check
drawn.save("figure.svg")
```

Nucleotides that overlap are drawn with a red ring, so a flagged figure shows where to look.

#### Several strands

A `+` or `&` separates strands. Each strand gets its own 5′ and 3′ labels, the backbone stops at the
break, and `color="strand"` colors each strand. A blunt duplex end is drawn as an ordinary pair. The
editor reads the same notation in its Sequence and Structure fields.

```python
rd.figure("((((((....+....))))))", "GGCAGCAAAA+AAAAGCUGCC", color="strand")
rd.figure("((((((+))))))", "GGCAGC+GCUGCC", color="strand")
```

#### A grid of structures

`rna_draw.grid` draws several structures in one figure. Every tile is at the same scale, so sizes
compare, and a name sits under each. It takes the arguments of `figure` for all tiles, or figures
already drawn when tiles need different options. A grid wider than `width` (960 pixels by default)
is scaled down to fit.

```python
rd.grid(structures, sequences, names=names, columns=4, color="element")
```

![Eight structures drawn in a grid and colored by structural element](docs/images/notebook-grid.png)

#### The editor in a notebook

`rna_draw.editor` opens a structure in the interactive editor, inside the notebook: move and rotate
helices, change pairs, recolor, and export SVG or PNG. It opens in light colors to match the page;
`dark=True` opens it dark, and the button at its top right switches between the two.

```python
rd.editor("(((((....)))))", "GGGACUUCGGUCCC", name="hairpin")
rd.editor("(((((....)))))", "GGGACUUCGGUCCC", dark=True)
```

The editor runs in the browser from the published page, so it needs an internet connection; `url=`
points it at a local copy instead. Changes made in the editor stay in the editor: save or export
from its toolbar.

### PNG figures from the command line

The original renderer draws PNG files with matplotlib. Each call has the same form on the command
line and in Python.

```shell
rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -render_type res_type -out hairpin
```

```python
import rna_draw as rd

rd.rna_draw(ss="(((((....)))))", seq="GGGACUUCGGUCCC", render_type="res_type", out="hairpin")
```

| `render_type="res_type"` | `render_type="paired"` | `data_str=...` |
|:---:|:---:|:---:|
| ![tRNA colored by base](docs/images/python-base.png) | ![tRNA colored by pairing](docs/images/python-paired.png) | ![tRNA colored by reactivity](docs/images/python-data.png) |

### Options

| Option | Purpose |
|---|---|
| `ss`, `seq` | Dot-bracket structure and sequence. Pseudoknots use `[]`, `{}` and `<>`. |
| `out` | Output file name, without the `.png` extension. |
| `render_type` | Color scheme: `res_type`, `paired`, `motif` or `none`. |
| `color_str` | Explicit colors, which override the scheme. Ranges such as `1-5:r;6-13:b`, or one code per nucleotide such as `rrrrbbbbbgggg`. Accepts the codes `r g b y c m w e o` and any [xkcd color name](https://xkcd.com/color/rgb/). |
| `default_color` | Color for nucleotides nothing else colors. |
| `data_str`, `data_file` | Per-nucleotide values, given inline separated by `;` or read from a reactivity file. |
| `data_palette`, `data_vmin`, `data_vmax` | Matplotlib palette and the value range it spans. |
| `data_ignore_restype` | Bases whose values are not drawn, for example `GU` for DMS. |
| `exterior` | Shape of the exterior loop: `auto`, `line`, `arc` or `circle`. |
| `diagram` | `standard`, `circle_plot` or `arc_plot`. |
| `orientation` | `auto`, `wide` or `tall`. |
| `doc`, `save_doc` | Draw from, or write, a `.rnadoc.json` drawing shared with the editor. |

`rna_draw -h` lists every option.

### Layout without drawing

```python
from rna_draw import check_overlaps, layout_guaranteed

result = layout_guaranteed("((((....))))..((((....))))")
result.flagged   # False: the layout passed the overlap check
```

## How the layout works

Structures pass through up to four engines, most compact first, and the first result that passes the
overlap checker is used:

1. an RNApuzzler-style layout with loop-inflation repair,
2. a constructive layout that is free of overlaps by construction,
3. a pseudoknot layout that draws crossing pairs over a nested drawing (a stack of them as one mark:
   a line beside each run of residues and one dashed line joining the two),
4. a circle, which always succeeds and is always flagged.

[docs/layout_algorithm.md](docs/layout_algorithm.md) describes each stage and the measurements behind
it.

## Development

```shell
pip install -e ".[dev]"                 # builds the Python extension
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release && cmake --build build
ctest --test-dir build                  # C++ unit tests
pytest -q -n auto                       # Python tests, including C++ parity checks
ruff check .

cd web && npm test                      # editor model, file readers, rendering
npm run check                           # type check
npm run build && npm run test:render    # the built app in headless Chromium
cd ../electron && npm test              # desktop app smoke test
```

Continuous integration runs all of the above on Linux for every push. On `main` it also publishes
the editor to GitHub Pages and uploads the Linux wheels to the
[`wheels` release](https://github.com/YesselmanLab/rna_draw/releases/tag/wheels).

### Repository layout

| Path | Contents |
|---|---|
| `include/rna_layout/`, `src/layout_core/` | C++ layout engine, overlap checker, Python and WebAssembly bindings, unit tests |
| `src/fold_wasm/` | The editor's folding module: a one-function wrapper around ViennaRNA and its build script; the built module is in `web/src/engine/fold/` |
| `rna_draw/` | Python package: figures, grids and the notebook editor, the matplotlib renderer, reactivity readers, command line |
| `examples/` | Demo notebook |
| `web/` | Editor (Svelte 5, TypeScript, Vite) |
| `electron/` | Desktop shell around the built editor |
| `tests/`, `benchmarks/` | Python tests and the layout quality and speed benchmarks |
| `docs/` | Layout algorithm notes and README images |

## Credits

Developed by the [Yesselman Lab](https://github.com/YesselmanLab) at the University of
Nebraska–Lincoln. The primary layout follows the RNApuzzler algorithm (Wiegreffe et al., 2019),
reimplemented here in C++. Folding in the editor is the
[ViennaRNA Package](https://www.tbi.univie.ac.at/RNA/) (Lorenz et al., 2011) compiled to WebAssembly,
under [its own licence](web/src/engine/fold/VIENNARNA_LICENSE.txt); the layout engine and the Python
library contain none of it.
