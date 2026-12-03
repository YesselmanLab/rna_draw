<h1 align="center">rna_draw</h1>

<p align="center">
  Draw, edit and compare nucleic acid secondary structures.<br>
  One C++ layout engine behind an interactive editor, a Python library for notebooks and a command line.
</p>

<p align="center">
  <a href="https://yesselmanlab.github.io/rna_draw/"><b>Open the editor in your browser</b></a>
  &nbsp;·&nbsp;
  <a href="https://yesselmanlab.github.io/rna_draw/docs/"><b>Documentation</b></a>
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

## Use it

| You want to | Use |
|---|---|
| Draw or edit a structure now | [The editor](https://yesselmanlab.github.io/rna_draw/) in a browser; nothing is installed or uploaded. **Fold** predicts a structure from a sequence. ([guide](docs/editor.md)) |
| Make figures in a script or notebook | The Python library: `rd.figure`, `rd.grid`, `rd.editor`. ([guide](docs/python.md)) |
| Look through hundreds of designs | Open a CSV, TSV, JSON or Parquet table in the editor. ([guide](docs/editor.md)) |
| Draw structures from your own JavaScript, in a browser or Node | The `rna-draw` npm package: `draw(structure)` returns an SVG. ([guide](docs/javascript.md)) |
| Show a structure on your web page | The `<rna-draw>` element, or a link that carries the drawing. ([guide](docs/embed.md)) |
| Work offline | The desktop app (`electron/`), or the editor run locally. ([guide](docs/editor.md)) |
| Have a coding agent set it up or change it | Point it at [AGENTS.md](AGENTS.md). |

```python
import rna_draw as rd

rd.figure("(((((....)))))", "GGGACUUCGGUCCC")        # an SVG figure; shows inline in a notebook
```

```html
<script type="module" src="https://yesselmanlab.github.io/rna_draw/embed.js"></script>
<rna-draw structure="(((((....)))))" sequence="GGGACUUCGGUCCC"></rna-draw>
```

On Linux, which includes Google Colab, the library installs from a prebuilt wheel; elsewhere it
compiles in under a minute ([install](docs/python.md)).

```shell
python -m pip install rna_draw --find-links https://github.com/YesselmanLab/rna_draw/releases/expanded_assets/wheels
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

[AGENTS.md](AGENTS.md) has the setup, build, run and test commands for every part of the repository,
written so that a person or a coding agent can follow them. Continuous integration runs all the tests
on Linux for every push. On `main` it also publishes the editor and the documentation to GitHub Pages
and uploads the Linux wheels to the
[`wheels` release](https://github.com/YesselmanLab/rna_draw/releases/tag/wheels).

## Credits

rna_draw is released under the [MIT licence](LICENSE).

Developed by the [Yesselman Lab](https://github.com/YesselmanLab) at the University of
Nebraska–Lincoln. The primary layout follows the RNApuzzler algorithm (Wiegreffe et al., 2019),
reimplemented here in C++. Folding in the editor is the
[ViennaRNA Package](https://www.tbi.univie.ac.at/RNA/) (Lorenz et al., 2011) compiled to WebAssembly,
under [its own licence](web/src/engine/fold/VIENNARNA_LICENSE.txt); the layout engine and the Python
library contain none of it.
