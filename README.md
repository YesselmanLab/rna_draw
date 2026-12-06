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

![rna_draw in a browser, as a desktop app, on a phone, in Python, on the command line, in JavaScript and on a web page](https://raw.githubusercontent.com/YesselmanLab/rna_draw/main/docs/images/everywhere.png)

## Why rna_draw

- **Independent overlap validation.** Each layout is evaluated by an independent overlap checker,
  and any detected overlaps are explicitly flagged. This validation applies across structures ranging
  from 13-nucleotide hairpins to 4,000-nucleotide rRNAs, including structures containing pseudoknots.
- **Consistent rendering across interfaces.** A shared C++17 layout engine is compiled natively for
  Python and to WebAssembly for the browser-based editor, ensuring consistent layouts across the
  editor, library, and command-line interface.
- **Computational efficiency.** Typical structures are laid out in milliseconds. The editor operates
  entirely within the browser, without requiring a server.
- **Data-driven visualization.** Nucleotides can be colored by base identity, pairing status,
  structural element, sequence position, strand, or per-nucleotide measurements, including DMS and
  SHAPE reactivities.
- **Notebook integration.** Individual figures, grids of multiple structures, and an embedded
  interactive editor are each accessible through a single function call.

## Use it

| You want to | Use |
|---|---|
| Draw or edit a structure now | [The editor](https://yesselmanlab.github.io/rna_draw/) in a browser; nothing is installed or uploaded. **MFE** shows what a sequence is predicted to fold into. ([guide](https://yesselmanlab.github.io/rna_draw/docs/editor/)) |
| Make figures in a script or notebook | The Python library: `rd.figure`, `rd.grid`, `rd.editor`. ([guide](https://yesselmanlab.github.io/rna_draw/docs/python/)) |
| Look through hundreds of designs | Open a CSV, TSV, JSON or Parquet table in the editor. ([guide](https://yesselmanlab.github.io/rna_draw/docs/editor/)) |
| Draw structures from your own JavaScript, in a browser or Node | The `rna-draw` npm package: `draw(structure)` returns an SVG. ([guide](https://yesselmanlab.github.io/rna_draw/docs/javascript/)) |
| Show a structure on your web page | The `<rna-draw>` element, or a link that carries the drawing. ([guide](https://yesselmanlab.github.io/rna_draw/docs/embed/)) |
| Work offline | The desktop app, with installers for macOS, Windows and Linux on the [releases page](https://github.com/YesselmanLab/rna_draw/releases/latest), or the editor run locally. ([guide](https://yesselmanlab.github.io/rna_draw/docs/editor/)) |
| Have a coding agent set it up or change it | Point it at [AGENTS.md](https://github.com/YesselmanLab/rna_draw/blob/main/AGENTS.md). |

```python
import rna_draw as rd

rd.figure("(((((....)))))", "GGGACUUCGGUCCC")        # an SVG figure; shows inline in a notebook
```

```html
<script type="module" src="https://yesselmanlab.github.io/rna_draw/embed.js"></script>
<rna-draw structure="(((((....)))))" sequence="GGGACUUCGGUCCC"></rna-draw>
```

The library installs from PyPI as a prebuilt wheel on Linux, macOS and Windows, with no compiler
([install](https://yesselmanlab.github.io/rna_draw/docs/python/)).

```shell
python -m pip install rna_draw
```

## How the layout works

Structures pass through up to four engines, most compact first, and the first result that passes the
overlap checker is used:

1. an RNApuzzler-style layout with loop-inflation repair,
2. a constructive layout that is free of overlaps by construction,
3. a pseudoknot layout that draws crossing pairs over a nested drawing (a stack of them as one mark:
   a line beside each run of residues and one dashed line joining the two),
4. a circle, which always succeeds and is always flagged.

[docs/layout_algorithm.md](https://yesselmanlab.github.io/rna_draw/docs/layout_algorithm/) describes each stage and the measurements behind
it.

## Development

[AGENTS.md](https://github.com/YesselmanLab/rna_draw/blob/main/AGENTS.md) has the setup, build, run and test commands for every part of the repository,
written so that a person or a coding agent can follow them. Continuous integration runs all the tests
on Linux for every push. On `main` it also publishes the editor and the documentation to GitHub Pages
and uploads the Linux wheels to the
[`wheels` release](https://github.com/YesselmanLab/rna_draw/releases/tag/wheels). Publishing a GitHub release builds the package and the desktop installers for Linux, macOS and Windows,
sends the package to [PyPI](https://pypi.org/project/rna_draw/) and attaches the installers to the release (`.github/workflows/release.yml`).
[CHANGELOG.md](https://github.com/YesselmanLab/rna_draw/blob/main/CHANGELOG.md) lists what each version changed.

## Citing and credits

Developed by the [Yesselman Lab](https://github.com/YesselmanLab) at the University of
Nebraska–Lincoln and released under the [MIT licence](https://github.com/YesselmanLab/rna_draw/blob/main/LICENSE).
To cite rna_draw, use *Cite this repository* on GitHub or see [Citing and references](https://yesselmanlab.github.io/rna_draw/docs/citing/).

rna_draw builds on:

- **RNApuzzler**, the algorithm behind the primary layout, reimplemented here in C++. Wiegreffe D, Alexander D, Stadler PF,
  Zeckzer D. *Bioinformatics* 2019;35(8):1342–1349. [doi:10.1093/bioinformatics/bty817](https://doi.org/10.1093/bioinformatics/bty817)
- **ViennaRNA Package 2.0**, which predicts the fold in the editor, compiled to WebAssembly under
  [its own licence](https://github.com/YesselmanLab/rna_draw/blob/main/web/src/engine/fold/VIENNARNA_LICENSE.txt). Lorenz R, et al.
  *Algorithms for Molecular Biology* 2011;6:26. [doi:10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)
- **bpRNA**, the structures the layout is measured on. Danaee P, et al. *Nucleic Acids Research* 2018;46(11):5381–5394.
  [doi:10.1093/nar/gky285](https://doi.org/10.1093/nar/gky285)
- **Leontis–Westhof** base-pair symbols. Leontis NB, Westhof E. *RNA* 2001;7(4):499–512.
  [doi:10.1017/S1355838201002515](https://doi.org/10.1017/S1355838201002515)
