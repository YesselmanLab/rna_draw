# Python library and command line

## Install

rna_draw is on [PyPI](https://pypi.org/project/rna_draw/). A prebuilt wheel installs in seconds with
no compiler on Linux (which includes Google Colab), macOS and Windows, for Python 3.9 and later.

```shell
python -m pip install rna_draw
```

For the newest code on `main`, install from source. The engine is compiled during installation, which
takes under a minute and needs a C++17 compiler; CMake is fetched automatically.

```shell
python -m pip install git+https://github.com/YesselmanLab/rna_draw.git
```

## In a notebook

The [demo notebook](https://github.com/YesselmanLab/rna_draw/blob/main/examples/rna_draw_demo.ipynb) walks through everything below.
[Open it in Google Colab](https://colab.research.google.com/github/YesselmanLab/rna_draw/blob/main/examples/rna_draw_demo.ipynb)
to try it with nothing installed on your computer.

| Function | What it does |
|---|---|
| `rd.figure` | Draws one structure as an SVG figure. |
| `rd.grid` | Draws many structures in one figure, at one scale. |
| `rd.editor` | Opens a structure in the interactive editor, inside the notebook. |

### One figure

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
| `dark`, `background` | Colors for a dark page, and a fill behind the drawing. With no `background` the figure is transparent, the inside of rings and letters included. |
| `exterior`, `diagram`, `orientation` | Layout options, as in the options table below. |
| `dock_pseudoknots` | `True` moves one strand of each pseudoknot stem next to its partner and draws the stem as a helix, stretching the linkers either side. A stem that cannot be moved cleanly keeps its line. The editor has the same choice, *Pseudoknots: As helices*, under Layout. |

```python
drawn = rd.figure(structure, sequence, data=reactivity, style="rings")
drawn.flagged             # False: nothing overlaps and no fallback was needed
drawn.num_overlaps        # 0
drawn.save("figure.svg")
```

`flagged` is `True` when the drawing needs a look: nucleotides overlap (`num_overlaps` counts them,
and each is drawn with a red ring), a pseudoknot is drawn as a joining line, or a fallback layout
was used. A structure with a bracket that has no partner raises `ValueError`.

### Several strands

A `+` or `&` separates strands. Each strand gets its own 5′ and 3′ labels, the backbone stops at the
break, and `color="strand"` colors each strand. A blunt duplex end is drawn as an ordinary pair. The
editor reads the same notation in its Sequence and Structure fields.

```python
rd.figure("((((((....+....))))))", "GGCAGCAAAA+AAAAGCUGCC", color="strand")
rd.figure("((((((+))))))", "GGCAGC+GCUGCC", color="strand")
```

### A grid of structures

`rna_draw.grid` draws several structures in one figure. Every tile is at the same scale, so sizes
compare, and a name sits under each. It takes the arguments of `figure` for all tiles, or figures
already drawn when tiles need different options. A grid wider than `width` (960 pixels by default)
is scaled down to fit.

```python
rd.grid(structures, sequences, names=names, columns=4, color="element")
```

![Eight structures drawn in a grid and colored by structural element](images/notebook-grid.png){ .themed }

### The editor in a notebook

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

## PNG figures from the command line

The original renderer draws PNG files with matplotlib. Each call has the same form on the command
line and in Python.

```shell
rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -render_type res_type -out hairpin
```

```python
import rna_draw as rd

rd.rna_draw(ss="(((((....)))))", seq="GGGACUUCGGUCCC", render_type="res_type", out="hairpin")
```

On the command line, input that cannot be drawn prints one line saying why and exits with an error.
`rna_draw -table designs.csv -out figures -jobs 4` draws every row of a table; see
[batch mode](reference.md#batch-mode-a-table-of-structures).

| `render_type="res_type"` | `render_type="paired"` | `data_str=...` |
|:---:|:---:|:---:|
| ![tRNA colored by base](images/python-base.png) | ![tRNA colored by pairing](images/python-paired.png) | ![tRNA colored by reactivity](images/python-data.png) |

[Commands and file formats](reference.md) lists every option of the command line and of `rd.figure`,
each with an example, and the files `-data_file` reads.

## Layout without drawing

```python
from rna_draw import check_overlaps, layout_guaranteed

result = layout_guaranteed("((((....))))..((((....))))")
result.flagged   # False: the layout passed the overlap check
```
