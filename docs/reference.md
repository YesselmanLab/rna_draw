# Commands and file formats

Every command, option and input format in one place, each with an example that runs as written.

## Command line

Installing the Python package adds one command, `rna_draw`, which writes a PNG figure.
`python -m rna_draw` is the same command.

```shell
rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -out hairpin
```

This writes `hairpin.png`. One structure is given with `-ss`; many are drawn at once from a table
with [`-table`](#batch-mode-a-table-of-structures). CT, BPSEQ and FASTA files are opened by the
[editor](editor.md), not by this command.

### Structure and output

| Option | Takes | Example |
|---|---|---|
| `-ss` | Dot-bracket structure. Required unless `-table` or `-doc` is given. | `-ss "(((((....)))))"` |
| `-seq` | Sequence, one letter per nucleotide. | `-seq GGGACUUCGGUCCC` |
| `-out` | Output name; `.png` is added. | `-out hairpin` |

### Color

| Option | Takes | Example |
|---|---|---|
| `-render_type` | `res_type` (by base), `paired` or `none`. | `-render_type paired` |
| `-color_str` | Colors by range, or one code per nucleotide. These override `-render_type`. | `-color_str "1-5:r;6-9:b;10-14:g"` or `-color_str rrrrrbbbbggggg` |
| `-default_color` | Color of nucleotides nothing else colors. | `-default_color "light grey"` |

Color codes are `r g b y c m w e o` (red, green, blue, yellow, cyan, magenta, white, grey, orange).
Any [xkcd color name](https://xkcd.com/color/rgb/) also works in a range, for example `1-5:dusty rose`.

### Color by data

| Option | Takes | Example |
|---|---|---|
| `-data_str` | One value per nucleotide, separated by `;`. | `-data_str "0.05;0.02;0.61;0.92"` |
| `-data_file` | A [reactivity file](#reactivity-files). | `-data_file hairpin.shape` |
| `-data_palette` | A matplotlib palette name. | `-data_palette viridis` |
| `-data_vmin`, `-data_vmax` | The values at the ends of the palette; values outside are clipped. | `-data_vmin 0 -data_vmax 1` |
| `-data_ignore_restype` | Bases whose values are not drawn. | `-data_ignore_restype GU` (for DMS) |
| `-data_index_col`, `-data_value_col`, `-data_error_col` | The column of `-data_file` that holds the position, the value or its error: a header name or a number counted from 0. | `-data_index_col position -data_value_col reactivity` |
| `-data_delimiter` | `","`, `";"`, `"\t"` or `whitespace`. | `-data_delimiter ","` |
| `-data_base` | `0` or `1`: what the file calls the first nucleotide. | `-data_base 1` |

The column, delimiter and base options are only needed when a file is ambiguous; the reader then
stops and says which one to give rather than guessing.

```shell
rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -data_file hairpin.shape -data_ignore_restype GU -out dms
```

### Layout

| Option | Takes | Example |
|---|---|---|
| `-exterior` | Shape of the exterior loop: `auto`, `line`, `arc` or `circle`. | `-exterior arc` |
| `-diagram` | `standard`, `circle_plot` or `arc_plot`. | `-diagram arc_plot` |
| `-orientation` | `auto`, `wide` or `tall`. | `-orientation wide` |

### Saved drawings

| Option | Takes | Example |
|---|---|---|
| `-save_doc` | Also write the drawing as a `.rnadoc.json` file, which the editor opens. | `-save_doc hairpin.rnadoc.json` |
| `-doc` | Draw a `.rnadoc.json` file instead of `-ss`. | `-doc hairpin.rnadoc.json -out again` |
| `-style` | Style preset used with `-doc`: a preset name or a `.rnastyle.json` file. | `-style default` |

### Batch mode: a table of structures

`-table` draws every row of a [table](#tables-of-structures) in one call. `-out` is then a directory,
made if it is not there, and each row is written into it as a PNG named after the row.

```shell
rna_draw -table designs.csv -out figures -jobs 4
```

```text
3 of 3 structures drawn in figures/
```

| Option | Takes | Example |
|---|---|---|
| `-table` | A `.csv`, `.tsv`, `.json`, `.jsonl` or `.parquet` table. | `-table designs.csv` |
| `-out` | The directory the figures go in. | `-out figures` |
| `-jobs` | How many rows are drawn at the same time, each on its own processor core. The default is 1. | `-jobs 4` |

- Every other option applies to all rows, so `-render_type paired` or `-exterior arc` sets the look of
  the whole batch.
- A row with a data column is colored by it, under the `-data_palette`, `-data_vmin`, `-data_vmax` and
  `-data_ignore_restype` options. Give `-data_vmin` and `-data_vmax` so every figure uses one scale.
- Characters a file name cannot hold become `_`, and rows that share a name are written as `name.png`,
  `name-2.png`, `name-3.png`.
- A row that cannot be drawn is named with the reason, the other rows are still drawn, and the
  command exits with an error.
- Reading Parquet needs pandas and pyarrow (`pip install pandas pyarrow`); the other formats need
  nothing more.

For SVG figures, or one sheet with every structure on it, read the table in Python:

```python
import rna_draw as rd

rows = rd.read_table("designs.csv")
for row in rows:
    rd.figure(row.structure, row.sequence, data=row.data).save(f"{row.name}.svg")

sheet = rd.grid([row.structure for row in rows], [row.sequence for row in rows], names=[row.name for row in rows])
sheet.save("designs.svg")
```

### Messages

A problem with the input prints one line that starts with `rna_draw: error:` and the command exits
with status 1; nothing is written.

| Message | What to do |
|---|---|
| `Unmatched '(' at position 1` | A bracket has no partner. Positions count from 1. |
| `sequence and structure must be the same length` | Count both; a strand break (`+` or `&`) must be at the same place in each. |
| `data has 3 values but the sequence has 12 residues` | `-data_str` needs one value per nucleotide. Write `NA` for a missing one. |
| `unknown code 'q'` | A color in `-color_str` is not one of the codes or an xkcd color name. |
| `cannot tell which column is the residue index` | The reactivity file is ambiguous: name the columns with `-data_index_col` and `-data_value_col`. |
| `index base is ambiguous` | Say whether the file counts from 0 or 1 with `-data_base`, or check that the file belongs to this sequence. |
| `no "structure" column among: …` | The table needs a column named `structure`, `dot_bracket`, `secondary_structure` or `ss`. |
| `not drawn: name: …` | One row of a table could not be drawn; the rest were. |
| `warning: layout for this structure is flagged` | The figure was written, but a pseudoknot is drawn as a line, a fallback layout was used, or nucleotides overlap. See [How the layout works](layout_algorithm.md). |

`rna_draw -h` prints the list of options.

## Python functions

| Function | What it does | Example |
|---|---|---|
| `rd.figure(structure, sequence)` | One structure as an SVG figure. | `rd.figure("(((((....)))))", "GGGACUUCGGUCCC", color="paired")` |
| `Figure.save(path)` | Writes the figure as an SVG file. | `rd.figure("((((....))))").save("hairpin.svg")` |
| `rd.grid(structures, sequences)` | Many structures in one figure, at one scale. | `rd.grid(structures, sequences, names=names, columns=4)` |
| `rd.editor(structure, sequence)` | The interactive editor in a notebook cell. | `rd.editor("(((((....)))))", "GGGACUUCGGUCCC", name="hairpin")` |
| `rd.rna_draw(ss=..., seq=..., out=...)` | The command line above as a function; it takes the same options without the dash. | `rd.rna_draw(ss="(((((....)))))", seq="GGGACUUCGGUCCC", out="hairpin")` |
| `rd.read_table(path)` | The rows of a [table](#tables-of-structures), each with `name`, `structure`, `sequence` and `data`. | `rd.read_table("designs.csv")[0].structure` |
| `layout_guaranteed(structure)` | Coordinates without a picture, and whether the layout is flagged. | `layout_guaranteed("((((....))))").flagged` |
| `check_overlaps(...)` | The independent overlap check on a set of coordinates. | See [Layout without drawing](python.md#layout-without-drawing) |

Options of `rd.figure`, which `rd.grid` also takes for all its tiles:

| Option | Values | Default |
|---|---|---|
| `color` | `"base"`, `"paired"`, `"element"`, `"position"`, `"strand"`, `"data"` | `"base"` |
| `style` | `"disks"`, `"rings"`, `"letters"`, `"trace"` | `"disks"` |
| `data` | One number per nucleotide; `None` or NaN is a missing value. Use with `color="data"`. | none |
| `numbers` | `True`, `False`, or the interval between numbered positions | `True` |
| `number_start` | The number of the first nucleotide | `1` |
| `dark` | Dark colors | `False` |
| `background` | A CSS color; empty is transparent | `""` |
| `exterior`, `diagram`, `orientation` | As on the command line | `"auto"`, `"standard"`, `"auto"` |
| `dock_pseudoknots` | Draw pseudoknots as helices instead of lines | `False` |
| `helix_width` | Distance between the two strands of a helix, 1.0 being the usual | `1.0` |

## Editor keys

| Key | Does |
|---|---|
| `V` `M` `R` `E` | Style, Move, Rotate and Edit tools |
| `F` | Fit the drawing to the window |
| `Z` | Zoom to the selection; `Esc` clears it |
| `+` `−` | Zoom in and out |
| `D` | Switch between the dark and light theme |
| `G` | Switch between one drawing and the grid |
| `←` `→`, Page Up, Page Down, Home, End | Step through scenes |
| `/` | Go to the search |
| `N` | Add a scene |
| `O` | Open a file |
| `⌘C` | Copy the sequence and structure, on two lines, of the selected nucleotides or of the whole drawing |
| `⌘S` | Save the session |
| `⌘Z`, `⇧⌘Z` | Undo, redo |
| `⌘↵` | Draw what is typed in the structure box |
| `?` | List every tool and key |

On Windows and Linux, `Ctrl` takes the place of `⌘`.

## Structures

### Dot-bracket notation

One character per nucleotide. This is what `-ss`, `rd.figure` and the editor's Structure line take.

| Character | Meaning | Example |
|---|---|---|
| `.` | Unpaired | `....` |
| `(` `)` | A pair | `(((((....)))))` |
| `[` `]`, `{` `}`, `<` `>` | Pairs that cross others (pseudoknots) | `.(((((..[[[.))))).........]]].....` |
| `+` or `&` | A break between strands, at the same place in the sequence | `((((((+))))))` with `GGCAGC+GCUGCC` |

A sequence may be DNA or RNA, in either case; the letters are drawn as given.

### Dot-bracket files (`.dbn`, `.db`, `.txt`)

A sequence line then a structure line. The sequence is optional, and so is a `>name` line before it.

```text
>hairpin
GGGACUUCGGUCCC
(((((....)))))
```

The two may also stand side by side on one line:

```text
GGGACUUCGGUCCC (((((....)))))
```

### Several structures in one file (`.fa`, `.fasta`, or any of the above)

Each `>name` starts a record. The editor opens a scene for each.

```text
>hairpin
GGGACUUCGGUCCC
(((((....)))))
>duplex
GGCAGC+GCUGCC
((((((+))))))
```

### CT (`.ct`)

A header line with the length and a name, then one line per nucleotide: position, base, previous,
next, partner (0 if unpaired), position again.

```text
14 hairpin
1 G 0 2 14 1
2 G 1 3 13 2
3 G 2 4 12 3
4 A 3 5 11 4
5 C 4 6 10 5
6 U 5 7 0 6
7 U 6 8 0 7
8 C 7 9 0 8
9 G 8 10 0 9
10 G 9 11 5 10
11 U 10 12 4 11
12 C 11 13 3 12
13 C 12 14 2 13
14 C 13 0 1 14
```

### BPSEQ (`.bpseq`)

One line per nucleotide: position, base, partner (0 if unpaired). Lines starting with `#` are skipped.

```text
1 G 14
2 G 13
3 G 12
4 A 11
5 C 10
6 U 0
7 U 0
8 C 0
9 G 0
10 G 5
11 U 4
12 C 3
13 C 2
14 C 1
```

Pairs that cross in a CT or BPSEQ file are written with `[]`, `{}` and `<>` when it is read.

## Tables of structures

One structure per row. The editor opens a scene for each row, `rna_draw -table` draws a figure for
each, and `rd.read_table` reads them in Python.

| Column | Other names read | Required | Holds |
|---|---|---|---|
| `structure` | `dot_bracket`, `secondary_structure`, `ss` | Yes | Dot-bracket, as above |
| `sequence` | | No | One letter per nucleotide |
| `name` | | No | The scene's name; without it scenes are named `row 1`, `row 2`, … |
| `data` | `reactivity`, `dms`, `shape` | No | One value per nucleotide, which colors the drawing |

Column names are read in any case. Any other columns are kept and can be searched. A row with no
structure is skipped.

### Example files

The same three structures in every format. Download one, open it in [the editor](https://rnadraw.app/)
with **Open**, or draw it with `rna_draw -table designs.csv -out figures`, then put your own rows in.

| File | Format | Shows |
|---|---|---|
| [`designs.csv`](files/designs.csv) | CSV | Names, sequences, structures, and reactivity for one row |
| [`designs.tsv`](files/designs.tsv) | TSV | The same, with tabs |
| [`designs.json`](files/designs.json) | JSON | Reactivity as a list of numbers |
| [`designs.jsonl`](files/designs.jsonl) | JSON Lines | One row per line |
| [`designs.parquet`](files/designs.parquet) | Parquet | The same table written from pandas |
| [`structures-only.csv`](files/structures-only.csv) | CSV | The least a table needs: one column |
| [`hairpin.shape`](files/hairpin.shape) | Reactivity file | Position and value for the `hairpin` row |
| [`hairpin-reactivity.csv`](files/hairpin-reactivity.csv) | Reactivity file | The same values under a header, with the bases |

### CSV (`.csv`)

A data cell holds the values separated by spaces, commas or semicolons, in quotes when it holds
commas. `NA`, `nan`, `null`, `none` or `-` is a missing value. An empty data cell leaves that row
uncolored.

```text
--8<-- "docs/files/designs.csv"
```

[Download `designs.csv`](files/designs.csv)

The least a table needs is one column:

```text
--8<-- "docs/files/structures-only.csv"
```

[Download `structures-only.csv`](files/structures-only.csv)

### TSV (`.tsv`)

The same with tabs between the columns; the values in a data cell are separated by spaces.

```text
--8<-- "docs/files/designs.tsv"
```

[Download `designs.tsv`](files/designs.tsv)

### JSON (`.json`)

A list of rows. The data may be a list of numbers, with `null` for a missing value.

```json
--8<-- "docs/files/designs.json"
```

[Download `designs.json`](files/designs.json)

Every layout that `pandas.DataFrame.to_json` writes is read as well.

### JSON Lines (`.jsonl`)

One row per line.

```json
--8<-- "docs/files/designs.jsonl"
```

[Download `designs.jsonl`](files/designs.jsonl)

### Parquet (`.parquet`), and writing a table from pandas

```python
import pandas as pd

table = pd.read_json("designs.json")
table.to_parquet("designs.parquet")   # or table.to_csv("designs.csv", index=False)
```

[Download `designs.parquet`](files/designs.parquet), which holds the same three rows.

## Reactivity files

One value per nucleotide for a structure already given: `-data_file` on the command line, or
**Open** in the editor with the structure on screen.

### Position and value (`.shape`, `.map`, `.txt`)

Two columns separated by tabs or spaces: the position, counted from 1, and the value. A third column
is read as the error. `-999`, `NA`, `nan` or an empty value is a missing value, which is drawn grey
and never as zero.

```text
--8<-- "docs/files/hairpin.shape"
```

[Download `hairpin.shape`](files/hairpin.shape)

### With a header (`.csv`, `.tsv`, ShapeMapper profiles)

The columns are found by their names. A column of bases is checked against the sequence, so a file
that is shifted by one or belongs to another molecule is refused instead of drawn.

```text
--8<-- "docs/files/hairpin-reactivity.csv"
```

[Download `hairpin-reactivity.csv`](files/hairpin-reactivity.csv)

A file that lists only some positions is read; the positions it leaves out are missing values.

### Pasted values

In the editor's Data box, and in a table's data cell, the values alone are enough: one per nucleotide,
separated by spaces, commas or semicolons.

```text
0.05 0.02 0.04 0.61 0.08 0.92 0.88 0.75 NA 0.03 0.06 0.33 0.41 0.52
```

## Good to know

| | |
|---|---|
| Size | Layouts are tested up to 4,000 nucleotides. Typical structures take milliseconds. |
| Predicted fold | **MFE** in the editor folds one strand of under 500 nucleotides. The Python library and the command line do not fold; give them the structure. |
| Figure formats | The command line writes PNG. `rd.figure` and `rd.grid` write SVG. The editor exports both. |
| Missing values | A missing value is drawn grey, never as zero, everywhere. |
| Numbering | Positions count from 1 in files, messages and `-color_str` ranges. `number_start` in `rd.figure` changes the numbers drawn. |
| Privacy | The editor runs in the browser; structures and data are not sent to a server. Visits to rnadraw.app pages are counted with Cloudflare Web Analytics, which sets no cookies; the desktop app, local copies and visitors in Nebraska (where the lab is) are not counted. |
| Offline | The desktop app and the Python library work without a connection. `rd.editor` in a notebook needs one, or `url=` pointing at a local copy. |

## Saved drawings (`.rnadoc.json`)

What **Save** in the editor and `-save_doc` on the command line write: the structure, the coordinates
after any moves by hand, the colors and the names. It is JSON, made to be reopened rather than
written by hand; a session holds every scene in one file.
