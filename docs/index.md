# rna_draw

Draw, edit and compare nucleic acid secondary structures. One C++ layout engine is behind an
interactive editor, a Python library for notebooks and a command line, so all of them draw the same
picture.

![The rna_draw editor showing tRNA-Phe colored by base](images/editor.png)

## Which way to use it

| You want to | Use | Needs |
|---|---|---|
| Draw or edit a structure now | [The editor](https://yesselmanlab.github.io/rna_draw/) in a browser | Nothing installed |
| See what a sequence folds into | **Fold** in [the editor](editor.md) | Nothing installed |
| Make figures in a script or notebook | [`rd.figure` and `rd.grid`](python.md) | `pip install` |
| Look through hundreds of designs | A CSV or Parquet [table in the editor](editor.md) | Nothing installed |
| Draw structures from your own JavaScript | The [`rna-draw` npm package](javascript.md) | `npm install` |
| Show a structure on your web page | The [`<rna-draw>` element or a link](embed.md) | One `<script>` line |
| Work offline, or on files on your disk | The desktop app, or the editor run locally ([Run it](editor.md)) | Node.js |
| Have a coding agent set it up or change it | [AGENTS.md](https://github.com/YesselmanLab/rna_draw/blob/main/AGENTS.md) in the repository | The agent |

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

## How the layout works

Structures pass through up to four engines, most compact first, and the first result that passes the
overlap checker is used:

1. an RNApuzzler-style layout with loop-inflation repair,
2. a constructive layout that is free of overlaps by construction,
3. a pseudoknot layout that draws crossing pairs over a nested drawing (a stack of them as one mark:
   a line beside each run of residues and one dashed line joining the two),
4. a circle, which always succeeds and is always flagged.

[docs/layout_algorithm.md](layout_algorithm.md) describes each stage and the measurements behind
it.
