# The editor

A static web app (`web/`) that also runs as a desktop app (`electron/`).

| | |
|---|---|
| **Edit** | Type a sequence or dot-bracket structure and the drawing follows. A `+` or `&` separates strands. Add or remove pairs and nucleotides on the canvas. **Fold** predicts the structure of a sequence and its free energy, once or again after every change. Full undo and redo. |
| **Arrange** | Move a helix with everything attached to it, rotate it about its junction, mirror, tighten or loosen the layout. The overlap check reruns on every change. |
| **Style** | Disks, rings, letters or a trace; seven colorings, one of them by strand; numbering, backbone and pair styles; light and dark themes. |
| **Export** | SVG and PNG figures. Drawings save as `.rnadoc.json` and reopen exactly as left. |

## Tables of structures

Open a table with one structure per row and page through it, search it, or view many rows at once at
a shared scale. A reactivity column colors each drawing, and sequence shared by every row (for
example primer sites) can be trimmed.

![Twelve designs from a CSV file drawn side by side and colored by reactivity](images/table-grid.png)

## Files it reads

| Kind | Formats |
|---|---|
| Structure | dot-bracket (`.dbn`, `.db`, `.txt`), FASTA, CT, BPSEQ |
| Drawing | `.rnadoc.json` |
| Table | CSV, TSV, JSON, JSON Lines, Parquet |
| Reactivity | `.shape`, `.map`, ShapeMapper profiles, delimited text |

A table needs a `structure` column (also read: `dot_bracket`, `secondary_structure`, `ss`). The
columns `sequence`, `name` and `data` (or `reactivity`, `dms`, `shape`) are used when present. JSON
may be a list of rows or any orientation written by `pandas.DataFrame.to_json`.

## Insert a piece, lengthen a helix

With the Edit tool, select a nucleotide and the bar beside it offers:

- **Add pair** stacks a new pair inside the selected pair. The selection stays, so each further click
  lengthens the helix by one pair.
- **Insert** adds what is typed in the box beside it after the selection: letters for an unpaired run
  (`GAAA`), dot-bracket for a structure (`((((....))))`), or both separated by a space
  (`GGGGAAAACCCC ((((....))))`). With the box empty it adds one nucleotide. A piece without letters is
  filled with `N`.

Each is one undo step, and colors and marks stay with their nucleotides.

## Fold a sequence

**Fold**, beside the Sequence line, predicts the structure of the sequence and shows its free energy
in kcal/mol. It is ViennaRNA's minimum free energy fold, run in the browser. With **as I edit** ticked
the structure is folded again whenever the sequence changes, so changing a letter shows what it does
to the fold. Fold works on one strand; a fold is one undo step.

## Helix width and pair symbols

Selected pairs can carry a Leontis–Westhof or other symbol. *Helix width*, under Layout (shown with the Move or Rotate tool), moves the
two strands of every helix further apart to make room for them.

## Run it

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
