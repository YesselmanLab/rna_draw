# The editor

A static web app (`web/`) that also runs as a desktop app (`electron/`), with installers for macOS,
Windows and Linux on the [releases page](https://github.com/YesselmanLab/rna_draw/releases/latest).

| | |
|---|---|
| **Edit** | Type a sequence or dot-bracket structure and the drawing follows. A `+` or `&` separates strands. Add or remove pairs and nucleotides on the canvas. **MFE** shows the predicted fold of the sequence and its free energy in place of the target structure. Full undo and redo. |
| **Arrange** | Move a helix with everything attached to it, rotate it about its junction, mirror, tighten or loosen the layout. The overlap check reruns on every change; with **Overlap warnings** ticked under *Customize appearance* it marks nucleotides that touch and says so on the canvas. The warnings are off until you tick it. |
| **Style** | Disks, rings, letters or a trace; seven colorings, one of them by strand; numbering, backbone width and color, and pair styles; light and dark themes. |
| **Export** | SVG and PNG figures. With *Transparent background* the inside of rings and letters is see-through too, so the figure sits on a page of any color. When the drawing is colored by data, *Include measurement legend* adds the color ramp, the values at its ends and the color of a missing value under it. With the grid on screen, *Grid as SVG* and *Grid as PNG* write its scenes as one figure, in order, each with its name. Drawings save as `.rnadoc.json` and reopen exactly as left. |

## Tables of structures

Open a table with one structure per row and each row becomes a scene: page through them, search
them, or view many at once, each fitted to its tile. A reactivity column colors each drawing, and sequence shared by every row (for
example primer sites) can be trimmed.

Search finds words in names, sequences, dot-bracket and the table's other columns. **Filter**, beside
it, opens a bar across the top that narrows the scenes by a motif and by length:

| Field | Takes | Example |
| --- | --- | --- |
| Sequence motif | letters, any case, T read as U; N, R, Y and the other IUPAC letters stand for several | `GNRA` |
| Structure motif | `.` `(` `)`, found at the same nucleotides as the sequence motif | `(....)` |
| Both, several strands | `&` between strands, which may lie anywhere in the molecule | `GAG&CAC` with `(.(&).)` |

Brackets that pair in the motif must be partners in the molecule, so `(....)` is a hairpin loop of
exactly four and `(.(&).)` a 1×1 internal loop. "Common motifs" fills the fields in for a few of these.

Keys: `←` `→` (or Page Up, Page Down) step through the scenes that pass, Home and End go to the first
and last, `G` switches between one drawing and the grid, `/` goes to the search, `N` adds a scene and
`O` opens a file. The `?` button lists every shortcut.

![Twelve designs from a CSV file drawn side by side and colored by reactivity](images/table-grid.png){ .themed }

## Files it reads

| Kind | Formats |
|---|---|
| Structure | dot-bracket (`.dbn`, `.db`, `.txt`), FASTA, CT, BPSEQ |
| Session (what Save writes) | `.rnadoc.json` |
| Table | CSV, TSV, JSON, JSON Lines, Parquet |
| Reactivity | `.shape`, `.map`, ShapeMapper profiles, delimited text |

[Example tables](reference.md#example-files) in every format are there to download and change. A table needs a `structure` column (also read: `dot_bracket`, `secondary_structure`, `ss`). The
columns `sequence`, `name` and `data` (or `reactivity`, `dms`, `shape`) are used when present. JSON
may be a list of rows or any orientation written by `pandas.DataFrame.to_json`.

A structure file with several `>name` records opens with a scene for each, named by its record.
In dot-bracket text a sequence or structure may run over several lines, and the two may stand side by
side on one line. A structure with a bracket that has no partner is refused with a message, in a file
and in the Structure line, rather than drawn with that nucleotide unpaired.
[Commands and file formats](reference.md) shows an example of each format. A shorter guide is in the
editor: **Files Open reads**, under the name at the top left.

**Open** in the top bar reads all of them, and so does dropping a file on the drawing. A reactivity
file, or a table with no structure column, colors the drawing shown instead of replacing it.

## Insert a piece, lengthen a helix

With the Edit tool, select a nucleotide and the bar beside it offers:

- **Add pair** stacks a new pair inside the selected pair. The selection stays, so each further click
  lengthens the helix by one pair.
- **Insert** adds what is typed in the box beside it after the selection: letters for an unpaired run
  (`GAAA`), dot-bracket for a structure (`((((....))))`), or both separated by a space
  (`GGGGAAAACCCC ((((....))))`). With the box empty it adds one nucleotide. A piece without letters is
  filled with `N`.

Each is one undo step, and colors and marks stay with their nucleotides.

## Sessions, scenes and more than one structure

A **session** is one drawing or many **scenes**, saved together in one file. The rows of an opened table are scenes, and **+ Scene**
in the top bar adds one as a copy of the scene shown and shows the scenes side by side, the new one
outlined; click it to lay it out, recolor or replace it. With more than
one scene, the controls beside **Save** page through them, search them, delete the one shown, and
show many side by side; the name at the top left
opens the session's name and the shown scene's name, and both can be changed. Scenes from a table take
their names from its `name` column. Each scene keeps its own style: shape, color
choice and layers. Rows of a table take the look on screen until you edit one or give it data, which is then kept as you left it: its values, and its undo steps while the editor stays open.
**Apply this look to all scenes**, under Customize appearance, gives every scene the style, coloring and layers of
the one shown. The grid draws each scene as it was left: its own look, the nucleotides moved by hand
and the colors painted on them. Data values opened or pasted for a scene are saved with it, and so is the structure as given when the predicted fold is the one shown. Save writes
every scene to the one `.rnadoc.json` file, named after the session, and Open brings them all back; the Python package reads the first scene and keeps the
rest when it saves. Undo steps back within a scene, not across a switch of scenes.

To draw several strands together, type them in one structure with `+` between them
(`((((....))))+(((...)))`); each is a strand of its own.

## Target and predicted fold

**Target | MFE**, at the top of the Edit panel, switches the drawing between the structure as given and
the structure the sequence is predicted to fold into, with its free energy in kcal/mol. The prediction
is ViennaRNA's minimum free energy fold, run in the browser. While MFE is shown the structure is folded
again whenever the sequence changes, so changing a letter shows what it does to the fold. It works on
one strand under 500 nt; each switch is one undo step.

*Mark where target and MFE differ*, below it, puts an amber halo on every nucleotide that pairs
differently in the target and in the predicted fold, and counts them. It follows the sequence as you
change it, in either view, so you can edit letters until the sequence folds into the target.

## Pseudoknots

With the Edit tool, drag from one unpaired nucleotide to another. A pair that crosses pairs already
there becomes a pseudoknot and is written with `[ ]` (then `{ }`, `< >`) in the Structure line.
Its nucleotides are colored as paired, and Unpair removes it like any other pair.

*Pseudoknots*, under Layout (shown with the Move or Rotate tool), chooses how they are drawn. **As
lines**, a pseudoknot is drawn as a line beside each strand, on the outside of a loop, joined by a dashed line.
The dashed line goes around the drawing in straight pieces with as few turns as it can, a nucleotide's
radius outside the solid lines where there is room: never through a nucleotide, and across a backbone
or a pair only when there is no way around. **As helices** moves one strand of each pseudoknot stem
next to its partner and draws the stem as a helix where it can; a stem that cannot be moved cleanly
keeps its lines.

## Helix width and pair symbols

Selected pairs can carry a Leontis–Westhof or other symbol. *Helix width*, under Layout (shown with the Move or Rotate tool), moves the
two strands of every helix further apart to make room for them. A symbol is never drawn over the
nucleotides: adding one widens the helices just enough to draw it full size between them. If you have moved
pieces by hand the helices are left alone and the symbol shrinks to fit; *Widen helices for symbols*
then lays the structure out again at the width the symbols need.

Numbers sit on the outside of the structure, away from a nucleotide's partner or from the inside of
its loop, and move round only when something is in the way.

## Run it

The editor is published at <https://rnadraw.app/>. Nothing is uploaded: files
are read and drawn in the browser.

A link can open a drawing. The editor reads `structure`, `sequence`, `name` and `theme` (`light` or
`dark`) after the `#` of its address, a part of a link that browsers do not send to the server:

```text
https://rnadraw.app/#structure=((((....))))&sequence=GGCAGAAAUGCC&theme=light
```

On a phone the options sit under the drawing; the bar at their top hides them to give the drawing the
whole screen.

The desktop installers are not signed, so macOS and Windows ask for confirmation the first time the app
is opened.

To run it locally:

```shell
cd web
npm install
npm run wasm     # builds the engine; needs Emscripten
npm run dev      # http://localhost:5173
```

For the desktop app from source, build the web app first (`npm run build` in `web/`), then:

```shell
cd electron
npm install
npm start
```
