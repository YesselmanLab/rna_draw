# Changelog

What each version changed for the people who use rna_draw. Add a line under **Unreleased** with any
change a user would notice.

## Unreleased

- Visits to rnadraw.app pages are counted (Cloudflare Web Analytics, no cookies). Structures and data
  still never leave the browser, and the desktop app and local copies are not counted.

## 0.3.0

- Editor: ⌘C (Ctrl+C) copies the sequence and structure on two lines, of the selection or of the
  whole drawing.
- Example tables and reactivity files to download, in every format the docs describe.
- The editor remembers the light or dark theme you chose, and the documentation follows it, with
  dark versions of its figures and screenshots.
- Documentation rebuilt: search, light and dark colors, copy buttons, and an Examples page whose
  figures are drawn from the code shown beside them.
- Editor: overlap warnings are off until *Overlap warnings* is ticked under *Customize appearance*.
- The editor and documentation are at <https://rnadraw.app/>; the old address redirects there.
- Command line: `rna_draw -table designs.csv -out figures` draws every row of a table, `-jobs` rows
  at a time. `rd.read_table` reads the same tables in Python.
- Command line: a structure with a bracket that has no partner is refused with a message instead of
  drawn.
- Documentation: one page lists every command, option and input format with examples.

## 0.2.0

- Exported images keep their letters at any circle size: a PNG or SVG no longer shows dots where the
  screen shows letters.
- In the trace style a strand of one nucleotide is drawn as a point, and the Backbone switch says
  that the trace is the backbone instead of offering to hide it.
- Where two strands meet, each 5′ and 3′ label sits by its own nucleotide.
- The Letters style leaves a visible piece of backbone between letters.
- SVG files write see-through colors as a color and an opacity, which Inkscape reads.
- A scene opened from a table is still found by its row's other columns after a save and reopen.
- Grid tiles count nucleotides, not strand breaks, and show the start of the sequence when two
  scenes share a name.
- The editor names the nucleotide an edit acts on and what it pairs with; Export shows the size of
  the PNG; Go to says which numbers the drawing holds; position numbers are easier to read.
- Layout: *Pseudoknots* is a choice (as lines, as helices) like the others. The layers under
  *Customize appearance* carry small pictures.
- On a phone the header takes two lines, the legend sits above the zoom buttons, and the panel
  under the drawing folds away to give the drawing the screen.

### Editor

- A sequence that comes without a structure is drawn as its predicted fold (ViennaRNA's minimum
  free energy fold), whether typed, pasted or opened from a file such as FASTA; one strand, under
  500 nt. **MFE** is lit, as when the fold is asked for by hand.
- Turning a helix with **Rotate** no longer throws the loop's unpaired nucleotides on top of each
  other: a run longer than half the loop stays on its side, and the helix stops before either of
  its ends reaches the next stem.
- The side panel starts with **Drawing style**, each choice with a small picture of the same three
  nucleotides; the detailed controls are under **Customize appearance**, each row saying its
  setting in words ("Numbers every 10 nt").
- Top bar: the name, **Open** and **Save** sit together, **+ Scene** is beside the scene
  navigation, and **Help** is beside the theme switch.
- The tools show their names, in neutral icons; the one in hand takes the accent color. A tool's
  how-to line leaves once the tool has been used.
- The canvas is plain; **Dot grid behind the drawing** under Customize appearance brings the dots back.
- Zoom reads **− 167% + Fit**: Fit is its own button.
- The grid puts two scenes side by side on a wide window, each with its name above it (in the
  grid export too).
- Sequence and Structure line up letter over bracket, with their labels in one column.

- Values typed or pasted belong to the drawing they were pasted on: they move with their
  nucleotides when one is inserted or deleted, come back with undo and redo, and are dropped when
  another structure is opened. The Data panel names them **Pasted values**, with their own coverage
  and range; they take the place of a data file.
- A pasted entry that is not a number is refused by position and text (`Value 3 ("oops")`), not
  drawn as missing. `NA` stays the way to write a missing value.
- Saved while **MFE** is shown, a drawing keeps the structure as given: after opening it again,
  **Target** puts that structure back.
- Export has **Include measurement legend**: the color ramp, the values at its ends and the color
  of a missing value, under the drawing, in SVG and PNG.
- A highlight on a single nucleotide shows on the canvas and in PNG.
- A `.ct` file whose strands end (a row with no next row) opens as separate strands. A `.ct` or
  `.bpseq` file whose pairs do not agree (row 1 names 9, row 9 names nothing) is refused, naming
  both rows.
- A table row that cannot be drawn says why in its grid tile and opens with its own text in the
  Sequence and Structure fields; putting it right there draws it, and the scene keeps the
  correction.
- An open menu (Export, Help) takes the keyboard: Tab moves through it, Escape closes it and hands
  the focus back, and Delete or a letter no longer edits the drawing behind it.
- Deleting a nucleotide no longer shows a stray `undefined` label while the new layout is made.

- Data read from a file stays with its scene: stepping to another scene and back, saving and
  opening again all keep the values, the missing positions and the range.
- Undo and redo still work after a visit to another scene.
- With the grid on screen, **Export** offers the grid as one SVG or PNG, each scene with its name;
  the menu says which scene the single export writes.
- **Save** is off, and says why, while the sequence and structure typed are not what is drawn.
- A data file's summary counts measured values in one way: "3 of 9 residues have values (5 rows
  supplied, 2 missing)".
- When a data file's positions fit counted from 0 and from 1, the Data panel asks which.
- A structure file that cannot be read shows one message and leaves the drawing and its data alone.
- A search with no match says so in the drawing area, with **Clear search**.
- Zoom out no longer enlarges a drawing that fits below the smallest zoom.
- **Go to** beside the zoom buttons selects a nucleotide by number and centers on it.
- The shape, font, pair and numbering choices tell screen readers which is on.

- A session holds many scenes: a table row, a record of a multi-record file, or a copy made with
  **+ Scene**. Each scene keeps its own style, coloring and layers; **Apply this look to all scenes**
  copies one look to every scene. The grid draws each scene as it was left, hand moves and painted
  colors included.
- Filter bar: narrow scenes by a sequence and structure motif and by length. Keys step through
  scenes and switch to the grid.
- **Target | MFE** switches between the given structure and the predicted fold, and can mark where
  the two differ.
- Pair symbols are drawn between the nucleotides and helices widen to make room for them. Position
  numbers sit on the outside of the structure.
- Undo takes back every change, including style, numbering and layout, one whole step at a time.
- Backbone color can be set. A hint says when the circles cover the backbone.
- A transparent export has real holes inside rings and letters instead of disks in the canvas color.
- A pseudoknot is marked on the outside of its loop, and its dashed line goes around the drawing
  instead of through nucleotides, helices and loops, in a few straight pieces that keep a gap from both. Pseudoknot pairs are colored as paired and can
  be unpaired.
- Dot-bracket text may wrap over several lines or put sequence and structure side by side. A
  bracket with no partner is refused instead of drawn unpaired.
- Data values opened or pasted for a scene are saved with the session.
- Works on a phone: menus fit the screen and pinch zooms. The view cannot be scrolled past the
  structure.
- A file that cannot be opened (a saved drawing that is not one, a structure with a bracket
  missing) leaves the scenes on screen as they were.
- While the grid is shown, keys no longer edit the scene behind it; ⌘Enter draws only from the
  structure box, and not over a layout under way.
- **Add pair** works on a pseudoknot pair. Letters deleted in the strip leave the drawing too.
- Undo and redo keep a helix or nucleotide picked with Move or Rotate selected, and redo brings
  back values that the undo of an edit took away.
- **Target** pressed while the target is shown no longer reverts edits made by hand; when the
  sequence was edited and the structure given no longer fits, the editor says so.
- Values read from a data file keep the file's name after a change of scene and in a saved file. A
  row whose values cannot be read still shows its structure in the grid.
- Drawing the same molecule again keeps its values, whether they were typed or read from a file.
- An arrow key held down to move a selection is one undo step. A drawing with edits still being
  laid out is not left for another scene until the layout is done.

### Python

- `figure` and `grid`: with no `background` the figure is transparent, rings and letters included; a
  chosen `background` also fills them. Pseudoknots are marked outside their loops, as in the editor.
- `figure` raises `ValueError` for a bracket with no partner, and accepts NumPy arrays as `data`.
- The PNG command line and `layout_guaranteed` read `+` and `&` as strand separators instead of
  drawing them as nucleotides. Bad input prints a one-line error.
- seaborn is no longer a dependency. The unused `motif` option of the PNG renderer is gone.
- `.ct` and `.bpseq` files numbered from elsewhere (11–16), or with a gap in the numbers, keep
  their pairs; a row number given twice or a partner the file does not hold is refused by number.
  A nucleotide the alphabet lacks (`P`, `m6A`, `-`) is read as `N`.
- Text with a second `>` record is refused instead of joined into one molecule; a table under
  another ending (`.txt`) reports what is wrong with the table.
- A data table whose header names fewer columns than its rows have (R's `write.table`) is refused
  with the two counts, not read one column off.
- Circle plots are no longer flagged: neighbours sit one step apart, and a ring of three is widened
  to clear its own backbone.
- `figure(helix_width=...)` must be a positive number, and `background` cannot add markup to the SVG.
- `flagged` is documented as it behaves: overlaps, a pseudoknot drawn as a line, or a fallback layout.
- `parse_structure_file` reads a file of several strands (separated by `+`, as `figure` takes them)
  and refuses a bracket with no partner.

## 0.1.0

The first version with the C++ layout engine, the SVG figures (`figure`, `grid`), the web and
desktop editor, the `rna-draw` JavaScript package and the `<rna-draw>` element.
