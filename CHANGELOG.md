# Changelog

What each version changed for the people who use rna_draw. Add a line under **Unreleased** with any
change a user would notice.

## Unreleased

### Editor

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

### Python

- `figure` and `grid`: with no `background` the figure is transparent, rings and letters included; a
  chosen `background` also fills them. Pseudoknots are marked outside their loops, as in the editor.
- `figure` raises `ValueError` for a bracket with no partner, and accepts NumPy arrays as `data`.
- The PNG command line and `layout_guaranteed` read `+` and `&` as strand separators instead of
  drawing them as nucleotides. Bad input prints a one-line error.
- seaborn is no longer a dependency. The unused `motif` option of the PNG renderer is gone.

## 0.1.0

The first version with the C++ layout engine, the SVG figures (`figure`, `grid`), the web and
desktop editor, the `rna-draw` JavaScript package and the `<rna-draw>` element.
