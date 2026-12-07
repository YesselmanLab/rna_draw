/** The words of the editor's help: the reference under the ? button and the steps of the tour. */

/** One line of the reference: what it is called, the keys that reach it, and what it does. */
type Entry = readonly [name: string, keys: readonly string[], text: string];

export const REFERENCE: readonly (readonly [group: string, entries: readonly Entry[]])[] = [
  ["Tools", [
    ["Style", ["V"], "Click a nucleotide; click again for its helix or loop, then everything. Shift-click adds one. It never moves anything. The side panel holds Drawing style, Color, Data and Customize appearance."],
    ["Move", ["M"], "Drag a helix to move it with everything beyond it; near another piece it settles one step away. Drag a loop nucleotide to move it. Arrow keys nudge the selection. The side panel holds Layout."],
    ["Rotate", ["R"], "Drag a helix to turn it about its junction."],
    ["Edit", ["E"], "Drag from one nucleotide to another to pair them. Click one, then change its letter, unpair, insert after it or delete it. Add pair stacks a new pair on the selected one; Insert takes a typed piece such as GAAA or ((((....)))). Colors and marks follow their nucleotides."],
    ["Box", [], "Shift-drag on empty canvas selects what the box covers."],
    ["Retype", [], "Type in the Sequence and Structure lines above the drawing; it follows as you type and keeps its colors."],
    ["Target, MFE", [], "MFE shows the structure the sequence is predicted to fold into (ViennaRNA's minimum free energy fold) with its free energy, and folds again whenever the sequence changes; Target puts back the structure as given. Both are in the Edit panel. One strand, under 500 nt."],
    ["Mark differences", [], "In the Edit panel, marks in amber every nucleotide that pairs differently in the target and in the predicted fold, and counts them."],
    ["Pseudoknot", [], "Drag between two unpaired nucleotides whose pair crosses others; it is written with [ ]."],
  ]],
  ["Selection bar", [
    ["Color, Highlight", [], "Fill the selected nucleotides, or wrap them in a band of color."],
    ["Pair symbol", [], "Give the selected pairs a Leontis–Westhof or other symbol; symbols show when zoomed in. Helices widen to make room; after moves by hand they are left alone, the symbol shrinks to fit, and Widen helices for symbols makes the room."],
    ["Flip, Reset", [], "Mirror a helix at a strand end, or put the selection back where the layout drew it."],
  ]],
  ["Look (Style tool)", [
    ["Color", [], "By base, pairing, element, position, strand or your own data; Plain leaves only the colors you gave."],
    ["Shape", [], "Disks, rings, letters alone, or a trace of the backbone for large molecules."],
    ["Data", [], "Open a file with a value per nucleotide (SHAPE, DMS) or paste the values, NA for a missing one. Missing values stay grey. Export can add the legend."],
    ["Customize appearance", [], "Size and show the circles, letters, backbone, pair marks and numbers."],
    ["Layout (Move or Rotate tool)", [], "Standard drawing, circle plot or arc plot; the exterior loop as a line, arc or circle; mirror, tighten or loosen; widen helices to make room for pair symbols; draw pseudoknots as helices."],
  ]],
  ["View", [
    ["Pan and zoom", [], "Drag empty canvas or scroll to pan; pinch or wheel to zoom. The view stops at the structure's edge, so the drawing is never scrolled out of sight."],
    ["Zoom", ["+", "−"], "Zoom in and out about the middle of the window. Fit shows the whole drawing again. Type a number in Go to and press Enter to select that nucleotide and center on it."],
    ["Fit", ["F"], "Fit the drawing to the window; double-click empty canvas does the same."],
    ["Zoom to selection", ["Z"], "Esc clears the selection."],
    ["Theme, Help", ["D", "?"], "D switches between the dark and light theme; ? opens this list."],
  ]],
  ["Files", [
    ["Open", [], "One button for every file: a structure (dot-bracket, FASTA, CT, BPSEQ), a saved drawing, a table of structures, or reactivities for the drawing shown. Dropping a file on the canvas does the same. “Files Open reads”, under the name at the top left, says what each must hold."],
    ["Scenes and sessions", [], "A session is every scene together, saved in one file. The name at the top left opens the session name and the name of the scene shown; both can be changed, and a table or a file of several records names its scenes itself. A CSV, TSV, JSON or Parquet table of structures opens as a scene per row; + Scene in the top bar adds a copy of the one shown and shows them side by side. The controls beside Save page through them, search them, delete the one shown, or show many at once (G); the name at the top left renames it. Each scene keeps its own style, colors and layers, and the grid shows it as it was left; rows of a table not yet edited take the look on screen. Apply this look to all scenes, under Layers, gives every scene the look of the one shown."],
    ["Step through scenes", ["←", "→", "Page Up", "Page Down", "Home", "End"], "The previous or next scene that passes the search, or the first or last; in the grid, a screenful at a time. The arrows nudge instead while a selection is being moved."],
    ["Search and Filter", ["/"], "Search finds words in names, sequences, dot-bracket and table cells. Filter opens a bar across the top that narrows by a motif: letters (N, R, Y… stand for several) and brackets found at the same nucleotides, with & between strands, so NGNRAN with (....) is a GNRA tetraloop and (.(&).) a 1×1 internal loop. It also narrows by length."],
    ["New scene, Open", ["N", "O"], "N adds a copy of the scene shown; O opens a file."],
    ["Copy", ["⌘C"], "Copies the sequence and the structure on two lines, ready to paste: of the selected nucleotides, or of the whole drawing when none is selected."],
    ["Save", ["⌘S"], "Saves the session: one .rnadoc.json file with every scene, which Open brings back exactly as it was."],
    ["Export", [], "SVG or PNG of the whole drawing in the current theme, with a transparent background if you want: rings and letters are then see-through too. With the grid shown, its scenes can be exported as one figure, each with its name."],
    ["On a web page", [], "A link can carry a drawing, and the <rna-draw> element shows one on any page; see the documentation."],
    ["Undo, Redo", ["⌘Z", "⇧⌘Z"], "Every move, color and edit steps back, and so does a change of style, numbering or layout."],
  ]],
];

/** What Open reads: the kind of file, its endings, and what it must hold. Shown beside the examples and on the empty editor. */
export const FILE_GUIDE = [
  ["Structure", ".dbn .db .txt .fa .fasta .ct .bpseq", "Dot-bracket, with an optional >name line and sequence line before it. A file with several >name records opens as a session, a scene for each."],
  ["Table", ".csv .tsv .json .jsonl .parquet", "One structure per row; each row becomes a scene. Needs a column named structure (or dot_bracket, secondary_structure, ss). Columns named sequence, name and data (or reactivity, dms, shape) are used when present; a data cell lists one value per nucleotide."],
  ["Session", ".rnadoc.json", "What Save writes: every scene with its layout, colors and names, opened again as it was left."],
  ["Reactivities", ".shape .map .csv .tsv .txt", "One value per nucleotide for the drawing already shown, which it colors. Open a structure first."],
] as const;

/** The steps of the tour; the editor carries each one out on an example as it is shown. */
export const TOUR = [
  { key: "open", title: "Open a structure", text: "Paste dot-bracket, open a file, or drop one on the canvas. This is tRNA-Phe. Every drawing is checked for nucleotides that touch; tick Overlap warnings under Customize appearance to have them marked." },
  { key: "select", title: "Select and style", text: "With the Style tool, click a nucleotide, then click again to widen to its helix, then to everything. Here one helix is selected, and the bar beside it shows what can be done with it." },
  { key: "color", title: "Color and highlight", text: "Color fills the selected nucleotides; Highlight wraps them in a band. Both stay with their nucleotides through every later change." },
  { key: "move", title: "Move and rotate", text: "With the Rotate tool, drag a helix to turn it about its junction, as was just done here; the Move tool drags it. Reset puts it back, and every step can be undone." },
  { key: "edit", title: "Edit the molecule", text: "With the Edit tool, drag between two nucleotides to pair them, or click one to change its letter, unpair, add a pair to its helix, insert a nucleotide or a typed hairpin, or delete. Typing in the Sequence and Structure lines does the same." },
  { key: "data", title: "Color by data", text: "Open a file of reactivities or paste one value per nucleotide. These are made-up values; a missing value stays grey, never zero. The other choices color by base, pairing, element, position or strand." },
  { key: "layers", title: "Shapes and layers", text: "Draw disks, rings, letters or a trace. Under Customize appearance, size the circles, letters, backbone and pair marks, and choose which nucleotides are numbered." },
  { key: "pseudoknot", title: "Pseudoknots", text: "Pairs written with [ ] are drawn as a line beside each strand, on the outside of a loop, joined by a dashed line that goes around the drawing and keeps clear of the nucleotides. Under Layout, Pseudoknots → “As helices” moves the strands together instead." },
  { key: "layout", title: "Other drawings", text: "The same structure as an arc plot; a circle plot is the third choice. Layout also sets the exterior loop and orientation, mirrors the drawing, and spreads or tightens it." },
  { key: "table", title: "Many structures", text: "A CSV, TSV, JSON or Parquet file of structures opens as a scene per row: page through them, search names, sequences and structures, or show many at once. Click one to edit it." },
  { key: "export", title: "Save and export", text: "Save keeps the drawing as a file that opens again exactly as it was. Export writes an SVG or PNG in the current theme; the sun or moon at the top right switches it." },
  { key: "python", title: "From Python", text: "The same drawings come from the rna_draw package: figure() and grid() make figures in scripts and notebooks, and editor() opens this editor in a notebook cell." },
] as const;
