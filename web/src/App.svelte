<script lang="ts">
  import { onMount, tick, untrack } from "svelte";
  import { createEngine, EXTERIORS, ORIENTATIONS, type ColumnSpec, type Diagram, type Engine, type Exterior, type LayoutResult, type Made, type Orientation } from "./engine/core";
  import createRnaLayout from "./engine/wasm/rna_layout.mjs";
  import type { LayoutReply, LayoutRequest } from "./engine/worker";
  import LayoutWorker from "./engine/worker?worker";
  import type { FoldReply, FoldRequest } from "./engine/fold/worker";
  import FoldWorker from "./engine/fold/worker?worker";
  import examples from "./examples.json";
  import { FILE_GUIDE, REFERENCE, TOUR } from "./help";
  import Gallery from "./Gallery.svelte";
  import { filterTest, matches, NO_FILTER, partners, readFrame, readTable, sharedEnds, tableEntries, trimmed, type Entry } from "./io/table";
  import { parseValues, writeValues } from "./io/parse";
  import { SCHEMA, openDocument, toDocument } from "./model/document";
  import { exportDrawing, exportFrame, gridSvg, paintExport, toSvg } from "./render/svg";
  import { DEFAULT_VIEW, type View as DisplaySettings } from "./model/annotations";
  import { EditorModel, type Result, type ScopeKey } from "./model/model";
  import { PAIR_SYMBOLS } from "./model/pairs";
  import { addPair, insertAfter, pairUp, readPiece, remove, retyped, unpair, withStrands, written, writtenPart, type Molecule, type Reshaped } from "./model/structure";
  import { COLOR_MODES, colorize, legible, withFills, type ColorMode } from "./render/color";
  import { STYLES, fitView, hitTest, inkExtent, paint, symbolSpan, themeOf, toDrawing, toEngine, type Style, type View } from "./render/paint";

  const ZOOM_MIN = 0.05;
  const ZOOM_MAX = 50;
  /**
   * The canvas tools. Select only ever selects (click again to widen), so
   * styling a drawing can never move it; Move drags what the pointer is on;
   * Edit changes the molecule itself.
   */
  const TOOLS = {
    select: { icon: "M3.5 2.5l9 4.6-3.9 1.2-1.3 3.9z", tip: "select nucleotides to color, highlight and mark; set how the drawing looks", name: "Style", key: "V", hint: "Click a nucleotide; click again to widen, then color, highlight or mark it. Shift-click adds, Shift-drag boxes." },
    move: { icon: "M8 1.5v13M1.5 8h13M8 1.5L6 3.5M8 1.5l2 2M8 14.5l-2-2M8 14.5l2-2M1.5 8l2-2M1.5 8l2 2M14.5 8l-2-2M14.5 8l-2 2", tip: "drag a helix next to another piece", name: "Move", key: "M", hint: "Drag a helix to move it, with everything beyond it; near another piece it settles one step away. Arrows nudge." },
    rotate: { icon: "M13 8a5 5 0 11-1.6-3.7M13 2.5v3h-3", tip: "drag a helix to turn it about its junction", name: "Rotate", key: "R", hint: "Drag a helix to turn it about its junction. Arrows nudge." },
    edit: { icon: "M2.5 13.5l.6-3L10.6 3a1.4 1.4 0 012 0l.4.4a1.4 1.4 0 010 2L5.5 12.9zM9.5 4.1l2.4 2.4", tip: "drag between two nucleotides to pair them; change letters, unpair, insert, delete", name: "Edit", key: "E", hint: "Drag from one nucleotide to another to pair them. Click one to change its letter, unpair, insert or delete." },
  } as const;
  type Tool = keyof typeof TOOLS;
  /** What the Edit tool does and how, shown in the side panel while it is in hand. */
  const EDITS = [
    ["Pair", "Drag from one nucleotide to another. A pair that crosses others becomes a pseudoknot, written [ ]."],
    ["Change a letter", "Click a nucleotide, then press A, C, G or U."],
    ["Unpair, add a pair", "Click a paired nucleotide and use the bar beside it."],
    ["Insert", "Click a nucleotide, type a piece such as GAAA or ((((....)))) in the bar, then Insert."],
    ["Delete", "Click a nucleotide, or box several, then press Delete."],
    ["Retype", "Type in the Sequence and Structure lines above; the drawing follows."],
    ["Target, MFE", "Above: MFE shows the predicted fold of the sequence; Target puts the given structure back."],
    ["Several strands", "Type them in the Structure line with + between them."],
  ];
  const BASES = ["A", "C", "G", "U"];
  /** Where the choice to show overlap warnings is kept between visits. */
  const WARNINGS_KEY = "rna_draw.show_overlap_warnings";
  /** The theme the user chose, which the documentation pages follow: "dark" or "light". */
  const THEME_KEY = "rna_draw.theme";
  const DOTS_KEY = "rna_draw.dot_grid";
  const USED_KEY = "rna_draw.tools_used";
  /** Pointer travel, in pixels, before a press becomes a drag. */
  const DRAG_START = 3;
  const COLOR_NAMES: Record<ColorMode, string> = {
    base: "Base", paired: "Pairing", element: "Element", position: "Position", strand: "Strand", data: "Data", plain: "Plain",
  };
  const COLOR_TIPS: Record<ColorMode, string> = {
    base: "Color each nucleotide by its letter: A, C, G or U",
    paired: "Color paired and unpaired nucleotides differently",
    element: "Color by structural element: helix, hairpin, internal loop, multiloop, exterior",
    position: "Color along the sequence, from the 5′ end to the 3′ end",
    strand: "Give each strand its own color",
    data: "Color by a value per nucleotide, such as SHAPE or DMS reactivity",
    plain: "One neutral color; only the colors you gave stand out",
  };
  const STYLE_NAMES: Record<Style, string> = { disks: "Disks", rings: "Rings", letters: "Letters", trace: "Trace" };
  const STYLE_TIPS: Record<Style, string> = {
    disks: "A filled circle per nucleotide, with its letter when there is room",
    rings: "An outlined circle per nucleotide",
    letters: "Letters alone, with pair marks between them",
    trace: "The backbone as one line, for large molecules",
  };
  const ENGINE_NAMES: Record<string, string> = {
    production: "standard layout",
    constructive: "constructive layout",
    pseudoknot: "pseudoknot layout",
    fallback: "circle fallback",
    circle_plot: "circle plot",
    arc_plot: "arc plot",
    empty: "empty",
  };

  let tool = $state<Tool>("select");
  /** The one open popover, if any: the structure sheet, the export menu or the gesture help. */
  let popover = $state<"structure" | "export" | "help" | null>(null);
  /** Which swatch row the selection bar shows. */
  let swatchRow = $state<"Color" | "Highlight" | null>(null);
  let text = $state("");
  let exterior = $state<Exterior>("auto");
  let diagram = $state<Diagram>("standard");
  let orientation = $state<Orientation>("auto");
  let dockPseudoknots = $state(false);
  let helixWidth = $state(1);
  let dark = $state(true);

  /** Switch between light and dark, and remember the choice. */
  function switchTheme() {
    dark = !dark;
    localStorage.setItem(THEME_KEY, dark ? "dark" : "light");
  }
  /** Shown as a figure on someone else's page (`view=figure` in the link): the drawing, pan and zoom, nothing to edit with. */
  let viewer = $state(false);
  let colorMode = $state<ColorMode>("base");
  let style = $state<Style>("disks");
  let valuesText = $state("");

  let name = $state("");
  let result = $state.raw<LayoutResult | null>(null);
  /** The editable drawing; null for the circle and arc plots, which are diagrams, not layouts. */
  let model = $state.raw<EditorModel | null>(null);
  /** The model of the current structure, kept while a circle or arc plot is shown so its annotations survive. */
  let edited: EditorModel | null = null;
  /** Bumped after every change to `model`, whose arrays change in place. */
  let revision = $state(0);
  let box = $state<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  let view = $state.raw<View>({ scale: 1, ox: 0, oy: 0 });
  let busy = $state(false);
  let error = $state("");
  // Timings for the speed benchmark (bench/speed.mjs), not shown.
  let layoutSeconds = 0;
  let drawMs = 0;
  let lod = $state(2);
  let hover = $state(-1);
  let dragOver = $state(false);
  let structure = $state("");
  let pan = $state<{ x: number; y: number } | null>(null);
  /** Where each pointer on the canvas is: two of them pinch. */
  const fingers = new Map<number, [number, number]>();
  /** True while a drag is moving nucleotides: the selection bar steps aside. */
  let dragging = $state(false);
  /** The line of a pairing drag in the Edit tool, in canvas pixels. */
  let link = $state<{ x0: number; y0: number; x1: number; y1: number } | null>(null);
  /** On a small screen the panel under the drawing folds away, and the drawing takes its room. */
  let panelShut = $state(false);
  /** Off until asked for: no halos, no warning card, no verdict. */
  let overlapWarnings = $state(localStorage.getItem(WARNINGS_KEY) === "on");
  $effect(() => localStorage.setItem(WARNINGS_KEY, overlapWarnings ? "on" : "off"));
  /** The dot grid behind the drawing: off unless asked for, since the drawing carries the information. */
  let dotGrid = $state(localStorage.getItem(DOTS_KEY) === "on");
  $effect(() => localStorage.setItem(DOTS_KEY, dotGrid ? "on" : "off"));
  /** The tools already used on a drawing: each one's how-to line shows until then, and its tooltip keeps it. */
  let used = $state<string[]>((localStorage.getItem(USED_KEY) ?? "").split(",").filter(Boolean));
  $effect(() => localStorage.setItem(USED_KEY, used.join(",")));
  /** Where each nucleotide goes in the edited molecule now being laid out; null when the layout is of the same molecule. */
  let carry: Int32Array | null = null;
  /** A press on the canvas, until release: what it grabbed, and whether it has already acted (so release is not a click). */
  let press: {
    x: number; y: number; hit: number; grab: "rotate" | "move" | "residue" | "pair" | "box" | "pan" | null; acted: boolean; dragging: boolean; angle: number;
    /** For a move: the drawing when the press began, which the whole drag is measured from. */
    from: [Float64Array, Float64Array] | null;
  } | null = null;

  let canvas: HTMLCanvasElement;
  let stage: HTMLDivElement;
  let fileInput = $state<HTMLInputElement>();
  let width = 0;
  let height = 0;
  let requestId = 0;
  let sequence = $state<string>();
  /** Last nucleotide of every strand but the final one. */
  let strandEnds = $state.raw<readonly number[]>([]);
  let frame = 0;
  // True until the user pans or zooms: the drawing then stays fitted through resizes.
  let fitted = true;

  // Layout runs in the worker; this second engine re-checks every edit on the spot.
  const checker = createRnaLayout().then(createEngine);
  /** The same engine once it has loaded, for what is computed as the user types. */
  let reader = $state.raw<Engine>();
  checker.then((engine) => (reader = engine));
  const worker = new LayoutWorker();
  worker.onmessage = async (event: MessageEvent<LayoutReply>) => {
    const reply = event.data;
    const engine = await checker;
    if (reply.id !== requestId) return; // a newer request superseded this one
    busy = false;
    const map = carry;
    carry = null;
    const rowView = nextView;
    nextView = null;
    if (!reply.ok) {
      error = reply.error;
      if (map) sync(); // the edit could not be drawn: the molecule on screen stands
      return;
    }
    error = "";
    layoutSeconds = reply.seconds;
    if (reply.result.diagram !== "standard") model = null;
    else if (edited && (map || edited.structure === structure)) {
      // The same molecule laid out again, or an edit of it: its colors, symbols and settings stay, and undo steps back.
      model = edited;
      // A layout that changes nothing (back from a circle plot, say) is no step to take back.
      const { x, y, made } = reply.result;
      const changes = !!map || JSON.stringify(made) !== JSON.stringify(edited.layout.made) || edited.x.some((at, i) => at !== x[i]) || edited.y.some((at, i) => at !== y[i]);
      if (!joinsUndo && changes) edited.pushUndo();
      joinsUndo = false;
      if (map) {
        edited.restructure(structure, reply.result, map);
        showValues(); // the values moved with their nucleotides
      } else edited.keepingSelection(() => edited!.adopt(reply.result));
    } else {
      // Another molecule: the layers on screen stay, so every scene and table row is drawn alike.
      const view = rowView ?? model?.annotations.view;
      model = edited = new EditorModel(engine, structure, reply.result);
      if (view) model.annotations.view = { ...view };
      adoptValues();
      if (nextData?.values.length === structure.length) model.reactivity ??= nextData;
      nextData = null;
    }
    result = reply.result;
    edit((m) => {
      if (sequence) m.annotations.setSequence(sequence, structure.length);
      else m.annotations.sequence = null; // letters taken away in the strip are gone from the drawing too
      m.annotations.strandEnds = strandEnds;
    });
    fit();
  };

  /** Run an edit of the drawing and redraw. */
  function edit<T>(change: (model: EditorModel) => T): T | undefined {
    if (!model) return undefined;
    model.look = { style, colorMode, numberEvery };
    const outcome = change(model);
    // The automatic pair symbol depends on whether letters are drawn.
    model.annotations.view.render_style = style === "letters" ? "letters" : "spheres";
    revision++;
    return outcome;
  }

  /** An edit that undo steps back over as one. */
  function commit(change: (model: EditorModel) => Result | void) {
    edit((m) => {
      m.pushUndo();
      change(m);
    });
  }

  /** Change how the drawing is drawn (style, coloring, numbering), as an undo step where there is a model to step back. */
  function setLook(change: () => void) {
    const before = { style, colorMode, numberEvery };
    change();
    if (!model || (before.style === style && before.colorMode === colorMode && before.numberEvery === numberEvery)) return;
    model.look = before;
    model.pushUndo(true);
    edit(() => {});
  }

  /** Read the molecule back from the model: after undo or redo it may be an earlier one. */
  function sync() {
    if (!model) return;
    structure = model.structure;
    sequence = model.annotations.sequence?.trim() || undefined;
    strandEnds = model.annotations.strandEnds;
    result = model.layout;
    if (!busy && result.made) ({ exterior, orientation, dockPseudoknots, helixWidth } = result.made); // undo steps back to what a layout was made with
    text = written({ structure, sequence, strandEnds });
  }

  /** Whether the layout being made belongs to the edit before it: the two are one undo step. */
  let joinsUndo = false;
  /**
   * Edit the molecule and lay it out again; a refused edit says why and changes nothing.
   * A `joined` edit adds no undo step of its own.
   */
  function reshape(change: (molecule: Molecule) => Reshaped, joined = false) {
    if (!model || !reader || busy) return;
    try {
      const next = change({ structure, sequence, strandEnds, pairMap: reader.pairMap(structure) });
      if (next.structure === structure) return;
      carry = next.map;
      ({ structure, sequence, strandEnds } = next);
      text = written(next);
      relayout(joined);
    } catch (err) {
      error = err instanceof Error ? err.message : String(err);
    }
  }

  /** The strip's two fields as typed; the drawing follows once they read as a molecule. */
  let typedSequence = $state(""), typedStructure = $state("");
  /** Why what the strip holds is not drawn. */
  let typedNote = $state("");
  /** How a refusal to save starts while the strip holds what is not drawn. */
  const DRAFT_REFUSED = "Not saved: the sequence and structure typed are not drawn";
  let sequenceField = $state<HTMLInputElement>(), structureField = $state<HTMLInputElement>();
  /** How long typing rests before the drawing follows, in ms. */
  const RETYPE_DELAY = 350;
  let retypeTimer: ReturnType<typeof setTimeout> | undefined;
  $effect(() => {
    [typedSequence, typedStructure, typedNote] = [sequence ? withStrands(sequence, strandEnds) : "", withStrands(structure, strandEnds), ""];
  });

  /** Draw what the strip holds: new letters go straight onto the drawing, a new structure is laid out with its colors and marks kept. */
  function retype() {
    clearTimeout(retypeTimer);
    const typedText = [typedSequence, typedStructure].map((line) => line.trim()).filter(Boolean).join("\n");
    if (!reader || !typedText) return;
    if (busy) return void (retypeTimer = setTimeout(retype, RETYPE_DELAY));
    let input: ReturnType<Engine["parseStructure"]>;
    try {
      input = reader.parseStructure(typedText);
    } catch (err) {
      typedNote = err instanceof Error ? err.message : String(err);
      return;
    }
    typedNote = "";
    if (error.startsWith(DRAFT_REFUSED)) error = "";
    // A table row put right in the strip is a drawing of its own from then on, kept with its scene.
    if (!model) void load(typedText, name).then((ok) => ok && scenes[sceneAt].entry && changeScene(sceneAt, { entry: undefined }));
    else if (input.structure !== structure) reshape((molecule) => retyped(molecule, input));
    else if (input.sequence !== sequence || String(input.strandEnds) !== String(strandEnds)) {
      commit((m) => {
        m.annotations.sequence = input.sequence ?? null;
        m.annotations.strandEnds = input.strandEnds;
      });
      sync();
    }
  }

  /** The fold last predicted for a sequence: its structure and free energy in kcal/mol. */
  let folded = $state<{ sequence: string; structure: string; energy: number } | null>(null);
  let folding = $state(false);
  /** Whether the drawing shows the predicted fold, following the sequence, in place of the structure as given. */
  let showsMfe = $state(false);
  /** The structure as given, kept while the predicted fold is shown in its place. */
  let target = $state<string | null>(null);
  /** Whether nucleotides that pair differently in the target and in the predicted fold are marked. */
  let marksDifferences = $state(false);
  /** Whether the next fold shown is an undo step of its own: the switch to MFE is, a fold that follows the sequence is not. */
  let ownStep = false;
  /** Folding is offered below this many nucleotides (Joe, 2026-12-03). */
  const FOLD_LIMIT = 500;
  let folder: Worker | undefined;
  let foldId = 0;
  /** The one strand that can be folded: the drawing's, or the one typed before anything is drawn. */
  const foldable = $derived.by(() => {
    const strand = model ? (strandEnds.length ? "" : (sequence ?? "")) : /^[A-Za-z]+$/.test(typedSequence.trim()) ? typedSequence.trim() : "";
    return strand.length < FOLD_LIMIT ? strand : "";
  });

  /** Predict the structure of the sequence (ViennaRNA's minimum free energy fold) and draw it. */
  function fold() {
    if (foldable) predict(foldable, showFold);
  }

  /** Ask for the fold of `strand` and hand it to `then`, unless another fold is asked for first. */
  function predict(strand: string, then: (reply: FoldReply) => void) {
    folder ??= new FoldWorker();
    folding = true;
    const request: FoldRequest = { id: ++foldId, sequence: strand };
    folder.onmessage = ({ data }: MessageEvent<FoldReply>) => data.id === request.id && data.id === foldId && then(data);
    folder.postMessage(request);
  }

  /** The one strand of a text that holds a sequence and no structure, with its `>name` if it has one. */
  function sequenceAlone(content: string) {
    const [, label, letters] = content.trim().match(/^(?:>(.*)\n)?([A-Za-z\s]+)$/) ?? [];
    return letters ? { name: label?.trim() || undefined, sequence: letters.replace(/\s/g, "") } : null;
  }

  /** Draw a sequence that came without a structure as its predicted fold. */
  async function drawFolded(alone: { name?: string; sequence: string }, label: string, values?: string) {
    if (alone.sequence.length >= FOLD_LIMIT) return void (error = `A sequence without a structure is folded to draw it, which is offered under ${FOLD_LIMIT} nt: add a structure line.`), false;
    const reply = await new Promise<FoldReply>((resolve) => predict(alone.sequence, resolve));
    folding = false;
    if ("error" in reply) return void (error = reply.error), false;
    folded = reply;
    const drawn = await load(`${alone.name ? `>${alone.name}\n` : ""}${reply.sequence}\n${reply.structure}`, label, values);
    showsMfe = drawn;
    return drawn;
  }

  /** Draw a finished fold, unless the sequence has changed since it was asked for. */
  function showFold(reply: FoldReply) {
    if (busy) return void setTimeout(() => reply.id === foldId && showFold(reply), RETYPE_DELAY);
    folding = false;
    if (reply.sequence !== foldable) return;
    if ("error" in reply) return void ([error, showsMfe] = [reply.error, false]); // nothing was folded: the structure given stays
    folded = reply;
    if (!showsMfe) return; // folded only to mark the differences
    if (!model) load(`${reply.sequence}\n${reply.structure}`, "");
    // Folding again after a changed sequence is part of that change: one undo takes back both.
    else reshape((molecule) => retyped(molecule, { structure: reply.structure, sequence, strandEnds }), !ownStep);
    ownStep = false;
  }

  /** Show the predicted fold in place of the structure as given. */
  function showMfe() {
    if (!foldable || showsMfe) return;
    target = model ? structure : null;
    showsMfe = ownStep = true;
    if (folded?.sequence === foldable) showFold({ id: foldId, ...folded }); // already predicted; else the effect below folds
  }

  /** Put back the structure as given, if it still fits the sequence. */
  function showTarget() {
    if (!showsMfe || busy) return; // already shown: edits made to it by hand stand
    showsMfe = false;
    const given = target;
    target = null;
    if (given?.length === structure.length) reshape((molecule) => retyped(molecule, { structure: given, sequence, strandEnds }));
    else if (given) error = "The structure given no longer fits the sequence, which was edited since: the predicted fold stays as the structure.";
  }

  $effect(() => {
    if ((showsMfe || marksDifferences) && foldable && foldable !== folded?.sequence) untrack(fold);
    // An undo or an edit of the pairing leaves a structure that is no longer the fold.
    else if (showsMfe && !folding && (!foldable || folded?.structure !== structure)) showsMfe = false;
  });

  /** Nucleotides whose partner in the target is not their partner in the predicted fold. */
  const differing = $derived.by(() => {
    const other = showsMfe ? target : folded?.structure;
    if (!marksDifferences || tool !== "edit" || !model || folded?.sequence !== sequence || other?.length !== structure.length) return [];
    const shown = partners(structure), compared = partners(other);
    return [...shown.keys()].filter((i) => shown[i] !== compared[i]);
  });

  function retypeSoon() {
    clearTimeout(retypeTimer);
    retypeTimer = setTimeout(retype, RETYPE_DELAY);
  }

  /** Give every selected nucleotide the letter `base`; a molecule without a sequence gets one of unknowns. */
  function setBase(base: string) {
    commit((m) => {
      const letters = [...(m.annotations.sequence ?? "N".repeat(m.structure.length))];
      for (const i of m.selected) letters[i] = base;
      m.annotations.sequence = letters.join("");
    });
    sync();
  }

  /** Draw the structure in the text box. An unnamed, different structure does not keep the last one's name. */
  async function draw(label = "", values?: string): Promise<boolean> {
    const alone = sequenceAlone(text);
    if (alone) return drawFolded(alone, label, values);
    let input;
    try {
      const engine = await checker;
      input = engine.parseStructure(text);
      engine.pairMap(input.structure); // unmatched brackets are refused here, before anything on screen changes
    } catch (err) {
      error = err instanceof Error ? err.message : String(err);
      // A table row that cannot be read shows nothing of the row before it: its own text stands in the strip, to be put right.
      if (label && scenes[sceneAt].entry && !scenes[sceneAt].kept) {
        const row = scenes[sceneAt].entry!;
        [model, edited, result, name, structure, sequence, strandEnds] = [null, null, null, label, "", undefined, []];
        await tick();
        [typedSequence, typedStructure] = [row.sequence ?? "", row.structure];
      }
      return false;
    }
    name = input.name ?? (label || (input.structure === structure ? name : ""));
    // Measurements belong to the molecule they were made on: another one starts without them.
    const another = values !== undefined || input.structure.length !== structure.length || input.sequence !== sequence;
    if (another) [valuesText, valuesError, dataFile] = [values ?? "", "", {}];
    // The same molecule drawn again keeps its values, read from a file or typed alike.
    nextData = another ? null : (edited?.reactivity ?? null);
    ({ sequence, structure, strandEnds } = input);
    edited = null; // Draw starts a fresh drawing
    showsMfe = false;
    target = null;
    popover = null;
    opened = {};
    loadNote = "";
    relayout();
    return true;
  }

  /** What the text box reads as, shown as it is typed. */
  const typed = $derived.by(() => {
    if (!text.trim() || !reader) return null;
    const alone = sequenceAlone(text);
    if (alone) return { ok: alone.sequence.length < FOLD_LIMIT, note: `${alone.sequence.length.toLocaleString()} nt · no structure: ${alone.sequence.length < FOLD_LIMIT ? "drawn as its predicted fold" : `folded only under ${FOLD_LIMIT} nt`}` };
    try {
      const input = reader.parseStructure(text);
      const strands = input.strandEnds.length ? ` · ${input.strandEnds.length + 1} strands` : "";
      return { ok: true, note: `${input.structure.length.toLocaleString()} nt${strands}${input.sequence ? " · with sequence" : " · no sequence"}` };
    } catch (err) {
      return { ok: false, note: err instanceof Error ? err.message : String(err) };
    }
  });

  /** Lay the molecule out with the choices on screen; a `joined` layout adds no undo step of its own. */
  function relayout(joined = false) {
    joinsUndo = joined;
    if (!structure) return;
    busy = true;
    error = "";
    const request: LayoutRequest = { id: ++requestId, structure, options: { exterior, diagram, orientation, dockPseudoknots, helixWidth, strandEnds } };
    worker.postMessage(request);
  }

  /** Draw `content`; `values` are the ones it comes with, none for a file's structure. */
  function load(content: string, label: string, values?: string) {
    text = content;
    return draw(label, values);
  }

  function loadExample(example: Entry, values?: string) {
    const lines = [`>${example.label}`];
    if (example.sequence) lines.push(example.sequence);
    lines.push(example.structure);
    return load(lines.join("\n"), example.label, values);
  }

  /**
   * The drawings of one file, shown one at a time or many in a grid. A row of an opened table is a scene too:
   * drawn from its `entry`, with the look on screen, until it is edited; then it is kept like any other, with its own look.
   */
  type Scene = { kept: Kept | null; entry?: Entry };
  let scenes = $state.raw<Scene[]>([{ kept: null }]);
  let sceneAt = $state(0);
  const rowScenes = (rows: Entry[]): Scene[] => rows.map((entry) => ({ kept: null, entry }));
  /** The session: every scene on screen, saved together in one file and named after the file it came from. */
  let session = $state("");
  let sceneQuery = $state("");
  /** What the Filter menu narrows the scenes by, on top of the words searched for. */
  let filter = $state({ ...NO_FILTER });
  /** Whether the filter's fields are shown, in a bar under the top one. */
  let filterOpen = $state(false);
  const filtering = $derived(filterTest(filter));
  const filtered = $derived(Object.values(filter).some((field) => field !== "" && field != null));
  /** Motifs the Filter menu fills in: sequence and structure, matched at the same nucleotides. */
  const MOTIFS = [
    ["GNRA tetraloop", "NGNRAN", "(....)"],
    ["UNCG tetraloop", "NUNCGN", "(....)"],
    ["Any tetraloop", "", "(....)"],
    ["1×1 internal loop", "", "(.(&).)"],
    ["Bulge of one", "", "(.(&))"],
    ["11-nt receptor, by sequence", "UAUGG&CCUAAG", ""],
  ] as const;
  let searchField = $state<HTMLInputElement>();
  /** Whether each table row is drawn without the ends every sequence in the table shares. */
  let trimsShared = $state(false);
  const shared = $derived(sharedEnds(scenes.flatMap(({ entry }) => entry ?? [])));
  /** A scene's name: its drawing's, which for a table row starts as the row's. */
  function nameOf(at: number): string {
    const { kept, entry } = scenes[at];
    return at === sceneAt && (kept || !entry) ? name : (kept?.name ?? entry?.label ?? "");
  }
  /** A scene as the search and the grid read it: its row, or once it is kept the molecule it holds. */
  function entryOf(at: number): Entry {
    const { kept, entry } = scenes[at], label = nameOf(at) || "untitled";
    const molecule = (kept?.document?.source as { structure?: { ss: string; seq?: string; strand_ends?: number[] } } | undefined)?.structure;
    if (!molecule) return entry ? (trimsShared ? trimmed(entry, shared.head, shared.tail) : entry) : { label, structure };
    const values = kept!.look?.valuesText.trim();
    const ends = molecule.strand_ends ?? [];
    return { label, structure: withStrands(molecule.ss, ends), sequence: molecule.seq ? withStrands(molecule.seq, ends) : undefined, values: values ? values.split(/[\s,;]+/) : undefined, detail: entry?.detail ?? kept!.detail };
  }
  /** The look a scene is drawn with in the grid: a kept scene's own, a table row's from `rowLook`; the scene shown takes the look on screen. */
  function lookOf(at: number) {
    const { kept } = scenes[at];
    const view = ((kept?.document?.source as { style_preset?: { view?: Partial<typeof DEFAULT_VIEW> } } | undefined)?.style_preset)?.view;
    const own = kept ? kept.look : rowLook?.look;
    if (!own) return undefined;
    const { colorMode, style, numberEvery, exterior, orientation, dockPseudoknots, helixWidth } = own;
    const options = { exterior, orientation, dockPseudoknots, helixWidth, diagram: kept?.look?.diagram ?? "standard" };
    return { colorMode, style, numberEvery, options, settings: kept ? { ...DEFAULT_VIEW, ...view } : rowLook!.view };
  }
  /** The scenes that hold what is searched for; all of them when nothing is. */
  const found = $derived(scenes.flatMap((_, at) => {
    const entry = entryOf(at);
    return matches(entry, sceneQuery) && (typeof filtering === "string" || filtering(entry)) ? [at] : [];
  }));
  /** Show a scene that passes the search, after the search changed. */
  const searched = () => void (found.includes(sceneAt) || page(0));

  /** Open `rows` as a session, a scene each; rows that carry values are colored by them. */
  function openRows(rows: Entry[], label: string) {
    [scenes, sceneAt, session, sceneQuery, filter] = [rowScenes(rows), 0, label, "", { ...NO_FILTER }];
    if (rows[0].values) colorMode = "data";
    rowLook = { look: lookNow(), view: { ...(model ?? edited)?.annotations.view ?? DEFAULT_VIEW } };
    openScene();
  }

  /** The records of a structure file that holds several: a `>name` line, then dot-bracket with or without a sequence line before it. */
  function records(content: string): Entry[] | null {
    const parts = content.split(/^>/m).slice(1).map((part) => part.split("\n").map((line) => line.trim()).filter(Boolean));
    if (parts.length < 2) return null;
    // Long records are wrapped over several lines: those with a bracket or dot are structure, the rest sequence.
    const entries = parts.map(([label, ...lines]) => {
      const marked = (line: string) => /[().]/.test(line);
      return { label, structure: lines.filter(marked).join(""), sequence: lines.filter((line) => !marked(line)).join("") || undefined };
    });
    return entries.every((entry) => entry.structure) ? entries : null;
  }

  /** Made-up reactivities for a structure: high where unpaired, low where paired. */
  const demoValues = (paired: boolean[]) =>
    paired.map((pair, i) => (((pair ? 0.08 : 0.55) + 0.4 * Math.abs((Math.sin(i * 12.9898) * 43758.5453) % 1)) * (pair ? 0.5 : 1)).toFixed(2));
  /** Example sessions: several scenes in one file. */
  const SESSIONS: { label: string; detail: string; rows: Entry[] }[] = [
    { label: "Five RNAs", detail: `${examples.length} scenes`, rows: examples },
    {
      label: "Hairpin series, made-up reactivities",
      detail: "6 scenes",
      rows: [4, 5, 6, 7, 8, 9].map((pairs) => {
        const structure = `..${"(".repeat(pairs)}....${")".repeat(pairs)}..`;
        return { label: `${pairs} pairs`, structure, sequence: `AA${"G".repeat(pairs)}GAAA${"C".repeat(pairs)}AA`, values: demoValues([...structure].map((symbol) => symbol !== ".")) };
      }),
    },
  ];

  /** Draw the scene shown: as it was kept, or from its table row. */
  function openScene() {
    const scene = scenes[sceneAt];
    if (scene.kept) return void restore(scene.kept).catch((err) => (error = err instanceof Error ? err.message : String(err)));
    if (!scene.entry) return;
    const row = entryOf(sceneAt);
    if (rowLook) {
      wear(rowLook.look);
      nextView = rowLook.view;
    }
    diagram = "standard";
    loadExample(row, row.values?.join(" ") ?? "");
  }

  /** How many drawings the grid shows at once; 0 shows the one in the editor. */
  let gridSize = $state(0);
  const GRID_SIZES = [6, 12, 24, 48];
  const gridShown = $derived(gridSize > 0 && scenes.length > 1);
  /** Between the one drawing being edited and many side by side. */
  function toggleGrid() {
    keepScene();
    gridSize = gridSize ? 0 : GRID_SIZES[1];
  }
  /** Where the scene shown sits among the matches, and the matches on screen with it. */
  const scenePage = $derived.by(() => {
    const here = found.indexOf(sceneAt), size = gridShown ? gridSize : 1;
    const start = here < 0 ? 0 : here - (here % size);
    return { here, size, start, end: Math.min(start + size, found.length) };
  });

  /** Step through the matching scenes, a screenful at a time; from one that does not match, to the first that does. */
  function page(step: number) {
    const next = found[scenePage.here < 0 ? 0 : scenePage.start + step * scenePage.size];
    if (next !== undefined) showScene(next);
  }

  /** The document the drawing was opened from, so a save keeps what the editor does not own. */
  let opened: Record<string, unknown> = {};
  /** What a loaded document's re-check found, shown until the next drawing. */
  let loadNote = $state("");

  /** File endings that only ever hold a value per nucleotide. */
  const DATA_KINDS = ["shape", "map", "react", "rdat", "dat", "tab"];
  /** The structures of a delimited table, or "data" when it has no structure column and a drawing is open to take its values. */
  function structureRows(content: string): Entry[] | "data" {
    try {
      return readTable(content);
    } catch (err) {
      if (edited) return "data";
      throw err;
    }
  }

  /** Open any file the editor reads: a structure, a table of structures, a saved drawing, or data for the drawing on screen. */
  async function openFile(file: File | undefined) {
    if (!file) return;
    const label = file.name.replace(/(\.rnadoc)?\.[^.]+$/, "");
    const kind = file.name.toLowerCase().match(/\.([^.]+)$/)?.[1] ?? "";
    try {
      // A table of structures: delimited text, a data frame saved as JSON or JSON Lines, or Parquet. JSON with a schema is a saved drawing.
      if (DATA_KINDS.includes(kind)) return await openData(file);
      const content = kind === "parquet" ? "" : await file.text();
      const parsed = kind === "json" ? JSON.parse(content) : null;
      const rows =
        kind === "csv" || kind === "tsv" ? structureRows(content)
        : kind === "jsonl" ? readFrame(content.trim().split("\n").map((line) => JSON.parse(line)))
        : kind === "parquet" ? tableEntries(await (await import("hyparquet")).parquetReadObjects({ file: await file.arrayBuffer() }))
        : parsed && !parsed.schema ? readFrame(parsed)
        : null;
      // A table with no structure column holds a value per nucleotide: data for the drawing on screen.
      if (rows === "data") return await openData(file);
      if (rows && !rows.length) throw new Error("no row holds a structure");
      // A file is the whole list: its rows, its scenes, or the one drawing it holds.
      const several = rows ?? (parsed ? null : records(content));
      if (several) return openRows(several, label);
      let input;
      const alone = parsed ? null : sequenceAlone(content);
      if (!parsed && !alone) {
        try {
          input = (await checker).parseStructure(content, file.name);
        } catch (err) {
          // Not a structure: with a drawing open, read it as that drawing's values. Only a plain text file,
          // which may be either, says why its values were not read; any other is a structure that is wrong.
          const plain = kind === "txt" || !kind;
          if (!edited || (!(await openData(file, !plain)) && !plain)) throw err;
          return;
        }
        (await checker).pairMap(input.structure); // unmatched brackets are refused before the session on screen is replaced
      }
      const before = { scenes, sceneAt, session, sceneQuery, filter };
      [scenes, sceneAt, session, sceneQuery, filter] = [[{ kept: null }], 0, label, "", { ...NO_FILTER }];
      // A file that cannot be opened leaves the session as it was.
      const opens = parsed ? openScenes(parsed, label).then(() => true) : load(input ? written(input) : content, (input ?? alone)!.name ?? label, "");
      if (!(await opens.catch((err) => (({ scenes, sceneAt, session, sceneQuery, filter } = before), Promise.reject(err))))) ({ scenes, sceneAt, session, sceneQuery, filter } = before);
    } catch (err) {
      error = `${file.name}: ${err instanceof Error ? err.message : String(err)}`;
    }
  }

  /** Show a saved drawing as it was saved: coordinates, colors, symbols and settings, re-checked for overlaps. */
  function openDrawing(engine: Engine, data: Record<string, unknown>, label: string, look?: Look) {
    // A drawing saved without coordinates is laid out with its own layout choices.
    const { model: loaded, note } = openDocument(engine, data, look && { exterior: look.exterior, orientation: look.orientation, dockPseudoknots: look.dockPseudoknots, helixWidth: look.helixWidth });
    // Stored coordinates do not say what made them: the scene's choices do, so undo can step back to them.
    if (look) loaded.layout.made ??= { exterior: look.exterior, orientation: look.orientation, dockPseudoknots: look.dockPseudoknots, helixWidth: look.helixWidth };
    requestId++; // a layout still running is for the drawing this replaces
    carry = null;
    busy = false;
    error = "";
    opened = data;
    showsMfe = false;
    target = null;
    loadNote = note;
    name = label;
    structure = loaded.structure;
    sequence = loaded.annotations.sequence?.trim() || undefined;
    strandEnds = loaded.annotations.strandEnds;
    text = written({ structure, sequence, strandEnds });
    [diagram, exterior, orientation] = ["standard", "auto", "auto"];
    if (loaded.annotations.view.render_style === "letters") style = "letters";
    else if (style === "letters") style = "disks";
    [dataFile, valuesText, valuesError] = [{}, "", ""];
    model = edited = loaded;
    result = loaded.layout;
    revision++;
    fit();
  }

  function download(filename: string, blob: Blob) {
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);
    link.download = filename;
    link.click();
    URL.revokeObjectURL(link.href);
  }

  /** A drawing set aside to come back to: its document, and the choices beside it that a document does not hold. */
  type Kept = {
    name: string;
    document: Record<string, unknown> | null;
    look?: Look & { valuesText: string; /** The data file the values were read from, if any. */ valuesSource?: string; diagram: Diagram; /** The structure as given, when the predicted fold is the one drawn. */ target?: string | null };
    /** The steps to undo and redo, while the editor stays open: a saved file does not hold them. */
    history?: unknown;
    /** The other cells of the table row a reopened scene came from: what the search still finds it by. */
    detail?: string;
  };
  /** The choices beside a drawing that are a scene's own: how it is drawn and what it was laid out with. */
  type Look = { colorMode: ColorMode; style: Style; numberEvery: number | undefined } & Made;
  const lookNow = (): Look => ({ colorMode, style, numberEvery, exterior, orientation, dockPseudoknots, helixWidth });
  const wear = (look: Look) => void ({ colorMode, style, numberEvery, exterior, orientation, dockPseudoknots, helixWidth } = look);
  /** What a table row not yet edited is drawn with: the look and layers the table opened with, or the ones last given to every scene. */
  let rowLook = $state.raw<{ look: Look; view: typeof DEFAULT_VIEW } | null>(null);
  /** The values the next molecule drawn takes over: those of the same molecule, drawn again. */
  let nextData: EditorModel["reactivity"] = null;
  /** The layers the next molecule drawn takes, when not the ones on screen. */
  let nextView: typeof DEFAULT_VIEW | null = null;

  /**
   * Give every scene the look on screen: style, coloring, numbering and layers. Kept drawings keep their own
   * coordinates, so the layout choices reach only the table rows still to be laid out.
   */
  function lookForAll() {
    if (busy || !model || !confirm(`Give all ${scenes.length} scenes the style, coloring and layers of this one? Each scene's own are replaced.`)) return;
    keepScene(true);
    const look = lookNow(), view = { ...model.annotations.view };
    const { colorMode: color, style: shape, numberEvery: every } = look;
    rowLook = { look, view };
    scenes = scenes.map((scene) => {
      if (!scene.kept) return scene;
      const { document, look: own } = scene.kept;
      const source = (document?.source ?? {}) as { style_preset?: unknown };
      const preset = typeof source.style_preset === "object" && source.style_preset ? source.style_preset : { name: "default" };
      return { ...scene, kept: {
        ...scene.kept,
        document: document && { ...document, source: { ...source, style_preset: { ...preset, view } } },
        look: { valuesText: "", diagram: "standard", ...look, ...own, colorMode: color, style: shape, numberEvery: every },
      } };
    });
  }

  function snapshot(): Kept {
    const source = model ?? edited; // a circle or arc plot keeps the drawing under it
    return {
      name,
      detail: scenes[sceneAt].kept?.detail,
      // A circle or arc plot drawn fresh has no drawing under it: the molecule alone is kept, to lay out again.
      document: source ? (JSON.parse(JSON.stringify(toDocument(source, opened))) as Record<string, unknown>)
        : structure ? { schema: SCHEMA, source: { structure: { ss: structure, seq: sequence ?? "", strand_ends: [...strandEnds] } } }
        : null,
      // Values read from a data file are kept as written values: they come back with the scene and are saved with it.
      // A list in the box that cannot be read is not what is drawn: the values drawn are the ones kept.
      look: {
        ...lookNow(), diagram, target: showsMfe ? target : null,
        valuesText: valuesText.trim() && !valuesError ? valuesText : writeValues(source?.reactivity?.values ?? []),
        valuesSource: source?.reactivity && source.reactivity.source !== PASTED ? source.reactivity.source : undefined,
      },
      history: source?.history,
    };
  }

  /** Bring a kept drawing back, with its own look. */
  async function restore(kept: Kept) {
    if (kept.document) openDrawing(await checker, kept.document, kept.name, kept.look);
    if (kept.history && edited) {
      edited.history = kept.history;
      revision++;
    }
    if (!kept.look) return;
    wear(kept.look);
    valuesText = kept.look.valuesText;
    adoptValues();
    // Values read from a file keep the file's name, and stay out of the box for typed ones.
    if (kept.look.valuesSource && edited?.reactivity && !valuesError) [edited.reactivity, valuesText] = [{ ...edited.reactivity, source: kept.look.valuesSource }, ""];
    // Saved while the predicted fold was shown: the structure as given comes back with it.
    if (kept.look.target?.length === structure.length && foldable) [target, showsMfe] = [kept.look.target, true];
    // A circle or arc plot is not saved as a drawing: lay it out again.
    if (kept.document && kept.look.diagram !== "standard") setOption(diagram, kept.look.diagram, (next) => (diagram = next));
  }

  const changeScene = (at: number, change: Partial<Scene>) => (scenes = scenes.map((scene, k) => (k === at ? { ...scene, ...change } : scene)));
  /** Keep the drawing on screen in its scene. A table row untouched since it was drawn (no edit, no data of its own) stays a row, to be drawn afresh. */
  function keepScene(always = false) {
    if (busy || !((model ?? edited) || structure)) return; // a circle or arc plot drawn fresh is kept as its molecule
    const { entry, kept } = scenes[sceneAt];
    // A scene already kept is kept again as it now is: data taken off it or a name put back are changes too.
    if (always || !entry || kept) return void changeScene(sceneAt, { kept: snapshot() });
    // The row's values as the table holds them or with the shared ends trimmed: either is the row's, not the scene's own.
    const rowValues = [entry, entryOf(sceneAt)].map((row) => row.values?.join(" ") ?? "");
    const ownData = (!!edited?.reactivity && edited.reactivity.source !== PASTED) || !rowValues.includes(valuesText.trim());
    if ((model ?? edited)?.canUndo || name !== entry.label || ownData) changeScene(sceneAt, { kept: snapshot() });
  }

  /** Draw something else in the scene shown: it is no longer the table row it was. */
  const drawFresh = (run: () => unknown) => (changeScene(sceneAt, { entry: undefined, kept: null }), run());

  function showScene(at: number) {
    // A table row not touched can be left while it is laid out; a drawing with edits waits, or they would be lost.
    if (busy && (!scenes[sceneAt].entry || scenes[sceneAt].kept || carry || edited?.canUndo)) return;
    keepScene();
    sceneAt = at;
    openScene();
  }

  /** A new scene starts as a copy of the one shown, to lay out again, recolor or replace; the grid then shows it among the rest. */
  function addScene() {
    if (busy) return;
    keepScene(true);
    name = `Scene ${scenes.length + 1}`;
    scenes = [...scenes, { kept: { ...scenes[sceneAt].kept!, name } }];
    sceneAt = scenes.length - 1;
    gridSize ||= GRID_SIZES[0]; // show it beside the others: the new scene is seen to be there
  }

  function removeScene(at: number) {
    if (scenes.length < 2 || busy) return;
    scenes = scenes.filter((_, k) => k !== at);
    if (at < sceneAt || sceneAt === scenes.length) sceneAt--;
    openScene();
  }

  /** Put the cursor in a field as it appears, with what it holds selected. */
  const typeOver = (field: HTMLInputElement | HTMLTextAreaElement) => (field.focus(), field.select());

  /** A scene's choices as a saved file holds them, and read back; a file without them keeps the choices on screen. */
  const savedLook = ({ colorMode, style, valuesText, valuesSource, numberEvery, diagram, exterior, orientation, dockPseudoknots, helixWidth, target }: NonNullable<Kept["look"]>) =>
    ({ color_by: colorMode, shape: style, values: valuesText, ...(valuesSource && { values_source: valuesSource }), number_every: numberEvery ?? null, diagram, exterior, orientation, dock_pseudoknots: dockPseudoknots, helix_width: helixWidth, ...(target && { target }) });
  function readLook(scene: Record<string, unknown> | undefined): Kept["look"] {
    if (!scene || !((scene.color_by as string) in COLOR_NAMES) || !STYLES.includes(scene.shape as Style)) return undefined;
    return {
      colorMode: scene.color_by as ColorMode,
      style: scene.shape as Style,
      valuesText: typeof scene.values === "string" ? scene.values : "",
      valuesSource: typeof scene.values_source === "string" ? scene.values_source : undefined,
      numberEvery: typeof scene.number_every === "number" ? scene.number_every : undefined,
      diagram: scene.diagram === "circle_plot" || scene.diagram === "arc_plot" ? scene.diagram : "standard",
      exterior: EXTERIORS.includes(scene.exterior as Exterior) ? (scene.exterior as Exterior) : "auto",
      orientation: ORIENTATIONS.includes(scene.orientation as Orientation) ? (scene.orientation as Orientation) : "auto",
      dockPseudoknots: scene.dock_pseudoknots === true,
      helixWidth: typeof scene.helix_width === "number" ? scene.helix_width : 1,
      target: typeof scene.target === "string" ? scene.target : null,
    };
  }

  /** Open a saved file: one drawing, or the scenes of several. */
  async function openScenes(data: Record<string, unknown>, label: string) {
    const { scenes: rest, scene_at: at, session: saved, ...first } = data;
    if (typeof saved === "string" && saved) session = saved;
    const documents = [first, ...(Array.isArray(rest) ? rest : [])] as Record<string, unknown>[];
    scenes = documents.map(({ scene, ...document }, k) => {
      const saved = scene as Record<string, unknown> | undefined;
      return { kept: { name: typeof saved?.name === "string" ? saved.name : documents.length > 1 ? `Scene ${k + 1}` : label, document, look: readLook(saved), detail: typeof saved?.detail === "string" ? saved.detail : undefined } };
    });
    sceneAt = typeof at === "number" && scenes[at] ? at : 0;
    await restore(scenes[sceneAt].kept!);
  }

  /** One scene saves as the drawing it is; a session of several saves as the first, with the rest beside it under `scenes`. */
  async function saveDrawing() {
    if (busy || !((model ?? edited) || structure)) return; // a layout under way is not yet a drawing to save
    // What is typed is not what would be saved: say so, and save nothing.
    if (typedNote) return void (error = `${DRAFT_REFUSED} (${typedNote}). Fix them, then save.`);
    keepScene(true);
    const engine = await checker, shown = lookNow();
    const unread: string[] = [];
    const [first, ...rest] = scenes.map((scene, at) => {
      const row = scene.kept ? null : entryOf(at);
      // A table row never opened is saved as its molecule and values, to be laid out when it is shown.
      let input = null;
      try {
        input = row && engine.parseStructure([row.sequence, row.structure].filter(Boolean).join("\n"));
      } catch {
        unread.push(nameOf(at));
        return {};
      }
      const rows = rowLook ?? { look: shown, view: undefined };
      const document = input ? { schema: SCHEMA, source: { structure: { ss: input.structure, seq: input.sequence ?? "", strand_ends: [...input.strandEnds] }, ...(rows.view && { style_preset: { name: "default", view: rows.view } }) } } : scene.kept!.document;
      // Every scene is saved with its own look: a kept one's, or the one the table's rows are drawn with.
      const own = row ? { ...rows.look, valuesText: row.values?.join(" ") ?? "", diagram: "standard" as Diagram } : { valuesText: "", diagram: "standard" as Diagram, ...shown, ...scene.kept!.look };
      return { ...document, scene: { name: nameOf(at), detail: scene.entry?.detail ?? scene.kept?.detail, ...savedLook(own) } };
    });
    if (unread.length) return void (error = `Not saved: ${unread.length} scene${unread.length > 1 ? "s" : ""} cannot be read (${unread.slice(0, 3).join(", ")}${unread.length > 3 ? ", …" : ""}). Delete or fix them first.`);
    const body = JSON.stringify(rest.length ? { ...first, scenes: rest, scene_at: sceneAt, session } : first, null, 1);
    // A session is saved under its own name, one drawing under the drawing's.
    const stem = (rest.length && session) || name || "untitled";
    download(`${stem}.rnadoc.json`, new Blob([body], { type: "application/json" }));
  }

  let transparent = $state(false);
  /** Whether an export of measurements carries their scale: the color ramp, the values at its ends and the color of a missing value. */
  let withLegend = $state(true);
  /** Pixels per unit of an exported PNG: sharp at print sizes. */
  const PNG_SCALE = 3;

  /** Export what the canvas shows (without selection marks), whole and at a size where the labels show. */
  function exportImage(format: "svg" | "png", whole = false) {
    if (whole) return exportGrid(format);
    if (!drawing || !coloring) return;
    const look = { coloring, style, settings, cutout: transparent }, colors = theme();
    const file = `${name || "untitled"}.${format}`;
    if (format === "svg") return download(file, new Blob([toSvg(drawing, look, colors, transparent ? null : colors.canvas, "", withLegend)], { type: "image/svg+xml" }));
    const { width: w, height: h } = exportFrame(drawing, withLegend ? coloring.legend : undefined);
    const sheet = document.createElement("canvas");
    sheet.width = w * PNG_SCALE;
    sheet.height = h * PNG_SCALE;
    const pen = sheet.getContext("2d")!;
    pen.scale(PNG_SCALE, PNG_SCALE);
    paintExport(pen, drawing, look, colors, withLegend);
    if (!transparent) {
      pen.globalCompositeOperation = "destination-over";
      pen.fillStyle = colors.canvas;
      pen.fillRect(0, 0, w, h);
    }
    sheet.toBlob((blob) => blob && download(file, blob), "image/png");
  }

  let gallery = $state<ReturnType<typeof Gallery>>();
  /** Export the grid on screen as one image: its scenes in order, each with its name above it. */
  function exportGrid(format: "svg" | "png") {
    const { tiles, columns } = gallery?.grid() ?? { tiles: [], columns: 1 };
    if (!tiles.length) return;
    const colors = theme(), file = `${session || name || "untitled"}-grid.${format}`;
    const svg = new Blob([gridSvg(tiles.map((tile) => ({ ...tile, look: { ...tile.look, cutout: transparent } })), columns, colors, transparent ? null : colors.canvas, withLegend)], { type: "image/svg+xml" });
    if (format === "svg") return download(file, svg);
    const picture = new Image(), url = URL.createObjectURL(svg);
    picture.onload = () => {
      const sheet = document.createElement("canvas");
      sheet.width = picture.width * PNG_SCALE;
      sheet.height = picture.height * PNG_SCALE;
      sheet.getContext("2d")!.drawImage(picture, 0, 0, sheet.width, sheet.height);
      URL.revokeObjectURL(url);
      sheet.toBlob((blob) => blob && download(file, blob), "image/png");
    };
    picture.src = url;
  }

  function setOption<T>(current: T, next: T, apply: (value: T) => void, joined = false) {
    if (current === next) return;
    apply(next);
    relayout(joined);
  }

  const theme = () => themeOf(stage, dark);

  function render() {
    frame = 0;
    const context = canvas?.getContext("2d");
    if (!context) return;
    const ratio = window.devicePixelRatio || 1;
    context.setTransform(ratio, 0, 0, ratio, 0, 0);
    if (!drawing || !coloring) {
      context.clearRect(0, 0, width, height);
      return;
    }
    const t0 = performance.now();
    lod = paint(context, drawing, view, theme(), width, height, { coloring, style, settings }, hover);
    drawMs = performance.now() - t0;
  }

  function schedule() {
    frame ||= requestAnimationFrame(render);
  }

  /** Fit the drawing to the stage, clear of the controls that float on it, once they are laid out. */
  function fit() {
    fitted = true;
    tick().then(() => {
      if (!fitted || !drawing || !stage || width <= 0 || height <= 0) return;
      const frame = stage.getBoundingClientRect();
      const boxes = (selector: string) => [...stage!.querySelectorAll(selector)].map((el) => el.getBoundingClientRect());
      const bottom = Math.max(0, ...boxes(".corner").map((box) => frame.bottom - box.top));
      // The hint's row is kept free whether or not the hint shows, so a fit does not depend on the selection.
      const hint = Math.max(0, ...boxes(".toolhint, .rail button:first-child").map((box) => box.bottom - frame.top));
      const rail = boxes(".rail")[0] as DOMRect | undefined;
      // Beside the tool rail or below it, whichever leaves the drawing larger.
      const places = [{ left: rail ? rail.right - frame.left : 0, top: hint }, { left: 0, top: Math.max(hint, rail ? rail.bottom - frame.top : 0) }];
      const fits = places.map(({ left, top }) => ({ left, top, inner: fitView(drawing!, width - left, height - top - bottom) }));
      const best = fits[0].inner.scale >= fits[1].inner.scale ? fits[0] : fits[1];
      view = { ...best.inner, ox: best.inner.ox + best.left, oy: best.inner.oy + best.top };
    });
  }

  /** Fill the stage with these nucleotides and some room around them. */
  function zoomTo(indices: Iterable<number>) {
    if (!drawing) return;
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (const i of indices) {
      minX = Math.min(minX, drawing.x[i]);
      maxX = Math.max(maxX, drawing.x[i]);
      minY = Math.min(minY, drawing.y[i]);
      maxY = Math.max(maxY, drawing.y[i]);
    }
    if (minX > maxX) return;
    const room = 12 * drawing.nodeR;
    const scale = Math.min(width / (maxX - minX + room), height / (maxY - minY + room), ZOOM_MAX);
    fitted = false;
    view = held({ scale, ox: width / 2 - ((minX + maxX) / 2) * scale, oy: height / 2 - ((minY + maxY) / 2) * scale });
  }

  /** Select the nucleotide with this number, as the drawing numbers them, and center on it. */
  function goTo(number: number) {
    const at = number - (model?.annotations.view.number_start ?? 1);
    const first = model?.annotations.view.number_start ?? 1;
    if (!model || !Number.isInteger(at) || at < 0 || at >= model.structure.length) return void (error = `No nucleotide is numbered ${Number.isNaN(number) ? "that" : number}: this drawing runs ${first}–${first + (model?.structure.length ?? 1) - 1}`);
    error = "";
    edit((m) => m.selectResidue(at));
    zoomTo([at]);
  }

  function zoomAt(factor: number, sx = width / 2, sy = height / 2) {
    // A drawing that fits only below the smallest zoom is not made larger by zooming out.
    const scale = Math.min(ZOOM_MAX, Math.max(Math.min(ZOOM_MIN, view.scale), view.scale * factor));
    const k = scale / view.scale;
    fitted = false;
    view = held({ scale, ox: sx - (sx - view.ox) * k, oy: sy - (sy - view.oy) * k });
  }

  function onWheel(event: WheelEvent) {
    event.preventDefault();
    // Pinch (ctrl) and the mouse wheel zoom; a two-finger trackpad scroll pans.
    const mouseWheel = event.deltaMode !== 0 || (Number.isInteger(event.deltaY) && Math.abs(event.deltaY) >= 50 && event.deltaX === 0);
    if (event.ctrlKey || event.metaKey || mouseWheel) {
      const rect = canvas.getBoundingClientRect();
      const speed = event.ctrlKey ? 0.01 : 0.0015;
      zoomAt(Math.exp(-event.deltaY * speed), event.clientX - rect.left, event.clientY - rect.top);
    } else {
      fitted = false;
      view = held({ ...view, ox: view.ox - event.deltaX, oy: view.oy - event.deltaY });
    }
  }

  /** The canvas point of a pointer event. */
  function local(event: MouseEvent): [number, number] {
    const rect = canvas.getBoundingClientRect();
    return [event.clientX - rect.left, event.clientY - rect.top];
  }

  /** Engine-space angle of a canvas point about the selected helix's junction. */
  function angleAt(sx: number, sy: number): number {
    const [wx, wy] = toEngine(view, sx, sy);
    const [px, py] = model!.pivot!;
    return Math.atan2(wy - py, wx - px);
  }

  /**
   * A press on a nucleotide selects. With the Move or Rotate tool it also
   * arms a drag: a helix moves with everything beyond it, or rotates about
   * its junction; an unpaired nucleotide, or the one nucleotide already
   * selected, moves alone. A press on empty canvas pans; with Shift
   * it draws a selection box.
   */
  function onPointerDown(event: PointerEvent) {
    if (!used.includes(tool)) used = [...used, tool];
    if (event.button !== 0) return;
    canvas.setPointerCapture(event.pointerId);
    const [sx, sy] = local(event);
    fingers.set(event.pointerId, [sx, sy]);
    if (fingers.size > 1) return endPress(); // a second finger: the two pinch, whatever the first had begun
    const hit = drawing ? hitTest(drawing, view, sx, sy) : -1;
    press = { x: sx, y: sy, hit, grab: "pan", acted: false, dragging: false, angle: 0, from: null };
    if (hit < 0 || !model) {
      if (event.shiftKey && model) press.grab = "box";
      else pan = { x: event.clientX, y: event.clientY };
      return;
    }
    press.grab = null;
    press.acted = true;
    if (tool === "select" || tool === "edit") {
      error = "";
      edit((m) => m.clickSelect(hit, event.shiftKey));
      if (tool === "edit") press.grab = "pair";
      return;
    }
    const paired = drawing!.pairMap[hit] >= 0;
    edit((m) => {
      if (m.kind === "residue" && m.selected.has(hit)) return;
      if (!paired || !m.selectHelix(hit, event.shiftKey)) m.selectResidue(hit);
    });
    if (model.kind === "residue") press.grab = "residue";
    else if (tool === "move") {
      press.grab = "move";
      press.from = [model.x, model.y];
    } else {
      press.grab = "rotate";
      press.angle = angleAt(sx, sy);
    }
  }

  /** Where two fingers meet and how far apart they are. */
  function pinch(): [number, number, number] {
    const [[ax, ay], [bx, by]] = fingers.values();
    return [(ax + bx) / 2, (ay + by) / 2, Math.hypot(bx - ax, by - ay)];
  }

  function onPointerMove(event: PointerEvent) {
    const [sx, sy] = local(event);
    if (fingers.size > 1 && fingers.has(event.pointerId)) {
      // Two fingers zoom about the point between them and carry the drawing along.
      const [fromX, fromY, fromSpan] = pinch();
      fingers.set(event.pointerId, [sx, sy]);
      const [x, y, span] = pinch();
      if (fromSpan > 0) zoomAt(span / fromSpan, fromX, fromY);
      view = held({ ...view, ox: view.ox + x - fromX, oy: view.oy + y - fromY });
      return;
    }
    if (!press) {
      if (drawing) hover = hitTest(drawing, view, sx, sy);
      return;
    }
    if (press.grab === null) return;
    if (press.grab === "pair") hover = hitTest(drawing!, view, sx, sy);
    if (!press.dragging) {
      if (Math.hypot(sx - press.x, sy - press.y) < DRAG_START) return;
      press.dragging = press.acted = true;
      // One undo entry for the whole drag.
      if (press.grab === "rotate" || press.grab === "move" || press.grab === "residue") {
        model!.pushUndo();
        dragging = true;
      }
    }
    if (press.grab === "pan") {
      fitted = false;
      view = held({ ...view, ox: view.ox + event.clientX - pan!.x, oy: view.oy + event.clientY - pan!.y });
      pan = { x: event.clientX, y: event.clientY };
    } else if (press.grab === "box") {
      box = { x0: press.x, y0: press.y, x1: sx, y1: sy };
    } else if (press.grab === "pair") {
      const from = press.hit;
      link = { x0: drawing!.x[from] * view.scale + view.ox, y0: drawing!.y[from] * view.scale + view.oy, x1: sx, y1: sy };
    } else if (press.grab === "rotate") {
      const angle = angleAt(sx, sy);
      const delta = Math.atan2(Math.sin(angle - press.angle), Math.cos(angle - press.angle));
      press.angle = angle;
      edit((m) => m.rotateSelection(delta));
    } else if (press.grab === "move") {
      const [startX, startY] = toEngine(view, press.x, press.y);
      const [nowX, nowY] = toEngine(view, sx, sy);
      const from = press.from!;
      edit((m) => m.dragSelection(nowX - startX, nowY - startY, from));
    } else {
      const hit = press.hit;
      edit((m) => m.moveResidue(hit, ...toEngine(view, sx, sy)));
    }
  }

  function onPointerUp(event: PointerEvent) {
    fingers.delete(event.pointerId);
    if (!press) return;
    const { hit, acted } = press;
    if (box && drawing) {
      const [left, right] = [Math.min(box.x0, box.x1), Math.max(box.x0, box.x1)];
      const [top, bottom] = [Math.min(box.y0, box.y1), Math.max(box.y0, box.y1)];
      const inside: number[] = [];
      for (let i = 0; i < drawing.x.length; i++) {
        const px = drawing.x[i] * view.scale + view.ox, py = drawing.y[i] * view.scale + view.oy;
        if (px >= left && px <= right && py >= top && py <= bottom) inside.push(i);
      }
      edit((m) => m.selectIndices(inside));
    } else if (link && hover >= 0 && hover !== hit) {
      const target = hover;
      reshape((molecule) => pairUp(molecule, hit, target));
    } else if (!acted && hit < 0) {
      edit((m) => m.deselect()); // a plain click on empty canvas
    }
    endPress();
  }

  function endPress() {
    link = null;
    press = null;
    pan = null;
    box = null;
    dragging = false;
  }

  const NUDGES: Record<string, [number, number]> = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] };

  /** Step through the history; a fitted view is fitted again when the step brings another layout. */
  function step(back: boolean) {
    if (busy) return; // the layout being made is not yet a step to take back
    const from = model?.layout;
    edit((m) => {
      m.keepingSelection(() => (back ? m.undo() : m.redo()));
      ({ style, colorMode, numberEvery } = m.look as { style: Style; colorMode: ColorMode; numberEvery: number | undefined });
    });
    sync();
    showValues();
    // A step back onto the predicted fold shows it as the fold again.
    if (target !== structure && folded?.sequence === foldable && folded.structure === structure) showsMfe = true;
    const to = model?.layout;
    if (fitted && from && to && (from.x.length !== to.x.length || from.x.some((x, i) => x !== to.x[i]) || from.y.some((y, i) => y !== to.y[i]))) fit();
  }
  const undo = () => step(true), redo = () => step(false);

  const isControl = (target: unknown) => target instanceof HTMLInputElement && ["range", "checkbox"].includes(target.type);
  const editsText = (target: unknown) => target instanceof HTMLTextAreaElement || (target instanceof HTMLInputElement && !isControl(target));

  /** Menu commands from the desktop shell (electron/main.cjs), which owns these shortcuts there. */
  const COMMANDS: Record<string, (file?: { name: string; content: Uint8Array<ArrayBuffer> }) => void> = {
    "open-file": (file) => file && openFile(new File([file.content], file.name)),
    save: saveDrawing,
    "export-svg": () => exportImage("svg"),
    "export-png": () => exportImage("png"),
    undo: () => (editsText(document.activeElement) ? document.execCommand("undo") : undo()),
    redo: () => (editsText(document.activeElement) ? document.execCommand("redo") : redo()),
    "tool-select": () => (tool = "select"),
    "tool-move": () => (tool = "move"),
    "tool-rotate": () => (tool = "rotate"),
    "tool-edit": () => (tool = "edit"),
    fit,
    "zoom-in": () => zoomAt(1.25),
    "zoom-out": () => zoomAt(0.8),
    theme: switchTheme,
  };

  /** Open the drawing a link carries after its #: how `rna_draw.editor` and the `<rna-draw>` element (public/embed.js) hand one over. */
  function openLinked() {
    const linked = new URLSearchParams(location.hash.slice(1));
    viewer = linked.get("view") === "figure";
    if (linked.get("theme")) dark = linked.get("theme") === "dark";
    if (linked.get("structure")) {
      text = [linked.get("sequence"), linked.get("structure")].filter(Boolean).join("\n");
      void draw(linked.get("name") ?? "");
    } else if (!structure) void loadExample(examples[0]); // never an empty editor: it opens on tRNA-Phe
  }

  // A menu takes the focus when it opens, so Tab goes on through it, and gives it back when it closes.
  $effect(() => {
    if (!popover) return;
    const opener = document.activeElement;
    void tick().then(() => document.querySelector<HTMLElement>('.pop[role="dialog"] :is(button, input, select, textarea, a[href]):not([disabled])')?.focus());
    return () => {
      const left = document.activeElement;
      if (opener instanceof HTMLElement && opener.isConnected && (!left || left === document.body)) opener.focus();
    };
  });

  /** Keys that step through the scenes; the arrows do when they are not nudging a selection. */
  const SCENE_STEPS: Record<string, number> = { PageDown: 1, PageUp: -1, ArrowRight: 1, ArrowLeft: -1 };
  /** The keys that work while the grid is shown, besides the ones that page: none of them changes a drawing. */
  const GRID_KEYS = ["Home", "End", "g", "/", "n", "o", "?", "d", "Escape"];
  function onKey(event: KeyboardEvent) {
    const { target } = event;
    if (viewer && event.key.toLowerCase() !== "f") return;
    const command = event.metaKey || event.ctrlKey;
    // A text field keeps every key (its own undo too); a slider or checkbox keeps only its plain keys.
    const typing = editsText(target) || target instanceof HTMLSelectElement || (isControl(target) && !command);
    if (command && event.key === "Enter") {
      // Draws the text of the structure box: not from another field, nor over a layout under way or a grid of scenes.
      if (busy || gridShown || (typing && !(target instanceof HTMLTextAreaElement && target.ariaLabel === "Structure"))) return;
      drawFresh(draw);
    }
    else if (command && window.rnaDrawHost) return; // the shell's menu runs these
    else if (command && event.key.toLowerCase() === "s") saveDrawing();
    else if (event.key === "Escape" && popover) popover = null; // from a field of the menu too
    else if (typing) return;
    else if (popover) return; // an open menu keeps the keys from the drawing behind it
    else if (gridShown && !(event.key in SCENE_STEPS || GRID_KEYS.includes(event.key))) return; // nor is the scene behind the grid edited unseen
    else if (command && event.key.toLowerCase() === "z") event.shiftKey ? redo() : undo();
    else if (command && event.key.toLowerCase() === "y") redo();
    else if (command) return;
    else if (event.key === "Escape" && tourAt >= 0) endTour();
    else if (event.key in NUDGES && model?.selected.size && (tool === "move" || tool === "rotate")) {
      const [dx, dy] = NUDGES[event.key];
      const step = model.nudgeStep * (event.shiftKey ? 5 : 1);
      // A key held down is one move: undo takes it back whole.
      (event.repeat ? edit : commit)((m) => m.nudgeSelection(dx * step, dy * step));
    } else if (tool === "edit" && model?.selected.size && BASES.includes(event.key.toUpperCase())) setBase(event.key.toUpperCase());
    else if (tool === "edit" && model?.selected.size && (event.key === "Delete" || event.key === "Backspace")) deleteSelection();
    else if (event.key === "Escape") edit((m) => m.deselect());
    else if (event.key === "+" || event.key === "=") zoomAt(1.25);
    else if (event.key === "-") zoomAt(0.8);
    else if (event.key === "0" || event.key === "f") fit();
    else if (event.key === "z" && model?.selected.size) zoomTo(model.selected);
    else if (scenes.length > 1 && event.key in SCENE_STEPS) page(SCENE_STEPS[event.key]);
    else if (scenes.length > 1 && (event.key === "Home" || event.key === "End")) showScene(found.at(event.key === "Home" ? 0 : -1) ?? sceneAt);
    else if (scenes.length > 1 && event.key === "g") toggleGrid();
    else if (scenes.length > 1 && event.key === "/") searchField?.focus();
    else if (event.key === "n" && model && tourAt < 0) addScene();
    else if (event.key === "o") fileInput?.click();
    else if (event.key === "?") popover = "help";
    else if (event.key === "d") switchTheme();
    else if (event.key === "v" || event.key === "s") tool = "select";
    else if (event.key === "m") tool = "move";
    else if (event.key === "r") tool = "rotate";
    else if (event.key === "e") tool = "edit";
    else return;
    event.preventDefault();
  }

  /** The molecule drawn: while an edit is laid out the editor already holds the next one, the drawing still the last, with its own letters. */
  const drawn = $derived.by(() => (void revision, model ? { sequence: model.annotations.sequence?.trim() || undefined, structure: model.structure } : { sequence, structure }));
  /** What the painter draws: the model's current coordinates, or the diagram as laid out. */
  const drawing = $derived.by(() => {
    void revision;
    if (!result) return null;
    if (!model) return toDrawing(result, result.x, result.y, { sequence, strandEnds, overlapping: [] });
    // The model's own layout: undo can step back to an earlier one than the last result.
    return toDrawing(model.layout, model.x, model.y, {
      sequence: drawn.sequence, strandEnds: model.annotations.strandEnds, overlapping: overlapWarnings ? model.overlaps : [], selected: model.selected, differing, pivot: model.pivot,
      highlights: model.annotations.highlights, pairs: model.drawnPairs(), numberStart: model.annotations.view.number_start, numberEvery,
    });
  });
  /** The box around everything drawn, measured again whenever the drawing is rebuilt. */
  const inked = $derived(drawing && inkExtent(drawing));
  /** `next` moved the least that keeps the structure under the middle of the stage, so no pan or zoom scrolls past its edge. */
  function held(next: View): View {
    if (!inked || width <= 0 || height <= 0) return next;
    const along = (offset: number, min: number, max: number, size: number) => Math.min(size / 2 - min * next.scale, Math.max(size / 2 - max * next.scale, offset));
    const [ox, oy] = [along(next.ox, inked.minX, inked.maxX, width), along(next.oy, inked.minY, inked.maxY, height)];
    return ox === next.ox && oy === next.oy ? next : { ...next, ox, oy };
  }
  // A rebuilt structure has a new edge: the view is held to it again.
  $effect(() => {
    void [inked, width, height];
    const kept = untrack(() => (fitted ? view : held(view)));
    if (kept !== untrack(() => view)) view = kept;
  });

  /** The selection as breadcrumb steps, narrowest first. */
  const scopes = $derived.by(() => (void revision, model?.scopePath() ?? []));
  const selectionText = $derived.by(() => {
    void revision;
    if (!model?.selected.size) return null;
    const indices = [...model.selected].sort((a, b) => a - b);
    const start = model.annotations.view.number_start; // named by the numbers the drawing shows
    const [first, last] = [indices[0] + start, indices[indices.length - 1] + start];
    const contiguous = last - first + 1 === indices.length;
    const what = { residue: "Nucleotide", pair: "Pair", helix: "Helix", motif: "Motif", loop: "Loop", all: "All", range: "Selection" }[model.kind!];
    const where = indices.length === 1 ? String(first) : model.kind === "all" ? "" : contiguous ? `${first}–${last}` : `${first}…${last}`;
    /** A nucleotide as the drawing shows it: its letter, when it has one, and its number. */
    const called = (i: number) => `${model!.annotations.sequence?.[i]?.trim() ?? ""}${i + start}`;
    const partner = model.pairMap[indices[0]];
    // One nucleotide says which it is and what it pairs with: what an edit will change.
    const detail = indices.length > 1 ? `${indices.length.toLocaleString()} nt` : `${called(indices[0])} · ${partner >= 0 ? `paired with ${called(partner)}` : "unpaired"}`;
    return { name: `${what} ${where}`.trim(), detail, last: called(indices[indices.length - 1]) };
  });

  /** What the Edit tool can do with the selection: pair it when it is two unpaired nucleotides, unpair it when any is paired. */
  const editable = $derived.by(() => {
    void revision;
    if (!model?.selected.size || !drawing) return { pair: null, paired: false };
    const picked = [...model.selected], open = picked.filter((i) => (allPairs ?? drawing.pairMap)[i] < 0);
    return { pair: picked.length === 2 && open.length === 2 ? (picked as [number, number]) : null, paired: open.length < picked.length };
  });
  const lastSelected = () => Math.max(...model!.selected);
  /** The 5′ nucleotide of the selected pair nearest its loop, where Add pair stacks the next one. */
  const innermostPaired = () => {
    const pairs = allPairs ?? result!.pairMap; // a pseudoknot pair is in `allPairs` alone
    return Math.max(...[...model!.selected].filter((i) => pairs[i] >= 0).map((i) => Math.min(i, pairs[i])));
  };
  /** What Insert adds, as typed; empty for one nucleotide. */
  let piece = $state("");
  const insertPiece = () => reshape((molecule) => insertAfter(molecule, lastSelected(), piece.trim() ? readPiece(piece) : undefined));
  /** Copy puts the sequence and the structure on two lines: of the selected nucleotides, or of the whole drawing when none is. Text selected on the page is copied as usual. */
  function onCopy(event: ClipboardEvent) {
    if (!model || !reader || viewer || gridShown || popover || editsText(event.target) || getSelection()?.toString()) return;
    const molecule = { structure, sequence, strandEnds, pairMap: reader.pairMap(structure) };
    event.clipboardData?.setData("text/plain", model.selected.size ? writtenPart(molecule, model.selected) : written(molecule));
    event.preventDefault();
  }
  function deleteSelection() {
    const gone = [...model!.selected];
    reshape((molecule) => remove(molecule, gone));
  }

  let barWidth = $state(0);
  let barHeight = $state(0);
  /** Gap, in pixels, the selection bar keeps from the stage edges and from the selection. */
  const BAR_GAP = 10;
  /** The left edge the bar keeps clear of: the tool rail. */
  const BAR_LEFT = 58;
  /**
   * Where the selection bar sits: just above the selection, else just below,
   * wherever it covers no nucleotide; failing both, the top of the stage.
   */
  const barSpot = $derived.by(() => {
    void revision;
    if (!model?.selected.size || !drawing) return null;
    const { x, y } = drawing, { scale, ox, oy } = view;
    let left = Infinity, top = Infinity, right = -Infinity, bottom = -Infinity;
    for (const i of model.selected) {
      left = Math.min(left, x[i] * scale + ox);
      right = Math.max(right, x[i] * scale + ox);
      top = Math.min(top, y[i] * scale + oy);
      bottom = Math.max(bottom, y[i] * scale + oy);
    }
    const reach = drawing.nodeR * scale + BAR_GAP;
    const bx = Math.max(BAR_LEFT, Math.min((left + right - barWidth) / 2, width - barWidth - BAR_GAP));
    const covered = (by: number) => {
      if (by < BAR_GAP || by + barHeight > height - BAR_GAP) return true;
      for (let i = 0; i < x.length; i++) {
        const px = x[i] * scale + ox, py = y[i] * scale + oy;
        if (px > bx - reach && px < bx + barWidth + reach && py > by - reach && py < by + barHeight + reach) return true;
      }
      return false;
    };
    const by = [top - reach - barHeight, bottom + reach].find((candidate) => !covered(candidate));
    return by === undefined ? { x: Math.max(BAR_LEFT, (width - barWidth) / 2), y: BAR_GAP } : { x: bx, y: by };
  });

  // Redraw whenever anything the picture depends on changes.
  $effect(() => {
    void drawing, view, hover, dark, coloring, style;
    schedule();
  });

  onMount(() => {
    const observer = new ResizeObserver(() => {
      const ratio = window.devicePixelRatio || 1;
      width = stage.clientWidth;
      height = stage.clientHeight;
      canvas.width = Math.round(width * ratio);
      canvas.height = Math.round(height * ratio);
      if (fitted) fit();
      render();
    });
    observer.observe(stage);
    // What is on screen, read-only, for the browser tests (bench/render.mjs).
    Object.defineProperty(window, "rnaDraw", {
      configurable: true,
      get: () => ({
        drawing, view, coloring, style, lod, width, height, dark,
        selected: model ? [...model.selected].sort((a, b) => a - b) : [],
        kind: model?.kind ?? null,
        tool, layoutSeconds, drawMs, tourAt,
        /** A color as drawn with no disk behind it, for bench/render.mjs. */
        legible: (color: string) => legible(color, theme().canvas),
        flagged: model?.flagged ?? false,
        overlaps: model?.overlaps ?? [],
        canUndo: model?.canUndo ?? false,
        /** Everything undo is answerable for, as text to compare. */
        state: () => JSON.stringify({ document: model && toDocument(model), exterior, orientation, dockPseudoknots, helixWidth, showsMfe, style, colorMode, numberEvery: numberEvery ?? null, diagram, text, typedSequence, typedStructure, error }),
        /** The SVG export of what is drawn and the frame that places it, for bench/audit.mjs. */
        exported: () => (drawing && coloring ? { svg: toSvg(drawing, { coloring, style, settings }, theme(), null), ...exportFrame(drawing) } : null),
      }),
    });
    const savedTheme = localStorage.getItem(THEME_KEY);
    dark = savedTheme ? savedTheme === "dark" : !window.matchMedia("(prefers-color-scheme: light)").matches;
    window.rnaDrawHost?.onCommand((command, file) => COMMANDS[command]?.(file));
    openLinked();
    window.addEventListener("hashchange", openLinked);
    return () => {
      window.removeEventListener("hashchange", openLinked);
      observer.disconnect();
      worker.terminate();
      folder?.terminate();
    };
  });

  /** What the data file's loader said: a refusal, or notes on a file it took. */
  let dataFile = $state<{ error?: string; note?: string; unsure?: { content: string; name: string } }>({});
  let dataInput = $state<HTMLInputElement>();

  /** Load a reactivity table (any common column layout) onto the drawing; a refused file changes nothing. */
  async function openData(file: File | undefined, quiet = false): Promise<boolean> {
    if (!file) return false;
    if (!edited) return ((error = `${file.name}: open a structure first, then its data`), false);
    return readData(await file.text(), file.name, {}, quiet);
  }

  /** Read a data file's text onto the drawing. `quiet` leaves the panel as it is when the text is refused: the file was tried as data only in case it was. */
  function readData(content: string, name: string, columns: ColumnSpec = {}, quiet = false): boolean {
    if (!edited) return false;
    try {
      dataFile = { note: edited.loadReactivity(content, name, columns) };
      valuesText = "";
      [colorMode, tool] = ["data", "select"]; // the Style panel shows what was read
    } catch (err) {
      if (quiet) return false;
      tool = "select";
      const why = err instanceof Error ? err.message : String(err);
      // Positions that fit counted from 0 and from 1: the panel asks which, and reads the file again.
      dataFile = /base=0 or base=1/.test(why) ? { error: "The positions in this file fit the structure counted from 0 and counted from 1. Which is it?", unsure: { content, name } } : { error: why };
    }
    revision++;
    return !dataFile.error;
  }

  function removeData() {
    if (edited) edited.reactivity = null;
    [dataFile, valuesText, valuesError] = [{}, "", ""];
    revision++;
  }

  /** What the values typed or pasted are called in the Data panel. */
  const PASTED = "Pasted values";
  /** Why the list in the values box is not the one drawn. */
  let valuesError = $state("");
  /**
   * Put the list in the values box onto the drawing, in place of any data file: the drawing holds one set of
   * values, which then follow their nucleotides through edits and undo. A list that cannot be read changes nothing.
   */
  function adoptValues() {
    valuesError = "";
    if (!edited) return;
    if (!valuesText.trim()) return void (edited.reactivity?.source === PASTED && removeData());
    try {
      edited.reactivity = { values: parseValues(valuesText, edited.structure.length), source: PASTED };
      dataFile = {};
    } catch (err) {
      valuesError = err instanceof Error ? err.message : String(err);
    }
    revision++;
  }
  function pasteValues(list: string) {
    valuesText = list;
    adoptValues();
  }
  /** Show the drawing's own values in the box, after an edit, undo or redo moved them with their nucleotides. */
  function showValues() {
    [valuesText, valuesError] = [edited?.reactivity?.source === PASTED ? writeValues(edited.reactivity.values) : "", ""];
  }

  /** The loaded data file, for the panel: its name, coverage and range. */
  const dataSummary = $derived.by(() => (void revision, (result && edited?.reactivitySummary) || null));
  // Per-nucleotide values: a pasted list wins over the data file; or why the list cannot be used.
  const data = $derived.by(() => {
    void revision;
    if (!result) return {};
    if (edited || !valuesText.trim()) return { values: edited?.reactivity?.values, error: valuesError };
    // A circle or arc plot drawn fresh has no drawing to hold the values: they are read as written.
    try {
      return { values: parseValues(valuesText, result.x.length) };
    } catch (err) {
      return { error: err instanceof Error ? err.message : String(err) };
    }
  });
  /** The mode the drawing is in: base colors need letters, so without a sequence they stand in as pairing. */
  const shownMode = $derived<ColorMode>(colorMode === "base" && !sequence ? "paired" : colorMode);
  /** Every pair of the drawing, a pseudoknot's too: the layout's own map holds only the pairs drawn as rungs. */
  const allPairs = $derived(result && (reader && drawn.structure.length === result.x.length ? reader.pairMap(drawn.structure) : result.pairMap));
  const modeColoring = $derived(result && colorize(colorMode, { pairMap: result.pairMap, allPairs: allPairs ?? undefined, sequence: drawn.sequence, values: data.values, strandEnds }, dark));
  const coloring = $derived.by(() => (void revision, modeColoring && model ? withFills(modeColoring, model.annotations.colors) : modeColoring));
  /** How many pairs lie inside the selection: those are the ones a pair symbol goes on. */
  const selectedPairs = $derived.by(() => (void revision, model?.pairsInSelection().length ?? 0));

  /** Okabe–Ito hues: told apart with color-vision deficiency. */
  const SWATCHES = ["#e69f00", "#56b4e9", "#009e73", "#f0e442", "#d55e00", "#cc79a7"];
  const SYMBOL_GROUPS = [["quick", "Quick"], ["canonical", "By composition"], ["edge", "Leontis–Westhof"]] as const;

  /** The document's display settings, as Customize appearance shows them. */
  const settings = $derived.by(() => (void revision, model ? { ...model.annotations.view } : DEFAULT_VIEW));
  /** The narrowest helix width, on the slider's steps, at which every pair symbol is drawn full size between its two nucleotides. */
  const symbolWidth = $derived.by(() => {
    let need = helixWidth;
    for (const { i, j, kind, symbol } of (diagram === "standard" && drawing?.pairs) || []) {
      const span = kind === "nested" ? (symbolSpan(PAIR_SYMBOLS.get(symbol)!) * drawing!.nodeR * settings.sphere_pct) / 100 : 0;
      need = Math.max(need, (helixWidth * span) / Math.hypot(drawing!.x[j] - drawing!.x[i], drawing!.y[j] - drawing!.y[i]));
    }
    return Math.min(HELIX_WIDEST, Math.ceil(need * 10 - 1e-6) / 10);
  });
  const HELIX_WIDEST = 2.5;
  /** Whether the circles touch along the strand, so the backbone between them cannot be seen: at the median step between neighbors. */
  const backboneCovered = $derived.by(() => {
    if (!drawing || drawing.x.length < 2 || !settings.show_spheres || (style !== "disks" && style !== "rings")) return false;
    const steps = Array.from({ length: drawing.x.length - 1 }, (_, i) => Math.hypot(drawing!.x[i + 1] - drawing!.x[i], drawing!.y[i + 1] - drawing!.y[i])).sort((p, q) => p - q);
    return steps[steps.length >> 1] <= (2 * drawing.nodeR * settings.sphere_pct) / 100;
  });
  /** Number every this many positions: 0 for none, undefined to go by length. Not saved with the document. */
  let numberEvery = $state<number | undefined>(undefined);
  /** True while a slider is being dragged, so the whole drag is one undo step. */
  let sliding = false;

  function setView<K extends keyof DisplaySettings>(key: K, value: DisplaySettings[K], live = false) {
    edit((m) => {
      if (!live || !sliding) m.pushUndo();
      sliding = live;
      m.annotations.view[key] = value;
    });
  }
  const PAIR_MARKS = [["auto", "Auto"], ["line", "Rung"], ["classic", "By base"]] as const;

  const setStyle = (option: Style) => setLook(() => (style = option));

  function clearHighlights() {
    commit((m) => {
      const { highlights } = m.annotations;
      for (let k = highlights.length - 1; k >= 0; k--) {
        if (highlights[k].indices.some((i) => m.selected.has(i))) m.annotations.removeHighlight(k);
      }
    });
  }

  /** Stand-in values for trying the data coloring: unpaired nucleotides read higher. */
  function fillDemoValues() {
    if (!drawing) return;
    pasteValues(demoValues(Array.from(drawing.pairMap, (partner) => partner >= 0)).join(" "));
  }

  /** The tour step shown, or -1 when the tour is off. */
  let tourAt = $state(-1);
  /** Puts back what was on screen before the tour. */
  let afterTour = () => {};
  /** A nucleotide of the anticodon arm of the tour's tRNA: the helix the tour selects, colors and turns. */
  const TOUR_HELIX = 28;
  /** How long a tour step waits for its layout, in 25 ms ticks. */
  const TOUR_WAIT_TICKS = 200;

  /** Show tour step `at`: draw its example afresh and carry out what the step describes. */
  async function showTour(at: number) {
    const { key } = TOUR[at];
    tourAt = at;
    [scenes, sceneAt, sceneQuery, filter, gridSize, valuesText, numberEvery, swatchRow] = [[{ kept: null }], 0, "", { ...NO_FILTER }, 0, "", undefined, null];
    if (model) model.annotations.view = { ...DEFAULT_VIEW }; // each step starts from the plain look
    [tool, colorMode, style] = [key === "edit" ? "edit" : key === "move" ? "rotate" : key === "pseudoknot" || key === "layout" ? "move" : "select", "base", key === "layers" ? "letters" : "disks"];
    diagram = key === "layout" ? "arc_plot" : "standard";
    if (key === "table") [scenes, session, gridSize] = [rowScenes(examples.slice(0, 3)), "examples", GRID_SIZES[0]];
    await loadExample(examples[key === "pseudoknot" || key === "layout" ? 1 : 0]);
    for (let tick = 0; busy && tick < TOUR_WAIT_TICKS; tick++) await new Promise((done) => setTimeout(done, 25));
    if (tourAt !== at) return; // the tour moved on while this step was drawn
    if (key === "select" || key === "color" || key === "move") {
      commit((m) => {
        m.selectScope("helix", TOUR_HELIX);
        if (key === "select") return;
        m.annotations.color(m.selected, SWATCHES[1]);
        m.annotations.highlight(m.selected, SWATCHES[0]);
        if (key === "move") m.rotateSelection(0.5);
      });
    } else if (key === "edit") edit((m) => m.selectScope("residue", TOUR_HELIX));
    else if (key === "data") {
      colorMode = "data";
      fillDemoValues();
    } else if (key === "layers") numberEvery = 10;
    else if (key === "export") popover = "export";
  }

  function startTour() {
    const drawn = snapshot(), kept = { scenes, sceneAt, session, gridSize, tool };
    afterTour = async () => {
      await restore(drawn);
      ({ scenes, sceneAt, session, gridSize, tool } = kept);
    };
    popover = null;
    showTour(0);
  }

  function endTour() {
    tourAt = -1;
    popover = null;
    afterTour();
  }

  /** The never-silent verdict, re-read after every edit. */
  const verdict = $derived.by(() => {
    void revision;
    return { overlaps: model?.overlaps ?? [], overlapping: model?.overlaps.length ?? 0, staleLines: model?.staleLines ?? 0, flagged: model?.flagged ?? false };
  });

  const canUndo = $derived.by(() => (void revision, model?.canUndo ?? false));
  const canRedo = $derived.by(() => (void revision, model?.canRedo ?? false));
  const canFlip = $derived.by(() => (void revision, model?.canFlip ?? false));
  const canReset = $derived.by(() => (void revision, model?.canReset ?? false));

  const hoverText = $derived.by(() => {
    if (hover < 0 || !drawing) return "";
    // A pseudoknot pair is drawn as a line, not a rung, so the rung map does not hold it.
    const crossing = drawing.crossingPairs.find((pair) => pair.includes(hover));
    const partner = crossing ? crossing[0] + crossing[1] - hover : drawing.pairMap[hover];
    const base = drawing.sequence?.[hover] ?? "";
    const value = colorMode === "data" && data.values ? ` · value ${Number.isFinite(data.values[hover]) ? data.values[hover] : "missing"}` : "";
    const start = (void revision, model?.annotations.view.number_start ?? 1); // named by the numbers the drawing shows
    return `${base}${hover + start}` + (partner >= 0 ? ` · paired with ${drawing.sequence?.[partner] ?? ""}${partner + start}` : " · unpaired") + value;
  });
</script>

<svelte:head><title>{name ? `${name} · rna_draw` : "rna_draw"}</title></svelte:head>
<svelte:window onkeydown={onKey} oncopy={onCopy} />

<div class="app" class:viewer class:shut={panelShut} data-t={dark ? "dark" : "light"}>
  {#if popover}<!-- svelte-ignore a11y_no_static_element_interactions, a11y_click_events_have_key_events --><div class="scrim" onclick={() => (popover = null)}></div>{/if}
  <header>
    <b class="brand">rna_draw</b>
    <div class="anchor">
      <button class="docchip" class:on={popover === "structure"} aria-expanded={popover === "structure"} onclick={() => (popover = "structure")} title="Name, sequence and structure">
        {#if gridShown}
          <span class="doc">{session || name || "untitled"}</span>
          <small>{scenes.length.toLocaleString()} scenes</small>
        {:else}
          <span class="doc">{structure ? name || "untitled" : "No structure open"}</span>
          {#if drawing}<small>{drawing.x.length.toLocaleString()} nt</small>{/if}
        {/if}
        <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M4 6l4 4 4-4" /></svg>
      </button>
      {#if popover === "structure"}
        <div class="pop sheet" role="dialog" aria-label="Structure">
          {#if scenes.length > 1}
            <label class="label" for="session-name" title="A session is every scene together; Save writes them all to one file with this name">Session · {scenes.length.toLocaleString()} scenes</label>
            <input id="session-name" type="text" bind:value={session} placeholder="untitled" />
          {/if}
          <label class="label" for="doc-name">{scenes.length > 1 ? `Scene ${sceneAt + 1} name` : "Name"}</label>
          <input id="doc-name" type="text" bind:value={name} placeholder="untitled" />
          <span class="label">Sequence and structure</span>
          {@render structureBox(6)}
          <span class="label rule">Examples</span>
          <div class="examples">
            {#each examples as example}
              <button onclick={() => drawFresh(() => loadExample(example))}><span>{example.label}</span><small>{example.detail}</small></button>
            {/each}
            {#each SESSIONS as { label, detail, rows }}
              <button onclick={() => ((popover = null), openRows(rows, label))}><span>{label}</span><small>{detail}</small></button>
            {/each}
          </div>
          {@render fileGuide()}
        </div>
      {/if}
    </div>
    <button class="ghost" onclick={() => fileInput?.click()} title="Open any file, here or by dropping it on the drawing: a structure (dot-bracket, FASTA, CT, BPSEQ), a table of structures (CSV, TSV, JSON, Parquet), a saved drawing, or a table of values for the drawing shown">Open</button>
    <input
      bind:this={fileInput}
      class="structure-file"
      type="file"
      accept=".dbn,.db,.fa,.fasta,.txt,.ct,.bpseq,.json,.jsonl,.csv,.tsv,.parquet,.shape,.map,.react,.rdat,.dat,.tab"
      hidden
      onchange={(event) => {
        openFile(event.currentTarget.files?.[0]);
        event.currentTarget.value = "";
      }}
    />
    <button class="ghost" disabled={!model || !!typedNote} onclick={saveDrawing} title={typedNote ? `${DRAFT_REFUSED}: ${typedNote}` : scenes.length > 1 ? `Save the session: all ${scenes.length.toLocaleString()} scenes in one .rnadoc.json file, to open again as they are (⌘S)` : "Save the drawing as a .rnadoc.json file, to open again as it is (⌘S)"}>Save</button>
    <span class="sep" aria-hidden="true"></span>
    <button class="ghost" disabled={!model || tourAt >= 0} onclick={addScene} aria-label="Add scene" title="Add a scene: a copy of this drawing to lay out again, recolor or replace, shown beside the others. Each scene keeps its own style, colors and layers, and Save keeps them all in one file.">+<span class="word">&nbsp;Scene</span></button>
  {#if scenes.length > 1}
    {@const { here, start, end } = scenePage}
    <div class="pager" role="group" aria-label="Scenes">
      <button class="icon" disabled={start === 0} onclick={() => page(-1)} aria-label="Previous scene" title="Previous (Page Up)">‹</button>
      <button class="icon" disabled={end === found.length} onclick={() => page(1)} aria-label="Next scene" title="Next (Page Down)">›</button>
      <output title={scenes[sceneAt].entry?.detail ?? scenes[sceneAt].kept?.detail}>{here < 0 ? "–" : gridShown ? `${(start + 1).toLocaleString()}–${end.toLocaleString()}` : (here + 1).toLocaleString()} of {found.length.toLocaleString()}{sceneQuery.trim() || filtered ? " matching" : ""}</output>
      <input
        type="text"
        aria-label="Search scenes"
        placeholder="Search scenes"
        title="Scenes holding every word: a name, a stretch of sequence (T or U) or of dot-bracket such as ((((....)))), or a cell of any column of a table"
        bind:this={searchField}
        value={sceneQuery}
        oninput={(event) => {
          sceneQuery = event.currentTarget.value;
          searched();
        }}
        onkeydown={(event) => event.key === "Escape" && event.currentTarget.blur()}
      />
      <button class="ghost" class:on={filterOpen || filtered} aria-expanded={filterOpen} onclick={() => (filterOpen = !filterOpen)} title="Narrow the scenes by a sequence or structure motif, or by length">Filter{filtered ? " ●" : ""}</button>
              <select id="scene-view" bind:value={gridSize} onchange={() => keepScene()} title="One drawing to edit, or many side by side">
        <option value={0}>Show one</option>
        {#each GRID_SIZES as size}<option value={size}>Show {size}</option>{/each}
      </select>
      {#if !gridShown}<button class="icon" aria-label="Delete scene" title="Delete the scene shown" onclick={() => confirm(`Delete "${nameOf(sceneAt)}"? This cannot be undone.`) && removeScene(sceneAt)}>×</button>{/if}
      {#if shared.head + shared.tail}
        <label class="ctl" title="Draw each without the {shared.head} + {shared.tail} letters every sequence in the table starts and ends with">
          <input type="checkbox" bind:checked={trimsShared} onchange={() => (keepScene(), openScene())} />Trim shared ends
        </label>
      {/if}
    </div>
  {/if}
    <span class="grow"></span>
    <button class="icon" disabled={!canUndo} onclick={undo} aria-label="Undo" title="Undo (⌘Z)">
      <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M6 3.5L2.5 7 6 10.5M3 7h6.5a3.5 3.5 0 010 7H7" /></svg>
    </button>
    <button class="icon" disabled={!canRedo} onclick={redo} aria-label="Redo" title="Redo (⇧⌘Z)">
      <svg viewBox="0 0 16 16" aria-hidden="true"><path d="M10 3.5L13.5 7 10 10.5M13 7H6.5a3.5 3.5 0 000 7H9" /></svg>
    </button>
    <div class="anchor">
      <button class="primary" disabled={!drawing} aria-expanded={popover === "export"} onclick={() => (popover = "export")} title="Write the drawing as an SVG or PNG file">Export</button>
      {#if popover === "export"}
        <div class="pop end" role="dialog" aria-label="Export">
          {#if scenes.length > 1}<p class="hint">This scene: <b>{name || "untitled"}</b></p>{/if}
          <div class="row first">
            <button onclick={() => exportImage("svg")}>Export SVG</button>
            <button onclick={() => exportImage("png")}>Export PNG</button>
          </div>
          {#if drawing && coloring}
            {@const frame = exportFrame(drawing, withLegend ? coloring.legend : undefined)}
            <p class="hint">PNG: {(frame.width * PNG_SCALE).toLocaleString()} × {(frame.height * PNG_SCALE).toLocaleString()} px ({PNG_SCALE}× the SVG's {frame.width.toLocaleString()} × {frame.height.toLocaleString()})</p>
          {/if}
          {#if gridShown && found.length}
            {@const shown = scenePage.end - scenePage.start}
            <p class="hint">The grid on screen: {shown.toLocaleString()} scene{shown > 1 ? "s" : ""}, in order, each with its name</p>
            <div class="row first">
              <button onclick={() => exportImage("svg", true)}>Grid as SVG</button>
              <button onclick={() => exportImage("png", true)}>Grid as PNG</button>
            </div>
          {/if}
          <label class="ctl"><input type="checkbox" bind:checked={transparent} />Transparent background</label>
          {#if coloring?.legend.kind === "ramp"}
            <label class="ctl" title="The color ramp, the values at its two ends and the color of a missing value, under the drawing"><input type="checkbox" bind:checked={withLegend} />Include measurement legend</label>
          {/if}
          <p class="hint">{scenes.length > 1 ? "One scene, whole" : "The whole drawing"} as shown, in the current theme, without selection marks.</p>
        </div>
      {/if}
    </div>
    <div class="anchor">
      <button class="icon" aria-expanded={popover === "help"} onclick={() => (popover = "help")} aria-label="Help" title="Help: every feature, the shortcuts and a tour">?</button>
      {#if popover === "help"}
      <div class="pop help" role="dialog" aria-label="Help">
        <button class="primary" onclick={startTour} title="Each feature shown on an example; your drawing comes back when the tour ends">Take the tour</button>
        <p class="links">
          <a href="https://rnadraw.app/docs/" target="_blank" rel="noopener">Documentation</a>
          <a href="https://github.com/YesselmanLab/rna_draw" target="_blank" rel="noopener">GitHub</a>
          <a href="https://yesselmanlab.com/" target="_blank" rel="noopener">Yesselman Lab</a>
        </p>
        {#each REFERENCE as [group, entries]}
          <h3>{group}</h3>
          <dl>
            {#each entries as [term, keys, text]}
              <dt>{term} {#each keys as key}<kbd>{key}</kbd> {/each}</dt><dd>{text}</dd>
            {/each}
          </dl>
        {/each}
      </div>
    {/if}
    </div>
    <button class="icon" onclick={switchTheme} aria-label="Switch theme" title="Switch theme">
      <svg viewBox="0 0 16 16" aria-hidden="true">
        {#if dark}<circle cx="8" cy="8" r="3" /><path d="M8 1.5v1.5M8 13v1.5M1.5 8H3M13 8h1.5M3.4 3.4l1 1M11.6 11.6l1 1M3.4 12.6l1-1M11.6 4.4l1-1" />
        {:else}<path d="M13 9.5A5.5 5.5 0 016.5 3a5.5 5.5 0 106.5 6.5z" />{/if}
      </svg>
    </button>
    {#if filterOpen && scenes.length > 1}
      <div class="filterbar" role="group" aria-label="Filter scenes">
        <label title="Letters to find, any case, T read as U. N, R, Y and the other IUPAC letters stand for several; & separates strands">
          Sequence motif
          <!-- svelte-ignore a11y_autofocus -->
          <input type="text" autofocus spellcheck="false" placeholder="GNRA  or  UAUGG&CCUAAG" bind:value={filter.sequence} oninput={searched} />
        </label>
        <label title="Dot-bracket found at the same nucleotides as the sequence motif. Brackets that pair in the motif must pair with each other, so (....) is a loop of exactly four; & separates strands">
          Structure motif
          <input type="text" spellcheck="false" placeholder="(....)  or  (.(&).)" bind:value={filter.structure} oninput={searched} />
        </label>
        <select
          aria-label="Common motifs"
          title="Fill the two motifs in"
          onchange={(event) => {
            const motif = MOTIFS[Number(event.currentTarget.value)];
            if (motif) [filter.sequence, filter.structure] = [motif[1], motif[2]];
            event.currentTarget.value = "";
            searched();
          }}
        >
          <option value="">Common motifs…</option>
          {#each MOTIFS as [label], at}<option value={at}>{label}</option>{/each}
        </select>
        <label title="The fewest and the most nucleotides">
          Length
          <input type="number" min="1" aria-label="Shortest" placeholder="from" bind:value={filter.shortest} oninput={searched} />
          <input type="number" min="1" aria-label="Longest" placeholder="to" bind:value={filter.longest} oninput={searched} />
        </label>
        {#if typeof filtering === "string"}<span class="error" role="alert">{filtering}</span>
        {:else}<span class="count">{found.length.toLocaleString()} of {scenes.length.toLocaleString()} scenes</span>{/if}
        <span class="grow"></span>
        <button disabled={!filtered} onclick={() => ((filter = { ...NO_FILTER }), searched())}>Clear filter</button>
        <button class="icon" aria-label="Close filter" title="Hide the filter; it stays on until cleared" onclick={() => (filterOpen = false)}>×</button>
      </div>
    {/if}
  </header>

  <div class="strip" class:empty={gridShown} role="group" aria-label="Sequence and structure">
    {#if !gridShown}
    <label for="typed-sequence">Sequence</label>
    <input
      id="typed-sequence"
      title="The letters of the molecule; the drawing follows as you type"
      type="text"
      spellcheck="false"
      autocomplete="off"
      placeholder="GGGAAACCC"
      bind:this={sequenceField}
      bind:value={typedSequence}
      oninput={retypeSoon}
      onkeydown={(event) => event.key === "Enter" && retype()}
      onscroll={() => (structureField!.scrollLeft = sequenceField!.scrollLeft)}
    />
    <label for="typed-structure">Structure</label>
    <input
      id="typed-structure"
      title="The pairing in dot-bracket notation; square brackets write a pseudoknot, + or &amp; separates strands"
      type="text"
      spellcheck="false"
      autocomplete="off"
      placeholder="(((...)))"
      bind:this={structureField}
      bind:value={typedStructure}
      oninput={retypeSoon}
      onkeydown={(event) => event.key === "Enter" && retype()}
      onscroll={() => (sequenceField!.scrollLeft = structureField!.scrollLeft)}
    />
    {#if typedNote}<span class="okline bad">✕ {typedNote}</span>{/if}
    {/if}
  </div>

  {#snippet slider(label: string, key: "sphere_pct" | "letter_pct" | "backbone_pct" | "pair_pct", min: number, max: number)}
    <label class="ctl"><span>{label}</span>
      <input type="range" {min} {max} step="5" value={settings[key]} oninput={(e) => setView(key, e.currentTarget.valueAsNumber, true)} onchange={() => (sliding = false)} />
      <output>{settings[key]}%</output>
    </label>
  {/snippet}

  {#snippet widenForSymbols()}
  {#if symbolWidth > helixWidth}
    <button onclick={() => setOption(helixWidth, symbolWidth, (next) => (helixWidth = next))} title="Pair symbols are drawn small to fit between their two nucleotides. This lays the drawing out again with helices wide enough ({Math.round(symbolWidth * 100)}%) to draw them full size; moves made by hand are lost.">Widen helices for symbols</button>
  {/if}
{/snippet}

{#snippet fileGuide()}
    <details class="files">
      <summary>Files Open reads</summary>
      <dl>
        {#each FILE_GUIDE as [kind, endings, needs]}
          <dt>{kind} <small>{endings}</small></dt>
          <dd>{needs}</dd>
        {/each}
      </dl>
    </details>
  {/snippet}

  {#snippet structureBox(rows: number)}
    <textarea
      bind:value={text}
      spellcheck="false"
      {rows}
      aria-label="Structure"
      placeholder={"Paste dot-bracket, optionally with a sequence line:\n\nGGGAAACCC\n(((...)))"}
    ></textarea>
    <div class="row">
      <button class="primary" onclick={() => drawFresh(draw)} disabled={busy || !typed?.ok} title="Draw (⌘↵)">Draw</button>
      {#if typed}<span class="okline" class:bad={!typed.ok}>{typed.ok ? "✓" : "✕"} {typed.note}</span>{/if}
    </div>
  {/snippet}

  {#snippet swatches(what: "Color" | "Highlight", clear: () => void)}
    <div class="swatches" role="group" aria-label={what}>
      {#each SWATCHES as color}
        <button
          style:background={color}
          aria-label={`${what} ${color}`}
          onclick={() => commit((m) => (what === "Color" ? m.annotations.color(m.selected, color) : m.annotations.highlight(m.selected, color)))}
        ></button>
      {/each}
      <button class="link" onclick={clear}>Clear</button>
    </div>
  {/snippet}

  <!-- A layer of the drawing as a small picture, like the ones of the drawing styles. -->
  {#snippet layerIcon(layer: "circles" | "letters" | "backbone" | "pairs" | "numbers")}
    <svg class="layer" viewBox="0 0 20 20" aria-hidden="true">
      {#if layer === "circles"}<circle class="solid" cx="10" cy="10" r="6" />
      {:else if layer === "letters"}<text x="10" y="10.5">A</text>
      {:else if layer === "backbone"}<path d="M2.5 13C6 3 10 17 13.5 9S17 7 17.5 8" />
      {:else if layer === "pairs"}<path d="M7 10H13" /><circle class="solid" cx="4.5" cy="10" r="2.5" /><circle class="solid" cx="15.5" cy="10" r="2.5" />
      {:else}<text class="small" x="10" y="10.5">10</text>
      {/if}
    </svg>
  {/snippet}

  {#snippet choice(id: string, label: string, tip: string, value: string, options: string[][], pick: (value: string) => void, disabled = false)}
    <label class="ctl" for={id} title={tip}><span>{label}</span>
      <select {id} {value} {disabled} onchange={(e) => pick(e.currentTarget.value)}>
        {#each options as [key, title]}<option value={key}>{title}</option>{/each}
      </select>
    </label>
  {/snippet}

  <!-- svelte-ignore a11y_no_static_element_interactions -->
  <div
    class="stage"
    class:dots={dotGrid}
    class:drop={dragOver}
    bind:this={stage}
    ondragover={(event) => {
      event.preventDefault();
      dragOver = true;
    }}
    ondragleave={() => (dragOver = false)}
    ondrop={(event) => {
      event.preventDefault();
      dragOver = false;
      openFile(event.dataTransfer?.files[0]);
    }}
  >
    <canvas
      bind:this={canvas}
      class:panning={pan !== null}
      class:over={hover >= 0 && model !== null}
      onwheel={onWheel}
      onpointerdown={onPointerDown}
      onpointermove={onPointerMove}
      onpointerup={onPointerUp}
      onpointercancel={onPointerUp}
      onpointerleave={() => (hover = -1)}
      ondblclick={(event) => {
        if (!drawing || hitTest(drawing, view, ...local(event)) < 0) fit();
      }}
    ></canvas>
    {#if link}
      <svg class="link" aria-hidden="true"><line x1={link.x0} y1={link.y0} x2={link.x1} y2={link.y1} /></svg>
    {/if}
    {#if box}
      <div
        class="box"
        style:left={`${Math.min(box.x0, box.x1)}px`}
        style:top={`${Math.min(box.y0, box.y1)}px`}
        style:width={`${Math.abs(box.x1 - box.x0)}px`}
        style:height={`${Math.abs(box.y1 - box.y0)}px`}
      ></div>
    {/if}

    {#if !found.length && scenes.length > 1}
      <div class="landing nomatch">
        <div class="card">
          <p role="status">No scenes match{sceneQuery.trim() ? ` “${sceneQuery.trim()}”` : " the filter"}. All {scenes.length.toLocaleString()} are still here.</p>
          <button class="primary" onclick={() => ([sceneQuery, filter] = ["", { ...NO_FILTER }])}>Clear search</button>
        </div>
      </div>
    {/if}
    {#if gridShown && reader}
      <Gallery
        bind:this={gallery}
        tiles={found.slice(scenePage.start, scenePage.end).map((at) => at === sceneAt && drawing && coloring
          ? { at, entry: entryOf(at), drawn: { drawing: exportDrawing(drawing), coloring } }
          : { at, entry: entryOf(at), look: lookOf(at), document: scenes[at].kept?.document })}
        engine={reader}
        options={{ exterior, diagram, orientation }}
        {colorMode}
        {style}
        {settings}
        {dark}
        current={sceneAt}
        onpick={(at) => {
          gridSize = 0;
          showScene(at);
        }}
      />
    {/if}

    {#if drawing && !viewer}
      <div class="rail" role="group" aria-label="Tool">
        {#each Object.entries(TOOLS) as [key, { name, key: shortcut, tip, icon }]}
          <button class:on={tool === key} aria-pressed={tool === key} aria-label={name} title="{name} ({shortcut}): {tip}" onclick={() => (tool = key as Tool)}>
            <svg viewBox="0 0 16 16" aria-hidden="true"><path d={icon} /></svg><span class="word">{name}</span>
          </button>
        {/each}
      </div>
      {#if !selectionText && !used.includes(tool)}<p class="toolhint"><b>{TOOLS[tool].name}</b> {TOOLS[tool].hint}</p>{/if}
    {/if}

    {#if model && selectionText && barSpot && !viewer}
      <div
        class="selbar"
        class:away={dragging}
        role="toolbar"
        aria-label="Selection"
        bind:clientWidth={barWidth}
        bind:clientHeight={barHeight}
        style:left={`${barSpot.x}px`}
        style:top={`${barSpot.y}px`}
      >
        <div class="line">
          {#if scopes.length}
            <div class="seg" role="group" aria-label="Selection scope">
              {#each scopes as scope}
                <button class:on={scope.active} aria-pressed={scope.active} class:selection={scope.active} onclick={() => edit((m) => m.selectScope(scope.key as ScopeKey))}>
                  {scope.active ? selectionText.name : scope.label}
                </button>
              {/each}
            </div>
          {:else}
            <b class="selection">{selectionText.name}</b>
          {/if}
          <span class="count">{selectionText.detail}</span>
          <i class="sep"></i>
          {#if tool === "edit"}
            <div class="seg" role="group" aria-label="Base">
              {#each BASES as base}
                <button onclick={() => setBase(base)} title={`Make the selection ${base} (${base})`}>{base}</button>
              {/each}
            </div>
            <i class="sep"></i>
            <button disabled={!editable.pair} onclick={() => reshape((molecule) => pairUp(molecule, ...editable.pair!))}
              title="Pair two unpaired nucleotides: Shift-click the second one, or just drag from one to the other">Pair</button>
            <button disabled={!editable.paired} onclick={() => reshape((molecule) => unpair(molecule, model!.selected))} title="Open every pair in the selection">Unpair</button>
          {:else}
          {#each ["Color", "Highlight"] as const as what}
            <button class:on={swatchRow === what} aria-expanded={swatchRow === what} onclick={() => (swatchRow = swatchRow === what ? null : what)}>{what}</button>
          {/each}
          {#if selectedPairs}
            <select id="pair-symbol" aria-label={`Pair symbol · ${selectedPairs} ${selectedPairs === 1 ? "pair" : "pairs"}`}
              title="Symbols show when zoomed in. Edge types come from 3D structure, so they are set by hand."
              onchange={(event) => {
                const key = event.currentTarget.value;
                if (key) commit((m) => void m.setPairSymbolOnSelection(key));
                // Make room for the symbol, as part of adding it (one undo takes back both), unless that would undo moves made by hand.
                if (model && model.x.every((x, i) => x === model!.layout.x[i]) && model.y.every((y, i) => y === model!.layout.y[i])) tick().then(() => symbolWidth > helixWidth && setOption(helixWidth, symbolWidth, (next) => (helixWidth = next), true));
                event.currentTarget.value = "";
              }}>
              <option value="">Pair symbol…</option>
              {#each SYMBOL_GROUPS as [group, title]}
                <optgroup label={title}>
                  {#each [...PAIR_SYMBOLS.values()].filter((symbol) => symbol.group === group) as symbol}
                    <option value={symbol.key}>{symbol.glyph} {symbol.label}</option>
                  {/each}
                </optgroup>
              {/each}
            </select>
            {@render widenForSymbols()}
          {/if}
          <i class="sep"></i>
          <button disabled={!canFlip} onclick={() => commit((m) => m.flipSelection())}
            title="Mirror a helix at the 5′ or 3′ end, picked with the Move tool; an interior helix would cross the backbone">Flip</button>
          <button disabled={!canReset} onclick={() => commit((m) => m.resetSelection())} title="Put the selection back where the layout drew it">Reset</button>
          <button class="icon" onclick={() => zoomTo(model!.selected)} aria-label="Zoom to selection" title="Zoom to selection (Z)">
            <svg viewBox="0 0 16 16" aria-hidden="true"><circle cx="7" cy="7" r="4.5" /><path d="M10.5 10.5l3.5 3.5" /></svg>
          </button>
        
          {/if}
        </div>
        {#if tool === "edit"}
          <!-- The Edit tool changes the molecule, not its colors. -->
          <div class="line">
            <button disabled={!editable.paired} onclick={() => reshape((molecule) => addPair(molecule, innermostPaired()))} title="Stack a new pair inside the selected pair; click again to keep lengthening the helix">Add pair</button>
            <i class="sep"></i>
            <input class="piece" type="text" spellcheck="false" autocomplete="off" aria-label="Piece to insert" placeholder="N" bind:value={piece}
              title="What Insert adds: letters (GAAA), dot-bracket ((((....)))) or both separated by a space. Empty adds one nucleotide."
              onkeydown={(event) => event.key === "Enter" && insertPiece()} />
            <button onclick={insertPiece} title={`Add the piece, or one nucleotide, after ${selectionText.last}`}>Insert</button>
            <span class="count">after {selectionText.last}</span>
            <button onclick={deleteSelection} title="Delete the selected nucleotides (Delete)">Delete</button>
          </div>
        {:else if swatchRow === "Color"}
          {@render swatches("Color", () => commit((m) => m.annotations.uncolor(m.selected)))}
        {:else if swatchRow === "Highlight"}
          {@render swatches("Highlight", clearHighlights)}
        {/if}
      </div>
    {/if}

    <div class="notes">
      {#if busy}<div class="busy" role="status"><span class="spinner"></span>Laying out {structure.length.toLocaleString()} nt…</div>{/if}
      {#if error}<p class="error" role="alert">{error}</p>{/if}
      {#if loadNote}<p class="error loadnote" role="status">{loadNote}</p>{/if}
    </div>
    {#if !structure && !busy}
      <div class="landing">
        <div class="card">
          <h3>Open a structure</h3>
          <p>Press Open or drop a file here, or paste a dot-bracket.</p>
          {@render structureBox(4)}
          {@render fileGuide()}
          <p class="try">
            Or try
            {#each examples.slice(0, 3) as example}
              <button class="link" onclick={() => drawFresh(() => loadExample(example))}>{example.label}</button>
            {/each}
            or <button class="link" onclick={startTour}>take the tour</button>
          </p>
        </div>
      </div>
    {/if}
    {#if model && overlapWarnings && verdict.overlapping > 0}
      {@const shown = verdict.overlaps.slice(0, 4).map((i) => i + 1).join(", ")}
      <div class="warncard" role="status">
        <b>Overlaps at {verdict.overlapping} nucleotide{verdict.overlapping === 1 ? "" : "s"}</b>
        <p>Nucleotide{verdict.overlapping === 1 ? "" : "s"} {shown}{verdict.overlapping > 4 ? "…" : ""} touch. The drawing stays marked until you fix it or undo.</p>
        <div class="row">
          <button onclick={undo} disabled={!model.canUndo}>Undo</button>
          <button onclick={() => zoomTo(verdict.overlaps)}>Show me</button>
        </div>
        <button class="link" onclick={() => (overlapWarnings = false)} title="Turn them back on under Customize appearance, with the Style tool">Stop warning about overlaps</button>
      </div>
    {/if}
    {#if hoverText}<div class="readout">{hoverText}</div>{/if}
    {#if tourAt >= 0}
      <div class="tour" role="dialog" aria-label="Tour">
        <b>{TOUR[tourAt].title}</b><span>{tourAt + 1} of {TOUR.length}</span>
        <p>{TOUR[tourAt].text}</p>
        <div class="row">
          <button disabled={tourAt === 0} onclick={() => showTour(tourAt - 1)}>Back</button>
          {#if tourAt + 1 < TOUR.length}<button class="primary" onclick={() => showTour(tourAt + 1)}>Next</button>{/if}
          <button class:primary={tourAt + 1 === TOUR.length} onclick={endTour} title="Back to your drawing (Esc)">{tourAt + 1 < TOUR.length ? "End tour" : "Done"}</button>
        </div>
      </div>
    {/if}

    {#if result && drawing && coloring}
      {@const legend = coloring.legend}
      {@const clean = !(verdict.overlapping || verdict.staleLines || verdict.flagged)}
      <div class="corner">
        <!-- A clean drawing says nothing: the chip appears when there is something to look at. -->
        {#if overlapWarnings && result.diagram === "standard" && !clean}
        <span class="chip verdict {verdict.overlapping ? 'bad' : 'warn'}" title={`${verdict.overlapping || verdict.staleLines ? "" : "Nothing overlaps, but this drawing was not made the usual way: a pseudoknot is drawn as a line beside the strands, or a fallback layout was used. Look it over before using it. "}${ENGINE_NAMES[result.engine]} · exterior ${result.exteriorUsed}`}>
          <i></i>
          {#if verdict.overlapping > 0}Overlaps at {verdict.overlapping} nucleotide{verdict.overlapping === 1 ? "" : "s"}
          {:else if verdict.staleLines > 0}{verdict.staleLines} pseudoknot line{verdict.staleLines === 1 ? "" : "s"} cross the drawing
          {:else}No overlaps · look over the {result.engine === "pseudoknot" ? "pseudoknot lines" : "layout"}{/if}
        </span>
        {/if}
        <div class="chip legend" aria-label="Color legend">
          {#if legend.kind === "swatches"}
            {#each legend.items as item}
              <span><i style:background={item.color}></i>{item.label}</span>
            {/each}
          {:else}
            <span>{legend.low}</span>
            <i class="ramp" style:background={`linear-gradient(90deg, ${legend.colors.join(",")})`}></i>
            <span>{legend.high}</span>
            {#if legend.missing}<span><i style:background={legend.missing}></i>no data</span>{/if}
          {/if}
        </div>
      </div>
    {/if}
    <div class="corner end">
      <div class="zoom" role="group" aria-label="Zoom">
        <button disabled={view.scale <= ZOOM_MIN} onclick={() => zoomAt(0.8)} aria-label="Zoom out" title="Zoom out (−)">−</button>
        <output aria-label="Zoom level">{Math.round(view.scale * 100)}%</output>
        <button onclick={() => zoomAt(1.25)} aria-label="Zoom in" title="Zoom in (+)">+</button>
        <button class="fit" onclick={fit} title="Fit the drawing to the window (F)">Fit</button>
        {#if model && !gridShown}
          <input class="goto" type="number" step="1" placeholder="Go to" aria-label="Go to nucleotide" title="Type a nucleotide's number and press Enter: it is selected and centered"
            onkeydown={(event) => event.key === "Enter" && goTo(event.currentTarget.valueAsNumber)} />
        {/if}
      </div>
      {#if viewer}
        <button onclick={() => window.open(`#${new URLSearchParams({ ...(sequence && { sequence }), structure: withStrands(structure, strandEnds), name })}`)} title="Open this drawing in the rna_draw editor, in a new tab">Edit</button>
      {/if}
    </div>
  </div>

  <aside>
    <button class="fold" aria-expanded={!panelShut} onclick={() => (panelShut = !panelShut)} title={panelShut ? "Show the panel" : "Hide the panel: more room for the drawing"}>
      <svg viewBox="0 0 16 16" aria-hidden="true"><path d={panelShut ? "M4 10l4-4 4 4" : "M4 6l4 4 4-4"} /></svg>{panelShut ? "Show" : "Hide"} {tool === "select" ? "style" : tool === "edit" ? "editing" : "layout"} options
    </button>
    {#if tool === "select"}
    <section>
      <h2>Drawing style</h2>
      <div class="seg shape" role="group" aria-label="Shape">
        {#each STYLES as option}
          <button class:on={style === option} aria-pressed={style === option} title={STYLE_TIPS[option]} onclick={() => setStyle(option)}>
            <!-- The same three nucleotides, drawn each way. -->
            <svg viewBox="0 0 48 20" aria-hidden="true">
              {#if option === "trace"}<path class="line" d="M5 14C14 2 22 18 30 8S42 6 44 12" />
              {:else}
                {#each ["G", "A", "C"] as letter, k}
                  {#if option !== "letters"}<circle class={option} cx={9 + 15 * k} cy="10" r="6.5" />{/if}
                  <text class:inside={option === "disks"} x={9 + 15 * k} y="10.5">{letter}</text>
                {/each}
              {/if}
            </svg>
            {STYLE_NAMES[option]}
          </button>
        {/each}
      </div>
      {#if style === "letters" && drawing && !drawing.sequence}
        <p class="hint">Letters need a sequence; drawing disks instead.</p>
      {/if}
    </section>
    <section>
      <h2>Color</h2>
      {@render choice("color-by", "Color by", COLOR_TIPS[shownMode], shownMode, COLOR_MODES.map((mode) => [mode, COLOR_NAMES[mode]]), (v) => setLook(() => (colorMode = v as ColorMode)))}
      {#if colorMode === "base" && drawing && !drawing.sequence}
        <p class="hint">No sequence given, so nucleotides are colored by pairing. Type one in the Sequence field to color by base.</p>
      {/if}
    </section>
    <section>
      <h2>Data</h2>
      {#if dataSummary}
        <div class="fileline">
          <b>{dataSummary.source}</b>
          <span>{dataSummary.covered} of {dataSummary.total} residues have values{dataSummary.covered ? ` · ${+dataSummary.min.toPrecision(3)} to ${+dataSummary.max.toPrecision(3)}` : ""}</span>
          <button class="link" onclick={removeData}>Remove</button>
        </div>
        {#if dataFile.note}<p class="hint warn">{dataFile.note}</p>{/if}
      {/if}
      {#if dataFile.error}<p class="error" role="alert">{dataFile.error}</p>{/if}
      {#if dataFile.unsure}
        {@const { content, name: source } = dataFile.unsure}
        <div class="row first" role="group" aria-label="Where positions start">
          <button onclick={() => readData(content, source, { base: 0 })} title="Position 0 is the first nucleotide, so position 1 is the second">Positions start at 0</button>
          <button onclick={() => readData(content, source, { base: 1 })} title="Position 1 is the first nucleotide">Positions start at 1</button>
        </div>
        <p class="hint">Counted from 0, position 1 colors the 2nd nucleotide; counted from 1, the 1st.</p>
      {/if}
      <div class="row first">
        <button disabled={!result} onclick={() => dataInput?.click()}
          title="A table with a value per nucleotide: columns are found from the header, and a sequence column is checked against the structure. Missing values stay grey, never zero."
        >{dataSummary ? "Change data file…" : "Open data file…"}</button>
        <input bind:this={dataInput} class="data-file" type="file" hidden accept=".txt,.csv,.tsv,.dat,.tab,.shape,.map,.react,.rdat,text/*"
          onchange={(e) => { openData(e.currentTarget.files?.[0]); e.currentTarget.value = ""; }} />
      </div>
      {#if colorMode === "data"}
        <textarea
          class="values"
          value={valuesText}
          oninput={(event) => pasteValues(event.currentTarget.value)}
          spellcheck="false"
          rows="3"
          aria-label="Values, one per nucleotide"
          placeholder={"Or paste one value per nucleotide:\n0.12 0.80 NA 0.05 …"}
        ></textarea>
        {#if data.error}<p class="error" role="alert">{data.error}</p>{/if}
        <p class="hint">NA marks a missing value. <button class="link" onclick={fillDemoValues}>Fill with demo values</button></p>
      {/if}
    </section>
    {#if model}
      <section class="layers">
        <h2>Customize appearance</h2>
        <details title="Show the circles and set their size">
          <summary><input type="checkbox" aria-label="Show circles" checked={settings.show_spheres} onchange={(e) => setView("show_spheres", e.currentTarget.checked)} />{@render layerIcon("circles")}Circles<span>{settings.show_spheres ? `${settings.sphere_pct}% size` : "hidden"}</span></summary>
          {@render slider("Size", "sphere_pct", 40, 160)}
        </details>
        <details title="The font, weight and size of the letters">
          <summary><input type="checkbox" aria-label="Show letters" checked={settings.show_letters} onchange={(e) => setView("show_letters", e.currentTarget.checked)} />{@render layerIcon("letters")}Letters<span>{settings.show_letters ? `${settings.letter_font === "mono" ? "mono" : "sans"}, ${settings.letter_pct}% size` : "hidden"}</span></summary>
          <div class="ctl"><span>Font</span>
            <div class="seg" role="group" aria-label="Letter font">
              <button class:on={settings.letter_font === "sans"} aria-pressed={settings.letter_font === "sans"} onclick={() => setView("letter_font", "sans")}>Sans</button>
              <button class:on={settings.letter_font === "mono"} aria-pressed={settings.letter_font === "mono"} onclick={() => setView("letter_font", "mono")}>Mono</button>
            </div>
          </div>
          <label class="ctl"><span>Bold</span><input type="checkbox" checked={settings.letter_bold} onchange={(e) => setView("letter_bold", e.currentTarget.checked)} /></label>
          {@render slider("Size", "letter_pct", 50, 160)}
        </details>
        <details title="Show the backbone line and set its width and color">
          <summary><input type="checkbox" aria-label="Show backbone" checked={settings.show_backbone || style === "trace"} disabled={style === "trace"} onchange={(e) => setView("show_backbone", e.currentTarget.checked)} />{@render layerIcon("backbone")}Backbone<span>{style === "trace" ? "is the trace" : settings.show_backbone ? `${settings.backbone_pct}% width` : "hidden"}</span></summary>
          {#if style === "trace"}<p class="hint">Trace draws the molecule as its backbone, each stretch in its nucleotide's color, so it cannot be hidden here. Pick another drawing style to hide it.</p>{/if}
          {@render slider("Width", "backbone_pct", 25, 300)}
          <label class="ctl"><span>Color</span>
            <input type="color" aria-label="Backbone color" value={settings.backbone_color} oninput={(e) => setView("backbone_color", e.currentTarget.value, true)} onchange={() => (sliding = false)} />
            <button class="link" disabled={settings.backbone_color === DEFAULT_VIEW.backbone_color} onclick={() => setView("backbone_color", DEFAULT_VIEW.backbone_color)}>Auto</button>
          </label>
          {#if backboneCovered}<p class="hint">The circles touch along the strand and cover the backbone. Make Circles smaller, or pick Letters, to see it.</p>{/if}
        </details>
        <details title="The mark drawn between paired nucleotides and its width">
          <summary><input type="checkbox" aria-label="Show pair marks" checked={settings.show_pairs} onchange={(e) => setView("show_pairs", e.currentTarget.checked)} />{@render layerIcon("pairs")}Pairs<span>{settings.show_pairs ? (PAIR_MARKS.find(([key]) => key === settings.pair_style)?.[1] ?? "Custom").toLowerCase().replace("auto", "automatic") : "hidden"}</span></summary>
          <div class="seg" role="group" aria-label="Pair mark" title="Auto draws a rung between circles and GC ═, AU ─, GU ○ between letters">
            {#each PAIR_MARKS as [key, label]}
              <button class:on={settings.pair_style === key} aria-pressed={settings.pair_style === key} onclick={() => setView("pair_style", key)}>{label}</button>
            {/each}
          </div>
          {@render slider("Width", "pair_pct", 25, 500)}
        </details>
        <details title="Which nucleotides carry a number, and the number of the first one">
          <summary><input type="checkbox" aria-label="Show numbers" checked={numberEvery !== 0} onchange={(e) => setLook(() => (numberEvery = e.currentTarget.checked ? undefined : 0))} />{@render layerIcon("numbers")}Numbers<span>{numberEvery === undefined ? "placed automatically" : numberEvery ? `every ${numberEvery} nt` : "hidden"}</span></summary>
          <div class="seg" role="group" aria-label="Number every">
            {#each [[undefined, "Auto"], [5, "5"], [10, "10"], [20, "20"]] as const as [every, label]}
              <button class:on={numberEvery === every} aria-pressed={numberEvery === every} onclick={() => setLook(() => (numberEvery = every))}>{label}</button>
            {/each}
          </div>
          <label class="ctl"><span>First number</span>
            <input type="number" step="1" value={settings.number_start} onchange={(e) => Number.isInteger(e.currentTarget.valueAsNumber) && setView("number_start", e.currentTarget.valueAsNumber)} />
          </label>
        </details>
        <label class="ctl" title="Mark nucleotides that touch, and say so on the canvas"><input type="checkbox" bind:checked={overlapWarnings} />Overlap warnings</label>
        <label class="ctl" title="A grid of dots behind the drawing, on screen only: exports never have it"><input type="checkbox" bind:checked={dotGrid} />Dot grid behind the drawing</label>
        {#if scenes.length > 1}<button onclick={lookForAll} title="Each scene keeps its own style, coloring and layers. This gives every scene the ones shown here.">Apply this look to all {scenes.length} scenes</button>{/if}
      </section>
    {/if}
    {:else if tool === "edit"}
    <section>
      <h2>Edit</h2>
      <div class="row">
        <span class="seg" role="group" aria-label="Structure shown">
          {#if !model || structure.length < FOLD_LIMIT}
        <button class:on={!showsMfe} aria-pressed={!showsMfe} onclick={showTarget} title="Show the structure as given">Target</button>
        <button class:on={showsMfe} aria-pressed={showsMfe} disabled={!foldable || folding} onclick={showMfe}
          title="Show the structure this sequence is predicted to fold into (ViennaRNA's minimum free energy fold), folded again whenever the sequence changes. One strand, under {FOLD_LIMIT} nt.">{folding ? "Folding…" : "MFE"}</button>
          {/if}
        </span>
        <output class="fold" title="Free energy of the predicted fold">{folded && folded.sequence === sequence && folded.structure === structure ? `${folded.energy.toFixed(1)} kcal/mol` : ""}</output>
      </div>
      <label class="ctl" title="Mark every nucleotide that pairs differently in the target and in the predicted fold (ViennaRNA's minimum free energy fold). One strand, under {FOLD_LIMIT} nt."><input type="checkbox" bind:checked={marksDifferences} disabled={!foldable} />Mark where target and MFE differ</label>
      {#if marksDifferences && model && folded?.sequence === sequence}
        <p class="hint" class:warn={differing.length > 0}>{differing.length ? `${differing.length} of ${structure.length} nucleotides pair differently` : "The sequence folds into the target"}</p>
      {/if}
      <dl class="guide">
        {#each EDITS as [what, how]}<dt>{what}</dt><dd>{how}</dd>{/each}
      </dl>
    </section>
    {:else}
    <section class="layout">
      <h2>Layout</h2>
      {@render choice("layout-drawing", "Drawing", "The standard drawing, the sequence on a circle with pairs as chords, or on a line with pairs as arcs", diagram, [["standard", "Standard"], ["circle_plot", "Circle plot"], ["arc_plot", "Arc plot"]], (v) => setOption(diagram, v as Diagram, (next) => (diagram = next)))}
      {@render choice("layout-exterior", "Exterior loop", "How the unpaired outer strand is drawn: on a line, an arc or a circle", exterior, [["auto", "Auto"], ["line", "Line"], ["arc", "Arc"], ["circle", "Circle"]], (v) => setOption(exterior, v as Exterior, (next) => (exterior = next)), diagram !== "standard")}
      {@render choice("layout-orientation", "Orientation", "Turn the drawing so it is wider than tall, or taller than wide", orientation, [["auto", "Auto"], ["wide", "Wide"], ["tall", "Tall"]], (v) => setOption(orientation, v as Orientation, (next) => (orientation = next)))}
      {@render choice("layout-pseudoknots", "Pseudoknots", "As lines beside the drawing, or with each pseudoknot strand moved next to its partner and the pairs drawn as a helix; the linkers either side stretch", dockPseudoknots ? "helices" : "lines", [["lines", "As lines"], ["helices", "As helices"]], (v) => setOption(dockPseudoknots, v === "helices", (next) => (dockPseudoknots = next)))}
      <label class="ctl" title="Distance between the two strands of every helix; wider leaves room for pair symbols"><span>Helix width</span>
        <input type="range" min="100" max={HELIX_WIDEST * 100} step="10" value={helixWidth * 100} disabled={diagram !== "standard"} onchange={(e) => setOption(helixWidth, e.currentTarget.valueAsNumber / 100, (next) => (helixWidth = next))} />
        <output>{Math.round(helixWidth * 100)}%</output>
      </label>
      {@render widenForSymbols()}
      {#if model}
        <div class="row" role="group" aria-label="Whole drawing">
          <button onclick={() => commit((m) => m.flipDrawing())} title="Mirror left to right">Mirror</button>
          <button onclick={() => commit((m) => m.scaleSpacing(1 / 1.1))} title="Pull nucleotides 10% closer; touching ones are flagged at once">Tighter</button>
          <button onclick={() => commit((m) => m.scaleSpacing(1.1))} title="Spread nucleotides 10% apart">Looser</button>
        </div>
      {/if}
      <div class="row">
        <button disabled={!structure} onclick={() => relayout()} title="Lay the structure out again, dropping every manual move (undo brings them back)">Re-layout</button>
      </div>
    </section>
    {/if}
  </aside>
</div>

<style>
  :global(html, body, #app) {
    height: 100%;
    margin: 0;
  }
  .app {
    --bg: #0d100f; --panel: #151a18; --sunk: #0f1312; --ink: #e8ecea; --muted: #9aa6a1; --faint: #6b756f;
    --line: #232a27; --canvas: #0b0e0d; --grid: #161c19; --on-accent: #0a0d0c; --accent: #2bd4c2;
    --red: #e5484d; --green: #57c079; --amber: #f2c14e;
    --sans: ui-sans-serif, system-ui, -apple-system, "Segoe UI", sans-serif;
    --mono: ui-monospace, SFMono-Regular, Menlo, monospace;
    --float: 0 12px 32px -14px rgba(0, 0, 0, 0.7);
    color-scheme: dark;
    display: grid;
    grid-template: "head head" auto "strip strip" auto "stage panel" 1fr / 1fr 272px;
    height: 100%;
    background: var(--panel);
    color: var(--ink);
    font: 13px/1.45 var(--sans);
  }
  .app[data-t="light"] {
    --bg: #eef1f0; --panel: #ffffff; --sunk: #f4f6f5; --ink: #1a1f1d; --muted: #5c6763; --faint: #8a938f;
    --line: #e1e6e4; --canvas: #fbfcfc; --grid: #e9edeb; --on-accent: #ffffff; --accent: #0f9d8f;
    --red: #d1383d; --green: #2f9e58; --amber: #b7861a;
    --float: 0 12px 32px -16px rgba(0, 0, 0, 0.35);
    color-scheme: light;
  }
  .grow { flex: 1; }
  .sep { align-self: stretch; width: 1px; margin: 4px 4px; background: var(--line); }

  button {
    font: inherit;
    color: var(--ink);
    background: var(--panel);
    border: 1px solid var(--line);
    border-radius: 7px;
    padding: 5px 11px;
    cursor: pointer;
  }
  button:hover:not(:disabled) { border-color: var(--faint); }
  button:disabled { opacity: 0.45; cursor: default; }
  button:focus-visible, textarea:focus-visible, select:focus-visible, input:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
  button.primary { background: var(--accent); border-color: var(--accent); color: var(--on-accent); font-weight: 600; }
  button.ghost { background: none; border-color: transparent; color: var(--muted); }
  button.link { border: 0; padding: 0; background: none; color: var(--accent); text-decoration: underline; }
  button.icon { display: grid; place-items: center; width: 30px; height: 30px; padding: 0; color: var(--muted); }
  button.on { color: var(--ink); border-color: var(--accent); background: color-mix(in srgb, var(--accent) 14%, var(--panel)); }
  svg { width: 16px; height: 16px; fill: none; stroke: currentColor; stroke-width: 1.5; stroke-linecap: round; stroke-linejoin: round; }
  input[type="range"], input[type="checkbox"] { accent-color: var(--accent); }
  select, input[type="text"], input[type="number"] {
    box-sizing: border-box; padding: 5px 7px; border-radius: 7px; border: 1px solid var(--line); background: var(--panel); color: var(--ink); font: inherit;
  }
  textarea {
    box-sizing: border-box;
    width: 100%;
    resize: vertical;
    font: 11.5px/1.5 var(--mono);
    color: var(--ink);
    background: var(--sunk);
    border: 1px solid var(--line);
    border-radius: 7px;
    padding: 8px;
    word-break: break-all;
  }

  /* Sequence over structure, letter over bracket; the drawing follows as they are typed. */
  .strip {
    grid-area: strip;
    display: grid;
    grid-template-columns: 72px 1fr; /* the labels in one column, so both rows start at the same place */
    gap: 3px 10px;
    align-items: center;
    padding: 6px 12px;
    border-bottom: 1px solid var(--line);
  }
  .strip.empty { display: none; } /* the grid shows many: no one sequence to type */
  .strip label { color: var(--muted); font-size: 12px; text-align: right; }
  /* One font, size and spacing in both rows: a letter sits over its bracket. */
  .strip input { font: 13px/1.4 var(--mono); letter-spacing: 0.12em; padding-inline: 8px; background: var(--sunk); }
  .strip .okline { grid-column: 2 / -1; margin: 0; text-align: left; }
  header > .pager { display: flex; flex: 0 1 auto; flex-wrap: wrap; align-items: center; gap: 6px; min-width: 0; }
  .pager output { color: var(--muted); font-size: 12px; white-space: nowrap; margin-right: 6px; }
  .pager input[type="text"] { width: 160px; font: inherit; letter-spacing: 0; }
  .pager .ctl { margin: 0 0 0 8px; }
  .pager select { width: auto; }
  header {
    grid-area: head;
    display: flex;
    flex-wrap: wrap; /* the scene controls drop to a line of their own where there is no room */
    align-items: center;
    gap: 6px;
    padding: 7px 12px;
    background: var(--sunk);
    border-bottom: 1px solid var(--line);
  }
  header > * { flex: none; }
  /* The filter: a line of its own across the top, which moves the drawings down. */
  header > .filterbar { display: flex; flex: 1 0 100%; flex-wrap: wrap; align-items: center; gap: 6px 12px; padding-top: 7px; border-top: 1px solid var(--line); }
  .filterbar label { display: flex; align-items: center; gap: 6px; color: var(--muted); font-size: 12px; white-space: nowrap; }
  .filterbar input[type="text"] { width: 210px; font: 12px/1.4 var(--mono); letter-spacing: 0.08em; }
  .filterbar input[type="number"] { width: 68px; }
  .filterbar select { width: auto; }
  .filterbar .count { color: var(--muted); font-size: 12px; white-space: nowrap; }
  .filterbar .error { margin: 0; }
  .brand { font-weight: 650; letter-spacing: 0.01em; margin-right: 6px; }
  .anchor { position: relative; min-width: 0; }
  header > .anchor:first-of-type { flex: 0 1 auto; }
  .docchip { display: flex; align-items: center; gap: 8px; max-width: 100%; min-width: 0; font-weight: 600; }
  .docchip small { color: var(--muted); font-weight: 400; font-size: 12px; white-space: nowrap; }
  .docchip svg { color: var(--muted); flex: none; }
  .doc { min-width: 0; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; } /* the name gives way first in a narrow window */

  .scrim { position: fixed; inset: 0; z-index: 20; }
  .pop {
    position: absolute;
    z-index: 21;
    top: calc(100% + 6px);
    left: 0;
    width: 300px;
    margin: 0;
    padding: 12px 14px 14px;
    background: var(--panel);
    border: 1px solid var(--line);
    border-radius: 12px;
    box-shadow: var(--float);
    max-height: calc(100dvh - 70px); /* a short window scrolls it */
    overflow-y: auto;
  }
  .pop.end { left: auto; right: 0; width: 236px; }
  .pop.sheet { width: min(400px, calc(100vw - 24px)); }
  .pop.sheet input { width: 100%; }
  .pop.help { left: auto; right: 0; width: min(360px, calc(100vw - 24px)); max-height: min(560px, calc(100vh - 170px)); overflow-y: auto; font-size: 12.5px; }
  .help h3 { margin: 14px 0 0; font-size: 11px; font-weight: 600; text-transform: uppercase; letter-spacing: 0.06em; color: var(--faint); }
  .help dl { margin: 0; }
  .help .links { display: flex; flex-wrap: wrap; gap: 4px 14px; margin: 8px 0 0; }
  .help a { color: inherit; }
  .help dt { font-weight: 600; margin-top: 6px; }
  .help dd { margin: 1px 0 0; color: var(--muted); }
  .tour {
    position: absolute;
    z-index: 22;
    left: 50%;
    bottom: 56px;
    transform: translateX(-50%);
    width: min(420px, calc(100% - 24px));
    box-sizing: border-box;
    background: var(--panel);
    border: 1px solid color-mix(in srgb, var(--accent) 50%, var(--line));
    border-radius: 11px;
    padding: 12px 14px;
    font-size: 12.5px;
    box-shadow: var(--float);
  }
  .tour span { float: right; color: var(--faint); font-size: 12px; }
  .tour p { margin: 4px 0 10px; color: var(--muted); line-height: 1.45; }
  kbd { font: 11px var(--mono); padding: 1px 5px; border: 1px solid var(--line); border-radius: 4px; color: var(--muted); }

  .label { display: block; margin: 10px 0 5px; color: var(--muted); font-size: 12px; }
  .label:first-child { margin-top: 0; }
  .label.rule { margin-top: 14px; padding-top: 12px; border-top: 1px solid var(--line); }
  .row { display: flex; align-items: center; gap: 8px; margin-top: 8px; }
  .row.first { margin-top: 0; }
  .hint { margin: 8px 0 0; color: var(--faint); font-size: 11.5px; }
  .hint.warn { color: var(--amber); }
  output.fold { color: var(--muted); font-size: 12px; align-self: center; }
  .okline { margin-left: auto; color: var(--green); font-size: 12px; font-weight: 600; text-align: right; }
  .okline.bad { color: var(--red); font-weight: 400; }
  .error { margin: 8px 0 0; color: var(--red); font-size: 12px; }
  .examples { display: grid; gap: 5px; }
  .files { margin-top: 12px; color: var(--muted); font-size: 12px; }
  .files summary { cursor: pointer; }
  .files dl { margin: 6px 0 0; }
  .files dt { color: var(--ink); font-weight: 600; margin-top: 6px; }
  .files dt small { color: var(--faint); font: 11px var(--mono); }
  .files dd { margin: 2px 0 0; }
  .examples button { display: flex; justify-content: space-between; align-items: baseline; text-align: left; }
  .examples small { color: var(--faint); font-family: var(--mono); font-size: 11px; }

  .seg { display: flex; }
  .seg button { flex: 1; border-radius: 0; margin-left: -1px; padding-inline: 4px; color: var(--muted); white-space: nowrap; }
  .seg button:first-child { border-radius: 7px 0 0 7px; margin-left: 0; }
  .seg button:last-child { border-radius: 0 7px 7px 0; }
  .seg button.on { color: var(--ink); position: relative; z-index: 1; }
  .seg.shape button { display: grid; justify-items: center; gap: 3px; padding-block: 6px; font-size: 12px; }
  .seg.shape svg { width: 48px; height: 20px; }
  .seg.shape :is(.disks, text) { stroke: none; }
  .seg.shape :is(.disks, .inside) { fill: currentColor; }
  .seg.shape :is(.rings, .line) { fill: none; stroke: currentColor; stroke-width: 1.4; }
  .seg.shape text { fill: currentColor; font: 600 8.5px sans-serif; text-anchor: middle; dominant-baseline: central; }
  .seg.shape text.inside { fill: var(--panel); }
  .swatches { display: flex; align-items: center; gap: 6px; }
  .swatches button:not(.link) { width: 22px; height: 22px; padding: 0; border-radius: 50%; border: 1.5px solid color-mix(in srgb, var(--ink) 25%, transparent); }
  .swatches .link { margin-left: 6px; }

  aside {
    grid-area: panel;
    overflow-y: auto;
    border-left: 1px solid var(--line);
    padding: 0 14px 14px;
  }
  section { padding: 12px 0 14px; border-bottom: 1px solid var(--line); }
  section:last-child { border-bottom: 0; }
  /* The side panel holds what the tool in hand works with, under headings in its color. */
  .guide { margin: 0; font-size: 12.5px; }
  .guide dt { font-weight: 600; }
  .guide dd { margin: 1px 0 9px; color: var(--muted); line-height: 1.4; }
  h2 { margin: 0 0 8px; font-size: 11px; font-weight: 600; letter-spacing: 0.07em; text-transform: uppercase; color: var(--muted); }
  .fileline { display: flex; flex-wrap: wrap; align-items: baseline; gap: 4px 8px; margin-bottom: 8px; font-size: 12.5px; }
  .fileline b { font-family: var(--mono); font-weight: 600; overflow-wrap: anywhere; }
  .fileline span { color: var(--muted); }
  .values { margin-top: 8px; }
  .layers details { border: 1px solid var(--line); border-radius: 9px; padding: 0 10px; margin-top: 6px; }
  .layers details[open] { padding-bottom: 10px; }
  .layers summary { display: flex; align-items: center; gap: 8px; padding: 7px 0; cursor: pointer; font-weight: 600; list-style: none; }
  .layers summary svg { flex: none; width: 20px; height: 20px; color: var(--muted); fill: none; stroke: currentColor; stroke-width: 1.5; stroke-linecap: round; }
  .layers summary svg :is(.solid, text) { fill: currentColor; stroke: none; }
  .layers summary svg text { font: 700 13px sans-serif; text-anchor: middle; dominant-baseline: central; }
  .layers summary svg text.small { font-size: 9.5px; }
  .layers summary span { margin-left: auto; color: var(--faint); font-weight: 400; font-size: 12px; }
  .ctl { display: flex; align-items: center; gap: 10px; margin-top: 8px; font-size: 12.5px; color: var(--muted); }
  .ctl > span { flex: none; width: 84px; }
  .ctl > .seg, .ctl > select, .ctl input[type="range"] { flex: 1; min-width: 0; }
  .ctl output { width: 40px; text-align: right; font-family: var(--mono); font-size: 12px; }
  .ctl input[type="number"] { width: 80px; }
  .layout .ctl:first-of-type { margin-top: 0; }
  .layout .row button { flex: 1; padding-inline: 4px; }

  .stage {
    grid-area: stage;
    position: relative;
    min-width: 0;
    min-height: 0;
    overflow: hidden;
    background-color: var(--canvas);
  }
  .stage.dots { background-image: radial-gradient(var(--grid) 1px, transparent 1px); background-size: 22px 22px; }
  .stage.drop { outline: 2px dashed var(--accent); outline-offset: -8px; }
  canvas { position: absolute; inset: 0; width: 100%; height: 100%; cursor: grab; touch-action: none; }
  canvas.over { cursor: pointer; }
  canvas.panning { cursor: grabbing; }
  svg.link { position: absolute; inset: 0; width: 100%; height: 100%; pointer-events: none; stroke: var(--accent); stroke-width: 2.5; stroke-dasharray: 6 5; }
  .warncard .link { margin-top: 9px; font-size: 12px; color: var(--muted); }
  .box { position: absolute; border: 1px solid var(--accent); background: color-mix(in srgb, var(--accent) 12%, transparent); pointer-events: none; }

  .rail, .selbar, .chip, .zoom { background: var(--panel); border: 1px solid var(--line); box-shadow: var(--float); }
  .rail { position: absolute; left: 12px; top: 12px; display: grid; gap: 2px; padding: 3px; border-radius: 10px; }
  /* Neutral icons with their names; the one accent marks the tool in hand. */
  .rail button { display: flex; align-items: center; gap: 8px; height: 36px; padding: 0 10px 0 8px; border-color: transparent; background: none; color: var(--muted); font-size: 12.5px; }
  .rail button svg { width: 20px; height: 20px; }
  .rail button:hover { background: color-mix(in srgb, var(--accent) 10%, transparent); }
  .rail button.on { border-color: var(--accent); background: color-mix(in srgb, var(--accent) 16%, transparent); color: var(--accent); font-weight: 600; }
  .toolhint { position: absolute; left: 116px; top: 12px; right: 270px; margin: 0; padding: 7px 0; color: var(--faint); font-size: 12px; pointer-events: none; }
  .toolhint b { color: var(--accent); font-weight: 600; margin-right: 4px; }

  .selbar { position: absolute; z-index: 2; display: grid; gap: 6px; padding: 5px; border-radius: 10px; width: max-content; }
  .selbar.away { visibility: hidden; }
  .selbar .line { display: flex; align-items: center; gap: 5px; }
  .selbar button:not(.link), .selbar select { height: 28px; padding-block: 0; }
  .selbar .seg button { flex: none; padding-inline: 9px; }
  .selbar select { width: 124px; }
  .selbar .piece { flex: 1; min-width: 200px; height: 28px; font: 12px var(--mono); }
  .selbar b.selection { padding: 0 6px; }
  .selbar .count { color: var(--muted); font-size: 12px; padding: 0 4px; white-space: nowrap; }
  .selbar .sep { width: 1px; height: 18px; background: var(--line); margin: 0 3px; }
  .selbar .swatches { padding: 3px 6px 4px; }
  .selbar .swatches button:not(.link) { height: 22px; } /* round, not the bar's button height */
  .selbar button.icon { width: 28px; }

  .notes { position: absolute; top: 14px; left: 50%; transform: translateX(-50%); display: grid; gap: 6px; justify-items: center; max-width: min(520px, calc(100% - 140px)); pointer-events: none; }
  .notes > * { margin: 0; padding: 7px 13px; background: var(--panel); border: 1px solid var(--line); border-radius: 8px; box-shadow: var(--float); }
  .notes .error { border-color: color-mix(in srgb, var(--red) 50%, var(--line)); }
  .busy { display: flex; align-items: center; gap: 9px; }
  .spinner {
    width: 13px; height: 13px; border-radius: 50%;
    border: 2px solid var(--line); border-top-color: var(--accent);
    animation: spin 0.8s linear infinite;
  }
  @keyframes spin { to { transform: rotate(360deg); } }
  @media (prefers-reduced-motion: reduce) { .spinner { animation: none; } }

  .landing { position: absolute; inset: 0; display: flex; align-items: center; justify-content: center; padding: 20px; }
  .landing.nomatch { z-index: 4; background: var(--canvas); }
  .landing .card {
    width: min(480px, 100%);
    border: 1.5px dashed color-mix(in srgb, var(--accent) 55%, var(--line));
    border-radius: 14px;
    padding: 26px;
    text-align: center;
    background: color-mix(in srgb, var(--panel) 85%, transparent);
  }
  .landing h3 { margin: 0 0 4px; font-size: 16px; font-weight: 600; }
  .landing p { margin: 0 0 14px; color: var(--muted); font-size: 12.5px; }
  .landing .try { margin: 14px 0 0; display: flex; gap: 10px; justify-content: center; flex-wrap: wrap; }
  .warncard {
    position: absolute;
    right: 14px;
    top: 14px;
    width: 236px;
    background: var(--panel);
    border: 1px solid color-mix(in srgb, var(--red) 50%, var(--line));
    border-radius: 11px;
    padding: 12px 14px;
    font-size: 12.5px;
    box-shadow: var(--float);
  }
  .warncard b { color: var(--red); }
  .warncard p { margin: 3px 0 10px; color: var(--muted); font-size: 12px; line-height: 1.45; }
  .warncard .row button { flex: 1; }
  .readout {
    position: absolute; bottom: 14px; left: 50%; transform: translateX(-50%);
    background: var(--panel); border: 1px solid var(--line); border-radius: 8px; padding: 5px 11px;
    font-family: var(--mono); font-size: 12px; pointer-events: none; box-shadow: var(--float);
  }

  .corner { position: absolute; left: 12px; bottom: 12px; display: grid; gap: 6px; justify-items: start; max-width: calc(50% - 20px); pointer-events: none; }
  .corner.end { left: auto; right: 12px; display: flex; align-items: center; max-width: none; pointer-events: auto; }
  .chip { display: inline-flex; flex-wrap: wrap; align-items: center; gap: 5px 11px; padding: 5px 10px; border-radius: 8px; color: var(--muted); font-size: 11.5px; }
  .chip i { width: 9px; height: 9px; border-radius: 50%; flex: none; }
  .chip span { display: inline-flex; align-items: center; gap: 5px; }
  .chip i.ramp { width: 110px; height: 8px; border-radius: 4px; }
  .verdict { gap: 7px; font-size: 12px; font-weight: 600; pointer-events: auto; }
  .verdict i { background: currentColor; }
  .verdict.warn { color: var(--amber); }
  .verdict.bad { color: var(--red); }
  @media (max-width: 700px) {
    header .word, .rail .word { display: none; }
  }
  .zoom { display: flex; border-radius: 8px; }
  .zoom button { border: 0; background: none; min-width: 30px; height: 30px; padding: 0 6px; color: var(--muted); }
  .zoom output { display: grid; place-items: center; min-width: 46px; color: var(--muted); font: 12px var(--mono); }
  .zoom .fit { border-left: 1px solid var(--line); border-radius: 0; font-size: 12px; }
  .zoom .goto { width: 64px; border: 0; border-left: 1px solid var(--line); background: none; padding: 0 6px; color: inherit; font-size: 12px; }

  .app.viewer { grid-template: "stage" 1fr / 1fr; }
  .app.viewer > :is(header, .strip, aside) { display: none; }
  @media (max-width: 1100px) {
    .brand, .toolhint { display: none; }
  }
  .fold { display: none; }
  @media (max-width: 760px) {
    .fold { position: sticky; top: 0; z-index: 1; display: flex; align-items: center; justify-content: center; gap: 6px; width: calc(100% + 28px); margin-inline: -14px; height: 32px; border: 0; border-bottom: 1px solid var(--line); border-radius: 0; background: var(--panel); color: var(--muted); font-size: 12px; }
    .fold svg { width: 14px; height: 14px; fill: none; stroke: currentColor; stroke-width: 1.6; stroke-linecap: round; stroke-linejoin: round; }
    .app.shut:not(.viewer) { grid-template-rows: auto auto 1fr auto; }
    .app.shut aside { padding-bottom: 0; overflow: hidden; }
    .app.shut aside > :not(.fold) { display: none; }
    /* The legend sits above the zoom buttons, not beside them: each has the width of the screen. */
    .corner:not(.end) { bottom: 52px; max-width: calc(100% - 24px); }
    .app:not(.viewer) { grid-template: "head" auto "strip" auto "stage" 1fr "panel" minmax(0, 38%) / minmax(0, 1fr); }
    aside { border-left: 0; border-top: 1px solid var(--line); }
    header .ghost { padding-inline: 6px; }
    .docchip small { display: none; } /* room for the name */
    /* A menu takes the screen's width, not its button's place: one hung from a button would run off the edge. */
    .pop, .pop.end, .pop.sheet, .pop.help { position: fixed; inset: 8px 8px auto; width: auto; max-height: calc(100dvh - 16px); }
    .pop.help { inset: auto 8px 8px; }
    .strip input { min-width: 0; width: 100%; }
    .selbar { box-sizing: border-box; max-width: calc(100% - 68px); } /* beside the tool rail, wrapping onto more lines */
    .selbar .line { flex-wrap: wrap; }
    .selbar .piece { min-width: 0; }
  }
  /* A phone held upright: the name gets a line of its own above the buttons. */
  @media (max-width: 520px) {
    /* The name shares its line with Help and the theme; the file and scene buttons take the next, Export at its end. */
    header > .anchor:first-of-type { flex: 1 0 calc(100% - 84px); }
    header > * { order: 2; }
    header > :is(.anchor:first-of-type, .anchor:has([aria-label="Help"]), [aria-label="Switch theme"]) { order: 1; }
    header > .anchor:has(.primary) { margin-left: auto; }
    header > :is(.pager, .filterbar) { order: 3; }
    .docchip small { display: inline; }
    /* The fields say what they are for themselves: the labels' column goes to the letters. */
    .strip { grid-template-columns: 1fr; }
    .strip label { display: none; }
    .strip .okline { grid-column: 1; }
    /* The browser's own bars leave little height: the drawing gets more of it, and the tools fit beside it. */
    .app:not(.viewer) { grid-template-rows: auto auto 1fr minmax(0, 32%); }
    .rail button { width: 38px; height: 38px; }
  }
  /* A phone on its side: sequence and structure share one line, the drawing gets the height. */
  @media (max-height: 500px) and (min-width: 761px) {
    .strip { grid-template-columns: auto 1fr auto 1fr; }
  }
  @media (pointer: coarse) {
    /* Smaller type makes a phone zoom the whole page in when a field is tapped. */
    .app :is(input[type="text"], input[type="number"], textarea, select) { font-size: 16px; }
    header .ghost { min-width: 36px; }
    .zoom .goto { width: 78px; }
  }
</style>
