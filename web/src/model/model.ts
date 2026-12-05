/**
 * The editor's state and every edit it allows (port of `rna_draw/gui/model`):
 * selecting, rigid moves of the selection, whole-drawing moves, undo.
 * Coordinates are engine space (y up). Never silent: every committed move is
 * re-checked by the engine's overlap checker at the drawing's own radius.
 */
import { Annotations } from "./annotations";
import { bondType, pairKey, resolvePairSymbol, type Bond } from "./pairs";
import { EXTERIOR, type ColumnSpec, type Coords, type Engine, type LayoutOptions, type LayoutResult, type Point, type Swing } from "../engine/core";

export type Pair = [number, number];

export type SelectionKind = "residue" | "pair" | "helix" | "motif" | "loop" | "all" | "range";
export type ScopeKey = "residue" | "pair" | "helix" | "loop" | "all";
export type Template = "radial" | "horizontal" | "vertical";

/** Outcome of a committed move. */
export interface Result {
  flagged: boolean;
  /** Nucleotides to mark as overlapping. */
  overlaps: number[];
}

/** One breadcrumb chip: a scope the selection could jump to. */
export interface Scope {
  key: ScopeKey;
  label: string;
  active: boolean;
}

/** One nudge, as a fraction of the node radius. */
const NUDGE_FRACTION = 0.25;
const TARGET_NODE_R = 10;
const UNDO_CAP = 100;
/** Below either size an arc exterior has nothing to compact. */
const COMPACT_MIN_DOMAINS = 2;
const COMPACT_MIN_NT = 60;

interface Snapshot {
  x: Float64Array;
  y: Float64Array;
  layout: LayoutResult;
  annotations: Annotations;
  structure: string;
  reactivity: EditorModel["reactivity"];
  /** Set on a step that changed the look. */
  look?: unknown;
}

export interface DrawnPair {
  i: number;
  j: number;
  kind: "nested" | "crossing";
  bond: Bond;
  /** A `PAIR_SYMBOLS` key. */
  symbol: string;
}

export class EditorModel {
  x: Float64Array = new Float64Array(0);
  y: Float64Array = new Float64Array(0);
  /** Every pair drawn as a rung, which the overlap check sees. */
  pairMap: Int32Array = new Int32Array(0);
  /**
   * The layout the drawing came from (engine, radius, pseudoknot connectors);
   * its coordinates are what `resetSelection` restores.
   */
  layout!: LayoutResult;
  flagged = false;
  overlaps: number[] = [];
  /** How many routed pseudoknot lines run through the drawing: possible after a move, or in a stored drawing. */
  staleLines = 0;
  /** Sequence, display settings, colors, highlights, pair symbols: undone with the coordinates. */
  annotations = new Annotations();
  /**
   * Loaded reactivity: one value per nucleotide, `NaN` where there is no
   * measurement. Display data only, so undo never drops it.
   */
  reactivity: { values: Float64Array; source: string } | null = null;

  /** Highlighted nucleotides and what they are. */
  /** How the page draws the model, beyond the document's settings: kept current by the page, stepped back by undo. */
  look: unknown;
  selected = new Set<number>();
  kind: SelectionKind | null = null;
  /** The rotatable helix slice `[start, end]`, and the loop center it turns about. */
  helix: Pair | null = null;
  pivot: Point | null = null;
  pair: Pair | null = null;
  /** The nucleotide the selection was widened from (none for a hand-picked set). */
  anchor: number | null = null;
  /** Rotation clamp: the helix direction at selection and the allowed deviation `[lo, hi]`. */
  clamp: Swing | null = null;

  /**
   * `pairMap` without pseudoknot pairs drawn as rungs: what helices and loops
   * are read from, so those nucleotides select and move as unpaired ones.
   */
  private nested: Int32Array = new Int32Array(0);
  private undoStack: Snapshot[] = [];
  private redoStack: Snapshot[] = [];

  constructor(private engine: Engine, public structure: string, layout: LayoutResult) {
    this.adopt(layout);
  }

  static fromStructure(engine: Engine, structure: string, options: LayoutOptions = {}, strandEnds: readonly number[] = []): EditorModel {
    const model = new EditorModel(engine, structure, engine.layout(structure, { nodeR: TARGET_NODE_R, ...options, strandEnds }));
    model.annotations.strandEnds = strandEnds;
    return model;
  }

  get nodeR(): number {
    return this.layout.nodeR;
  }

  /** Take over a fresh layout of the same structure: selection cleared, new baseline. */
  adopt(layout: LayoutResult): Result {
    this.layout = layout;
    this.x = layout.x.slice();
    this.y = layout.y.slice();
    this.pairMap = layout.pairMap;
    this.nested = layout.pairMap.slice();
    for (const [i, j] of layout.crossingPairs) {
      if (this.nested[i] === j) this.nested[i] = this.nested[j] = -1;
    }
    this.annotations.prunePairSymbols(this.pairMap);
    this.deselect();
    const overlaps = this.overlapIndices();
    this.staleLines = this.countStaleLines();
    this.flagged = layout.flagged || overlaps.length > 0 || this.staleLines > 0;
    this.overlaps = overlaps;
    return this.result();
  }

  /**
   * Take over an edited molecule and its layout. Nucleotide `i` of the old
   * one is now `map[i]` (-1: deleted); colors, highlights, pair symbols and
   * data follow their nucleotides, and those selected stay selected, so an
   * edit can be repeated.
   */
  restructure(structure: string, layout: LayoutResult, map: Int32Array): Result {
    const kept = [...this.selected].map((i) => map[i]).filter((i) => i >= 0);
    this.structure = structure;
    this.annotations.remap(map);
    if (this.reactivity) {
      const values = new Float64Array(structure.length).fill(NaN);
      map.forEach((to, from) => to >= 0 && (values[to] = this.reactivity!.values[from]));
      this.reactivity = { ...this.reactivity, values };
    }
    const outcome = this.adopt(layout);
    if (kept.length === 1) this.selectScope("residue", kept[0]);
    else this.selectIndices(kept);
    return outcome;
  }

  /** Run `change` (a layout taken over, a step through the history) and select again what was selected, if the pairing is as it was. */
  keepingSelection<T>(change: () => T): T {
    const { kind, anchor, helix, selected, pairMap } = this;
    const outcome = change();
    if (pairMap.length !== this.pairMap.length || pairMap.some((j, i) => j !== this.pairMap[i])) return outcome;
    // A helix picked to move or rotate, and a nucleotide picked on its own, have no anchor to select from again.
    if (helix) this.selectHelix(helix[0]);
    else if (kind === "residue" && anchor === null) this.selectResidue([...selected][0]);
    else if (kind && kind !== "range" && kind !== "motif") this.selectScope(kind, anchor);
    else if (selected.size) this.selectIndices(selected);
    return outcome;
  }

  relayout(options: LayoutOptions = {}): Result {
    return this.adopt(this.engine.layout(this.structure, { nodeR: TARGET_NODE_R, ...options, strandEnds: this.annotations.strandEnds }));
  }

  // -- selecting ------------------------------------------------------------

  deselect(): void {
    this.selected = new Set();
    this.kind = this.helix = this.pivot = this.pair = this.anchor = this.clamp = null;
  }

  /**
   * Select the innermost helix slice containing `index`, rotatable about its
   * parent loop. `whole` starts the slice at the base of that stacked helix
   * instead, so a move never pulls a helix apart in the middle.
   */
  selectHelix(index: number, whole = false): boolean {
    this.deselect();
    if (!this.inside(index)) return false;
    const partner = this.nested[index];
    const inner = partner === -1 ? this.engine.parentOpener(this.nested, index) : Math.min(index, partner);
    if (inner === EXTERIOR) return false;
    const start = whole ? Math.min(...this.stackedHelix(inner)) : inner;
    const end = this.nested[start];
    this.setSelection("helix", range(start, end));
    this.helix = [start, end];
    this.pivot = this.engine.loopCenter(this.coords, this.nested, this.engine.parentOpener(this.nested, start));
    this.armRotationClamp();
    return true;
  }

  selectResidue(index: number): boolean {
    this.deselect();
    if (!this.inside(index)) return false;
    this.setSelection("residue", [index]);
    return true;
  }

  /** Select the whole stacked helix a paired nucleotide is in, or the loop an unpaired one is on. */
  selectMotif(index: number): boolean {
    this.deselect();
    if (!this.inside(index)) return false;
    if (this.nested[index] !== -1) this.setSelection("motif", this.stackedHelix(index));
    else this.selectLoopOf(index, "motif");
    return true;
  }

  /** Select base pair `(i, j)`: both ends highlight, nothing rotates. */
  selectPair(i: number, j: number): boolean {
    const [lo, hi] = i < j ? [i, j] : [j, i];
    this.deselect();
    if (!this.inside(lo) || this.pairMap[lo] !== hi) return false;
    this.setSelection("pair", [lo, hi]);
    this.pair = [lo, hi];
    this.anchor = lo;
    return true;
  }

  /** Select a hand-picked set (box select); indices outside the structure are dropped. */
  selectIndices(indices: Iterable<number>): void {
    this.deselect();
    this.setSelection("range", [...indices].filter((i) => this.inside(i)));
  }

  /**
   * One click in the styling mode: a click outside the selection selects the
   * residue, a click inside widens it one step (residue or pair → helix or
   * loop → all), and an additive (Shift) click toggles the residue in a set.
   */
  clickSelect(index: number, additive = false): void {
    if (!this.inside(index)) return this.deselect();
    if (additive) return this.toggle(index);
    const kind = this.kind;
    if (kind === null || kind === "range" || !this.selected.has(index)) return this.selectScope("residue", index);
    if (kind === "residue" || kind === "pair") {
      return this.selectScope(this.nested[index] !== -1 ? "helix" : "loop", index);
    }
    if (kind === "helix" || kind === "loop") return this.selectScope("all", index);
    this.deselect();
  }

  /** Jump to breadcrumb scope `key` at `anchor` (default: the current anchor). */
  selectScope(key: ScopeKey, anchor = this.anchor): void {
    if (anchor === null) return;
    const paired = this.nested[anchor] !== -1;
    if ((key === "pair" || key === "helix") && !paired) return;
    if (key === "residue") this.selectResidue(anchor);
    else if (key === "pair") this.selectPair(anchor, this.nested[anchor]);
    else if (key === "helix") {
      const helix = this.stackedHelix(anchor);
      this.deselect();
      this.setSelection("helix", helix);
    } else if (key === "loop") {
      this.deselect();
      this.selectLoopOf(anchor, "loop");
    } else {
      this.deselect();
      this.setSelection("all", range(0, this.pairMap.length - 1));
    }
    this.anchor = this.kind === "pair" ? this.pair![0] : anchor;
  }

  /** The breadcrumb for the current selection, narrowest scope first. */
  scopePath(): Scope[] {
    const a = this.anchor;
    if (a === null) return [];
    const chip = (key: ScopeKey, label: string): Scope => ({ key, label, active: this.kind === key });
    const middle =
      this.nested[a] !== -1
        ? [chip("pair", "Pair"), chip("helix", "Helix")]
        : [chip("loop", this.loopLabel(a))];
    return [chip("residue", `Residue ${a + 1}`), ...middle, chip("all", "All")];
  }

  // -- moving the selection -------------------------------------------------

  /** Rotate the selected helix about its pivot (clamped), re-spacing its parent loop. */
  rotateSelection(angle: number, redistribute = true): Result {
    if (!this.helix || !this.pivot || !this.clamp) return this.result();
    const hinge = { start: this.helix[0], pivot: this.pivot, swing: this.clamp };
    return this.commit(this.engine.rotateHelix(this.coords, this.nested, hinge, angle, redistribute));
  }

  /** Shift the selected helix, with everything beyond it, leaving the rest where it is. */
  translateSelection(dx: number, dy: number): Result {
    if (!this.helix) return this.result();
    return this.commit(this.engine.translate(this.coords, range(...this.helix), [dx, dy]));
  }

  /**
   * Drag the selected helix, with everything beyond it, to `(dx, dy)` from
   * where it was in `from` (the drawing when the drag began). The loop bases
   * joining it to its neighbours follow, and it rests one step from another
   * piece it comes close to.
   */
  dragSelection(dx: number, dy: number, from: Coords): Result {
    if (!this.helix) return this.result();
    return this.commit(this.engine.moveBranch(from, this.nested, this.helix[0], [dx, dy], true));
  }

  /** Move one nucleotide to `(x, y)`. */
  moveResidue(index: number, x: number, y: number): Result {
    if (!this.inside(index)) return this.result();
    const nx = this.x.slice(), ny = this.y.slice();
    nx[index] = x;
    ny[index] = y;
    return this.commit([nx, ny]);
  }

  get nudgeStep(): number {
    return this.nodeR * NUDGE_FRACTION;
  }

  /** Translate every selected nucleotide by `(dx, dy)`. */
  nudgeSelection(dx: number, dy: number): Result {
    if (this.selected.size === 0) return this.result();
    return this.commit(this.engine.translate(this.coords, this.selected, [dx, dy]));
  }

  /** Only a helix at the 5′ or 3′ end can be mirrored without crossing the backbone. */
  get canFlip(): boolean {
    return this.kind === "helix" && this.helix !== null && (this.helix[0] === 0 || this.helix[1] === this.x.length - 1);
  }

  /** Mirror the selected helix slice across the axis from its pivot through its base. */
  flipSelection(): Result {
    if (!this.helix || !this.pivot) return this.result();
    return this.commit(this.engine.flipHelix(this.coords, this.nested, this.helix[0], this.pivot));
  }

  get canReset(): boolean {
    return this.selected.size > 0;
  }

  /** Put the selected nucleotides back where the layout placed them. */
  resetSelection(): Result {
    if (!this.canReset) return this.result();
    const nx = this.x.slice(), ny = this.y.slice();
    for (const i of this.selected) {
      nx[i] = this.layout.x[i];
      ny[i] = this.layout.y[i];
    }
    const result = this.commit([nx, ny]);
    if (this.kind === "helix" && this.helix && this.pivot) this.armRotationClamp();
    return result;
  }

  // -- moving the whole drawing ----------------------------------------------

  /** Mirror the drawing left to right. */
  flipDrawing(): Result {
    if (this.x.length === 0) return this.result();
    return this.commit(this.engine.flipDrawing(this.coords));
  }

  /** Scale the drawing about its centroid. */
  scaleSpacing(factor: number): Result {
    if (factor <= 0 || this.x.length === 0) return this.result();
    return this.commit(this.engine.scaleDrawing(this.coords, factor));
  }

  /** Rotate the drawing so its long axis lies horizontal, vertical, or as laid out ("radial"). */
  orientLayout(template: Template): Result {
    const target =
      template === "radial" ? this.engine.principalAngle([this.layout.x, this.layout.y]) : template === "horizontal" ? 0 : Math.PI / 2;
    if (target === null || this.x.length === 0) return this.result();
    return this.commit(this.engine.orientDrawing(this.coords, target));
  }

  /** Re-lay out with the exterior loop curled onto an arc, where that can help. */
  compactLayout(): Result {
    const tooSmall = this.x.length < COMPACT_MIN_NT || this.stemsOn(EXTERIOR) < COMPACT_MIN_DOMAINS;
    return tooSmall ? this.result() : this.relayout({ exterior: "arc" });
  }

  // -- pairs ------------------------------------------------------------------

  /** Every pair with both nucleotides selected, as `[lower, higher]`. */
  pairsInSelection(): Pair[] {
    const pairs: Pair[] = [];
    for (const i of [...this.selected].sort((a, b) => a - b)) {
      if (this.pairMap[i] > i && this.selected.has(this.pairMap[i])) pairs.push([i, this.pairMap[i]]);
    }
    return pairs;
  }

  /** Give `key` to every pair inside the selection (a selected pair is just that pair); returns how many. */
  setPairSymbolOnSelection(key: string): number {
    return this.pairsInSelection().filter(([i, j]) => this.annotations.setPairSymbol(this.pairMap, i, j, key)).length;
  }

  /** The pairs to draw (pseudoknot connectors included) with their composition and symbol. */
  drawnPairs(): DrawnPair[] {
    const { sequence, pairSymbols, view } = this.annotations;
    const crossing = new Map(this.layout.crossingPairs.map(([i, j]) => [pairKey(i, j), [Math.min(i, j), Math.max(i, j)]]));
    const pairs: [number, number, DrawnPair["kind"]][] = [];
    this.pairMap.forEach((j, i) => {
      if (j > i) pairs.push([i, j, crossing.delete(pairKey(i, j)) ? "crossing" : "nested"]);
    });
    for (const [i, j] of crossing.values()) pairs.push([i, j, "crossing"]);
    return pairs.map(([i, j, kind]) => {
      const bond = sequence === null ? "other" : bondType(sequence[i] ?? "", sequence[j] ?? "");
      return { i, j, kind, bond, symbol: resolvePairSymbol(bond, pairSymbols.get(pairKey(i, j)), view) };
    });
  }

  // -- undo -------------------------------------------------------------------

  /**
   * Load a reactivity file onto the drawing. Nothing changes if it is refused.
   *
   * @param source File name, kept for display and used in messages.
   * @returns The loader's warnings joined, "" when the load was clean.
   * @throws Error if the text cannot be read or does not fit this structure.
   */
  loadReactivity(text: string, source: string, columns: ColumnSpec = {}): string {
    const structure = { length: this.x.length, sequence: this.annotations.sequence };
    const { values, warnings } = this.engine.alignReactivity(text, structure, columns, source);
    this.reactivity = { values, source };
    return warnings.join("; ");
  }

  /** How much of the drawing the loaded reactivity covers and its range; null when none is loaded. */
  get reactivitySummary(): { source: string; covered: number; total: number; min: number; max: number } | null {
    if (!this.reactivity) return null;
    const measured = this.reactivity.values.filter((value) => !Number.isNaN(value));
    return {
      source: this.reactivity.source,
      covered: measured.length,
      total: this.x.length,
      min: measured.reduce((a, b) => Math.min(a, b), Infinity),
      max: measured.reduce((a, b) => Math.max(a, b), -Infinity),
    };
  }

  /** Record an undo point; call once per user gesture (a whole drag is one entry). */
  /** Record the state as a step to take back; `withLook` when the look is about to change. */
  pushUndo(withLook = false): void {
    this.undoStack.push(this.snapshot(withLook));
    if (this.undoStack.length > UNDO_CAP) this.undoStack.shift();
    this.redoStack = [];
  }

  /** The steps to take back and to redo, to hand to the model a drawing is opened in again. */
  get history(): unknown {
    return { undo: [...this.undoStack], redo: [...this.redoStack] };
  }

  set history(kept: unknown) {
    const { undo, redo } = kept as { undo: Snapshot[]; redo: Snapshot[] };
    [this.undoStack, this.redoStack] = [[...undo], [...redo]];
  }

  get canUndo(): boolean {
    return this.undoStack.length > 0;
  }

  get canRedo(): boolean {
    return this.redoStack.length > 0;
  }

  undo(): boolean {
    return this.step(this.undoStack, this.redoStack);
  }

  redo(): boolean {
    return this.step(this.redoStack, this.undoStack);
  }

  private step(from: Snapshot[], to: Snapshot[]): boolean {
    const state = from.pop();
    if (!state) return false;
    to.push(this.snapshot(state.look !== undefined));
    if (state.look !== undefined) this.look = state.look;
    this.annotations = state.annotations;
    // Data is display only, so undo keeps it, except across an edit of the molecule it was aligned to.
    if (state.structure.length !== this.structure.length) this.reactivity = state.reactivity;
    this.structure = state.structure;
    this.adopt(state.layout);
    this.commit([state.x, state.y]);
    return true;
  }

  private snapshot(withLook = false): Snapshot {
    return { x: this.x, y: this.y, layout: this.layout, annotations: this.annotations.clone(), structure: this.structure, reactivity: this.reactivity, look: withLook ? this.look : undefined };
  }

  // -- internals ---------------------------------------------------------------

  private get coords(): Coords {
    return [this.x, this.y];
  }

  private inside(index: number): boolean {
    return Number.isInteger(index) && index >= 0 && index < this.pairMap.length;
  }

  private result(): Result {
    return { flagged: this.flagged, overlaps: [...this.overlaps] };
  }

  private setSelection(kind: SelectionKind, indices: Iterable<number>): void {
    this.selected = new Set(indices);
    this.kind = kind;
  }

  private toggle(index: number): void {
    const picked = new Set(this.selected);
    if (!picked.delete(index)) picked.add(index);
    if (picked.size === 0) this.deselect();
    else if (picked.size === 1) this.selectScope("residue", [...picked][0]);
    else this.selectIndices(picked);
  }

  /** Both strands of the whole stacked helix that `index` pairs into. */
  private stackedHelix(index: number): number[] {
    const partner = this.nested[index];
    let [a, b] = index < partner ? [index, partner] : [partner, index];
    while (a - 1 >= 0 && b + 1 < this.nested.length && this.nested[a - 1] === b + 1) {
      a -= 1;
      b += 1;
    }
    const indices: number[] = [];
    for (; a < b && this.nested[a] === b; a++, b--) indices.push(a, b);
    return indices;
  }

  /** The ring of the loop an unpaired `index` is on. */
  private ringAround(index: number): number[] {
    return this.engine.loopRing(this.nested, this.engine.parentOpener(this.nested, index));
  }

  /** How many stems hang off the loop closed at `opener` (its closing pair not counted). */
  private stemsOn(opener: number): number {
    const ends = this.engine.loopRing(this.nested, opener).filter((i) => this.nested[i] !== -1).length;
    return (opener === EXTERIOR ? ends : ends - 2) / 2;
  }

  private loopLabel(index: number): string {
    const opener = this.engine.parentOpener(this.nested, index);
    if (opener === EXTERIOR) return "Exterior";
    return ["Hairpin", "Interior loop"][this.stemsOn(opener)] ?? "Junction";
  }

  /** Select the ring of the loop around `index`: its unpaired nucleotides and every stem end on it. */
  private selectLoopOf(index: number, kind: SelectionKind): void {
    this.setSelection(kind, this.ringAround(index));
  }

  /** Record the selected helix's direction and how far it may swing either way. */
  private armRotationClamp(): void {
    this.clamp = this.engine.swingLimits(this.coords, this.nested, this.helix![0], this.pivot!);
  }

  /** The nucleotide the engine names for each side of every overlap (a pair's or bond's 5′ one), sorted. */
  private overlapIndices(): number[] {
    if (this.x.length < 2) return [];
    const w = this.engine.witnesses(this.x, this.y, this.pairMap, this.nodeR);
    const hit = new Set<number>();
    for (let k = 0; k < w.length; k += 5) hit.add(w[k + 2]).add(w[k + 4]);
    return [...hit].sort((a, b) => a - b);
  }

  private countStaleLines(): number {
    return this.engine.dirtyLines(this.x, this.y, this.pairMap, this.nodeR, this.layout.routedLines);
  }

  /** Take new coordinates and re-check them: a move is never reported clean while it overlaps. */
  private commit([x, y]: Coords): Result {
    this.x = x;
    this.y = y;
    this.overlaps = this.overlapIndices();
    this.staleLines = this.countStaleLines();
    this.flagged = this.overlaps.length > 0 || this.staleLines > 0;
    return this.result();
  }
}

function range(start: number, end: number): number[] {
  return Array.from({ length: Math.max(0, end - start + 1) }, (_, k) => start + k);
}
