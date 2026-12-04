/**
 * Typed wrapper over the flat C ABI of the WASM layout engine
 * (`src/layout_core/bindings_wasm.cpp`). Runs in a worker in the app and
 * directly under Node in the tests.
 */
import { withStrands } from "../model/structure";

/** The part of the Emscripten module this wrapper uses. */
export interface RnaLayoutModule {
  cwrap(name: string, returns: string | null, args: string[]): (...args: unknown[]) => number;
  _malloc(bytes: number): number;
  _free(pointer: number): void;
  HEAPF64: Float64Array;
  HEAP32: Int32Array;
}

export const EXTERIORS = ["auto", "line", "arc", "circle"] as const;
export const DIAGRAMS = ["standard", "circle_plot", "arc_plot"] as const;
export const ORIENTATIONS = ["auto", "wide", "tall"] as const;
export const ENGINES = [
  "empty", "production", "fallback", "circle_plot", "arc_plot", "constructive", "pseudoknot",
] as const;

export type Exterior = (typeof EXTERIORS)[number];
export type Diagram = (typeof DIAGRAMS)[number];
export type Orientation = (typeof ORIENTATIONS)[number];

/** Per-stage wall-clock budgets in seconds; a negative value is unbounded. */
export interface Budgets {
  postpass: number;
  total: number;
  compaction: number;
  areaMin: number;
  pseudoknot: number;
}
export const DEFAULT_BUDGETS: Budgets = { postpass: 2, total: 6, compaction: 8, areaMin: 4, pseudoknot: 2 };
export const UNBOUNDED: Budgets = { postpass: -1, total: -1, compaction: -1, areaMin: -1, pseudoknot: -1 };

export interface LayoutOptions {
  nodeR?: number;
  exterior?: Exterior;
  diagram?: Diagram;
  orientation?: Orientation;
  /** Move one run of each pseudoknot stem next to its partner, drawn as a helix; otherwise a line joins the runs. */
  dockPseudoknots?: boolean;
  /** Distance across a pair as a multiple of the default. */
  helixWidth?: number;
  budgets?: Budgets;
  /** Last nucleotide of every strand but the final one; a blunt duplex end is then laid out as a pair. */
  strandEnds?: readonly number[];
}

/** A crossing pair drawn as a routed polyline: `points` is `x0, y0, x1, y1, ...`. */
export interface RoutedLine {
  i: number;
  j: number;
  points: Float64Array;
}

export interface LayoutResult {
  x: Float64Array;
  y: Float64Array;
  /** True when the drawing still has overlaps: never silent. */
  flagged: boolean;
  engine: (typeof ENGINES)[number];
  exteriorUsed: Exterior;
  diagram: Diagram;
  numOverlaps: number;
  nodeR: number;
  aspect: number;
  /** Partner of each nucleotide among the pairs drawn as rungs (pseudoknot pairs excluded), else -1. */
  pairMap: Int32Array;
  /** Pseudoknot pairs drawn as straight connectors, `[i, j]` each. */
  crossingPairs: [number, number][];
  routedLines: RoutedLine[];
  /** What it was laid out with; absent on a layout read from a file. */
  made?: Made;
}

/** The choices of the Layout panel that undo steps back with the layout they made. */
export type Made = Required<Pick<LayoutOptions, "exterior" | "orientation" | "dockPseudoknots" | "helixWidth">>;

/** A drawing's coordinates, engine space (y up). */
export type Coords = [Float64Array, Float64Array];
export type Point = [number, number];

/** How far a helix may turn: its direction when picked and the allowed deviation `[lo, hi]`, in radians. */
export interface Swing {
  ref: number;
  lo: number;
  hi: number;
}

/** A helix picked for turning: the 5′ end of its outermost pair, the pivot, and its swing. */
export interface Hinge {
  start: number;
  pivot: Point;
  swing: Swing;
}

/** The loop opener that stands for the exterior loop. */
export const EXTERIOR = -1;

/**
 * The hand edits of a drawing (`include/rna_layout/edit.hpp`). `pairMap` is
 * the nested one (pseudoknot pairs removed); every edit returns new arrays.
 */
export interface Edits {
  /** The 5′ index of the innermost pair around `index` (around its pair when paired), or `EXTERIOR`. */
  parentOpener(pairMap: Int32Array, index: number): number;
  /** The loop closed at `opener`: closing pair, unpaired nucleotides and both ends of each child stem, in order. */
  loopRing(pairMap: Int32Array, opener: number): number[];
  /** The point a helix on the loop closed at `opener` turns about. */
  loopCenter(at: Coords, pairMap: Int32Array, opener: number): Point;
  swingLimits(at: Coords, pairMap: Int32Array, start: number, pivot: Point): Swing;
  /** Turn a helix about its pivot, within its swing; `respace` keeps its loop round. */
  rotateHelix(at: Coords, pairMap: Int32Array, hinge: Hinge, angle: number, respace: boolean): Coords;
  /** Mirror a helix across the line from the pivot through its base. */
  flipHelix(at: Coords, pairMap: Int32Array, start: number, pivot: Point): Coords;
  /** Move a helix with everything beyond it; its connectors follow, and `snap` rests it one step from a neighbour. */
  moveBranch(at: Coords, pairMap: Int32Array, start: number, offset: Point, snap: boolean): Coords;
  translate(at: Coords, indices: Iterable<number>, offset: Point): Coords;
  /** Mirror the drawing left to right. */
  flipDrawing(at: Coords): Coords;
  /** Scale the drawing about its centroid. */
  scaleDrawing(at: Coords, factor: number): Coords;
  /** Angle of the drawing's long axis in `[0, pi)`, or null when it has none. */
  principalAngle(at: Coords): number | null;
  /** Turn the drawing so its long axis lies at `target`. */
  orientDrawing(at: Coords, target: number): Coords;
}

/** A structure as read from text; `name` and `sequence` are absent when the text has none. */
export interface StructureInput {
  name?: string;
  sequence?: string;
  /** Without the strand separators (`+`, `&`), as is `sequence`. */
  structure: string;
  /** Last nucleotide of every strand but the final one. */
  strandEnds: number[];
}

/** Column roles and reading choices of a reactivity file; a missing field is sniffed. Columns are 0-based or header names. */
export interface ColumnSpec {
  index?: number | string;
  value?: number | string;
  error?: number | string;
  seq?: number | string;
  /** A separator, or `"whitespace"`. */
  delimiter?: string;
  hasHeader?: boolean;
  /** Number of the file's first nucleotide: 0 or 1. */
  base?: number;
}

/** A reactivity file as read, keyed by its own indices (line order from 0 when `implicitIndex`). Missing is `NaN`. */
export interface ReactivityData {
  values: Map<number, number>;
  /** Standard errors, for rows that have one. */
  errors: Map<number, number>;
  letters: Map<number, string>;
  /** What the reader decided: columns by position, and the base when the file alone proves it. */
  resolved: ColumnSpec;
  /** True for a single-column file read in line order. */
  implicitIndex: boolean;
  warnings: string[];
}

/** A reactivity file fitted to one structure. */
export interface Alignment {
  /** One value per nucleotide, `NaN` where there is no measurement. */
  values: Float64Array;
  warnings: string[];
}

export interface Engine extends Edits {
  layout(structure: string, options?: LayoutOptions): LayoutResult;
  /**
   * Reads structure text: by the extension of `filename` (`.ct`, `.bpseq`, anything
   * else as dot-bracket / FASTA), or as dot-bracket / FASTA only without one.
   *
   * @throws Error saying what is wrong with the text.
   */
  parseStructure(text: string, filename?: string): StructureInput;
  /**
   * `pairMap[i]` = partner of `i`, or -1. Every bracket family (`()[]{}<>`, `Aa`..`Zz`) pairs within itself.
   *
   * @throws Error naming the position of an unmatched bracket or a foreign character.
   */
  pairMap(structure: string): Int32Array;
  /**
   * Reads a reactivity (SHAPE/DMS) table, still in the file's own numbering (`reactivity_io.hpp`).
   *
   * @param source Name shown in error messages.
   * @throws Error saying what in the text cannot be understood.
   */
  parseReactivity(text: string, columns?: ColumnSpec, source?: string): ReactivityData;
  /**
   * Reads a reactivity table and fits it to a structure. A value reaches a nucleotide only through an index
   * column, or by line order with an exact length match; a file that does not fit is refused, never
   * truncated, padded or re-based by guess. The indices are cross-checked only when the file has a letter
   * column and the structure a `sequence`.
   *
   * @throws Error saying what cannot be understood or does not fit.
   */
  alignReactivity(text: string, structure: { length: number; sequence?: string | null }, columns?: ColumnSpec, source?: string): Alignment;
  /**
   * The overlaps of a drawing at radius `nodeR` (at most `MAX_WITNESSES`), five
   * numbers each: overlap kind, then kind and index of both primitives. A
   * primitive is the backbone segment `index..index+1` (`BACKBONE`), the
   * nucleotide `index` (`NUCLEOTIDE`) or the pair `index..partner` (`PAIR`).
   */
  witnesses(x: Float64Array, y: Float64Array, pairMap: Int32Array, nodeR: number): Int32Array;
  /** How many of `lines` overlap the drawing or an earlier line (stale after an edit, or stored that way). */
  dirtyLines(x: Float64Array, y: Float64Array, pairMap: Int32Array, nodeR: number, lines: RoutedLine[]): number;
  /** Nucleotides touched by an overlap witness (for halos); empty when clean. */
  overlappingNucleotides(x: Float64Array, y: Float64Array, pairMap: Int32Array, nodeR: number): number[];
}

export const BACKBONE = 0;
export const NUCLEOTIDE = 1;
export const PAIR = 2;

const META = 11;
const REACTIVITY_ROLES = ["index", "value", "error", "seq"] as const;
/** Ints of `rl_reactivity_table`'s `out_resolved`. */
const RESOLVED = 8;
const MAX_WITNESSES = 4096;
const NUMBER = "number";
/** What a hand-edit entry point returns on bad input (`rl_edit_failed`). */
const EDIT_FAILED = -2;

/** Copies an array onto the module heap (or reserves `source` slots) and returns the pointer. */
interface Heap {
  doubles(source: ArrayLike<number> | number): number;
  ints(source: ArrayLike<number> | number): number;
  /** `text` as a C string. Not through `cwrap`: that copies onto the stack, which a large file overflows. */
  text(text: string): number;
}

export function createEngine(M: RnaLayoutModule): Engine {
  const guaranteed = M.cwrap("rl_layout_guaranteed", NUMBER, ["string", ...Array(14).fill(NUMBER)]);
  const report = M.cwrap("rl_check_overlaps_report", NUMBER, Array(10).fill(NUMBER));
  const routedCheck = M.cwrap("rl_check_routed_lines", NUMBER, Array(11).fill(NUMBER));
  const lastPairMap = M.cwrap("rl_last_pair_map", NUMBER, [NUMBER, NUMBER]);
  const crossingPairs = M.cwrap("rl_last_crossing_pairs", NUMBER, [NUMBER, NUMBER]);
  const crossingLines = M.cwrap("rl_last_crossing_lines", NUMBER, Array(4).fill(NUMBER));
  const lastError = M.cwrap("rl_last_error", "string", []) as unknown as () => string;

  function readCrossings(meta: Int32Array): Pick<LayoutResult, "crossingPairs" | "routedLines"> {
    const [nPairs, nLines, nPoints] = [meta[8], meta[9], meta[10]];
    const pp = M._malloc(8 * Math.max(nPairs, 1));
    crossingPairs(pp, nPairs);
    const flat = new Int32Array(M.HEAP32.buffer, pp, 2 * nPairs).slice();
    M._free(pp);
    const pairs: [number, number][] = [];
    for (let k = 0; k < nPairs; k++) pairs.push([flat[2 * k], flat[2 * k + 1]]);

    const pl = M._malloc(12 * Math.max(nLines, 1));
    const pv = M._malloc(16 * Math.max(nPoints, 1));
    const rc = crossingLines(pl, pv, nLines, nPoints);
    const heads = new Int32Array(M.HEAP32.buffer, pl, 3 * nLines).slice();
    const verts = new Float64Array(M.HEAPF64.buffer, pv, 2 * nPoints).slice();
    M._free(pl);
    M._free(pv);
    if (rc < 0) throw new Error(lastError());
    const lines: RoutedLine[] = [];
    for (let k = 0, at = 0; k < nLines; k++) {
      const count = heads[3 * k + 2];
      lines.push({ i: heads[3 * k], j: heads[3 * k + 1], points: verts.slice(2 * at, 2 * (at + count)) });
      at += count;
    }
    return { crossingPairs: pairs, routedLines: lines };
  }

  /** Buffers on the module heap for one call, freed together. */
  function withHeap<T>(run: (heap: Heap) => T): T {
    const taken: number[] = [];
    const take = (bytes: number, length: number) => {
      const pointer = M._malloc(bytes * Math.max(length, 1));
      taken.push(pointer);
      return pointer;
    };
    try {
      return run({
        doubles(source) {
          const pointer = take(8, typeof source === "number" ? source : source.length);
          if (typeof source !== "number") M.HEAPF64.set(source, pointer / 8);
          return pointer;
        },
        ints(source) {
          const pointer = take(4, typeof source === "number" ? source : source.length);
          if (typeof source !== "number") M.HEAP32.set(source, pointer / 4);
          return pointer;
        },
        text(text) {
          const bytes = new TextEncoder().encode(text);
          const pointer = take(1, bytes.length + 1);
          const heap = new Uint8Array(M.HEAP32.buffer, pointer, bytes.length + 1);
          heap.set(bytes);
          heap[bytes.length] = 0;
          return pointer;
        },
      });
    } finally {
      taken.forEach((pointer) => M._free(pointer));
    }
  }
  const checked = (code: number): number => {
    if (code === EDIT_FAILED) throw new Error(lastError());
    return code;
  };
  const entries = new Map<string, (...args: unknown[]) => number>();
  const entry = (name: string, args: number) => {
    if (!entries.has(name)) entries.set(name, M.cwrap(name, NUMBER, Array(args).fill(NUMBER)));
    return entries.get(name)!;
  };
  /** Run an in-place entry point on a copy of `at`; `rest` builds the arguments after `x, y`. */
  function edited([x, y]: Coords, name: string, rest: (heap: Heap) => number[]): Coords {
    const n = x.length;
    if (n === 0) return [x.slice(), y.slice()];
    return withHeap((heap) => {
      const px = heap.doubles(x), py = heap.doubles(y);
      const args = rest(heap);
      checked(entry(name, 2 + args.length)(px, py, ...args));
      return [new Float64Array(M.HEAPF64.buffer, px, n).slice(), new Float64Array(M.HEAPF64.buffer, py, n).slice()];
    });
  }
  /** Run a query that writes `count` doubles. */
  function measured(count: number, call: (heap: Heap, out: number) => number): { code: number; values: Float64Array } {
    return withHeap((heap) => {
      const out = heap.doubles(count);
      const code = checked(call(heap, out));
      return { code, values: new Float64Array(M.HEAPF64.buffer, out, count).slice() };
    });
  }

  const edits: Edits = {
    parentOpener: (pairMap, index) =>
      withHeap((heap) => checked(entry("rl_parent_opener", 3)(heap.ints(pairMap), pairMap.length, index))),
    loopRing: (pairMap, opener) =>
      withHeap((heap) => {
        const out = heap.ints(pairMap.length);
        const count = checked(entry("rl_loop_ring", 4)(heap.ints(pairMap), pairMap.length, opener, out));
        return [...new Int32Array(M.HEAP32.buffer, out, count)];
      }),
    loopCenter([x, y], pairMap, opener) {
      const call = entry("rl_loop_center", 6);
      const { values } = measured(2, (heap, out) => call(heap.doubles(x), heap.doubles(y), heap.ints(pairMap), x.length, opener, out));
      return [values[0], values[1]];
    },
    swingLimits([x, y], pairMap, start, pivot) {
      const call = entry("rl_swing_limits", 8);
      const { values } = measured(3, (heap, out) => call(heap.doubles(x), heap.doubles(y), heap.ints(pairMap), x.length, start, ...pivot, out));
      return { ref: values[0], lo: values[1], hi: values[2] };
    },
    rotateHelix: (at, pairMap, { start, pivot, swing }, angle, respace) =>
      edited(at, "rl_rotate_helix", (heap) => [
        heap.ints(pairMap), pairMap.length, start, ...pivot, heap.doubles([swing.ref, swing.lo, swing.hi]), angle, respace ? 1 : 0,
      ]),
    flipHelix: (at, pairMap, start, pivot) =>
      edited(at, "rl_flip_helix", (heap) => [heap.ints(pairMap), pairMap.length, start, ...pivot]),
    moveBranch: (at, pairMap, start, offset, snap) =>
      edited(at, "rl_move_branch", (heap) => [heap.ints(pairMap), pairMap.length, start, ...offset, snap ? 1 : 0]),
    translate(at, indices, offset) {
      const list = [...indices];
      return edited(at, "rl_translate", (heap) => [at[0].length, heap.ints(list), list.length, ...offset]);
    },
    flipDrawing: (at) => edited(at, "rl_flip_drawing", () => [at[0].length]),
    scaleDrawing: (at, factor) => edited(at, "rl_scale_drawing", () => [at[0].length, factor]),
    principalAngle([x, y]) {
      if (x.length === 0) return null;
      const call = entry("rl_principal_angle", 4);
      const { code, values } = measured(1, (heap, out) => call(heap.doubles(x), heap.doubles(y), x.length, out));
      return code === 1 ? values[0] : null;
    },
    orientDrawing: (at, target) => edited(at, "rl_orient_drawing", () => [at[0].length, target]),
  };

  const parsedField = M.cwrap("rl_parsed_field", "string", [NUMBER]) as unknown as (field: number) => string;
  const reactivityText = M.cwrap("rl_reactivity_text", "string", [NUMBER]) as unknown as (which: number) => string;
  const linesOf = (text: string) => (text ? text.split("\n") : []);

  /** Read `text` as the engine's current reactivity table (`rl_parse_reactivity`); returns its row count. */
  function readReactivity(heap: Heap, text: string, columns: ColumnSpec, source: string): number {
    const choices: number[] = [];
    const names: number[] = [];
    for (const role of REACTIVITY_ROLES) {
      const column = columns[role];
      if (typeof column === "number" && !Number.isInteger(column)) {
        throw new Error(`column ${column} given for the ${role} role, but a column is a whole number or a header name`);
      }
      choices.push(column === undefined ? 0 : typeof column === "number" ? 1 : 2, typeof column === "number" ? column : 0);
      names.push(heap.text(typeof column === "string" ? column : ""));
    }
    names.push(heap.text(columns.delimiter ?? ""));
    choices.push(columns.hasHeader === undefined ? -1 : Number(columns.hasHeader), columns.base === undefined ? 0 : 1, columns.base ?? 0);
    return checked(entry("rl_parse_reactivity", 4)(heap.text(text), heap.text(source), heap.ints(choices), heap.ints(names)));
  }

  return {
    ...edits,
    parseStructure(text, filename = "") {
      withHeap((heap) => checked(entry("rl_parse_structure", 2)(heap.text(text), heap.text(filename))));
      const [name, sequence, structure] = [0, 1, 2].map(parsedField);
      const strandEnds = parsedField(3).split(" ").filter(Boolean).map(Number);
      return { ...(name && { name }), ...(sequence && { sequence }), structure, strandEnds };
    },
    pairMap: (structure) =>
      withHeap((heap) => {
        const out = heap.ints(structure.length);
        const length = checked(entry("rl_strict_pair_map", 2)(heap.text(structure), out));
        return new Int32Array(M.HEAP32.buffer, out, length).slice();
      }),
    parseReactivity: (text, columns = {}, source = "<string>") =>
      withHeap((heap) => {
        const count = readReactivity(heap, text, columns, source);
        const rows = heap.doubles(3 * count);
        const decided = heap.ints(RESOLVED);
        entry("rl_reactivity_table", 2)(rows, decided);
        const table = new Float64Array(M.HEAPF64.buffer, rows, 3 * count);
        const [index, value, error, seq, hasHeader, hasBase, base, lineOrder] = new Int32Array(M.HEAP32.buffer, decided, RESOLVED);
        const letters = reactivityText(0).split("\n");
        const resolved: ColumnSpec = columns.delimiter ? { delimiter: columns.delimiter } : {};
        [index, value, error, seq].forEach((column, k) => {
          if (column >= 0) resolved[REACTIVITY_ROLES[k]] = column;
        });
        if (hasHeader >= 0) resolved.hasHeader = hasHeader === 1;
        if (hasBase) resolved.base = base;
        const data: ReactivityData = {
          values: new Map(),
          errors: new Map(),
          letters: new Map(),
          resolved,
          implicitIndex: lineOrder === 1,
          warnings: linesOf(reactivityText(1)),
        };
        for (let k = 0; k < count; k++) {
          const [at, measured, deviation] = table.subarray(3 * k, 3 * k + 3);
          data.values.set(at, measured);
          if (!Number.isNaN(deviation)) data.errors.set(at, deviation);
          if (seq >= 0) data.letters.set(at, letters[k]);
        }
        return data;
      }),
    alignReactivity: (text, { length, sequence }, columns = {}, source = "<string>") =>
      withHeap((heap) => {
        readReactivity(heap, text, columns, source);
        const out = heap.doubles(length);
        checked(entry("rl_align_reactivity", 3)(length, heap.text(sequence ?? ""), out));
        return { values: new Float64Array(M.HEAPF64.buffer, out, length).slice(), warnings: linesOf(reactivityText(2)) };
      }),
    layout(structure, options = {}) {
      const n = structure.length;
      const b = options.budgets ?? DEFAULT_BUDGETS;
      const px = M._malloc(8 * Math.max(n, 1));
      const py = M._malloc(8 * Math.max(n, 1));
      const pm = M._malloc(4 * META);
      const rc = guaranteed(
        withStrands(structure, options.strandEnds ?? []),
        options.nodeR ?? 10,
        EXTERIORS.indexOf(options.exterior ?? "auto"),
        DIAGRAMS.indexOf(options.diagram ?? "standard"),
        ORIENTATIONS.indexOf(options.orientation ?? "auto"),
        options.dockPseudoknots ? 1 : 0,
        options.helixWidth ?? 1,
        b.postpass, b.total, b.compaction, b.areaMin, b.pseudoknot,
        px, py, pm,
      );
      const x = new Float64Array(M.HEAPF64.buffer, px, n).slice();
      const y = new Float64Array(M.HEAPF64.buffer, py, n).slice();
      const meta = new Int32Array(M.HEAP32.buffer, pm, META).slice();
      M._free(px);
      M._free(py);
      M._free(pm);
      if (rc < 0) throw new Error(lastError());
      const pp = M._malloc(4 * Math.max(n, 1));
      lastPairMap(pp, n);
      const pairMap = new Int32Array(M.HEAP32.buffer, pp, n).slice();
      M._free(pp);
      return {
        x,
        y,
        pairMap,
        flagged: meta[1] !== 0,
        engine: ENGINES[meta[2]],
        exteriorUsed: EXTERIORS[meta[3]],
        diagram: DIAGRAMS[meta[4]],
        numOverlaps: meta[5],
        nodeR: meta[6] / 1000,
        aspect: meta[7] / 1000,
        made: { exterior: options.exterior ?? "auto", orientation: options.orientation ?? "auto", dockPseudoknots: options.dockPseudoknots ?? false, helixWidth: options.helixWidth ?? 1 },
        ...readCrossings(meta),
      };
    },

    witnesses(x, y, pairMap, nodeR) {
      const n = x.length;
      const px = M._malloc(8 * n), py = M._malloc(8 * n), pp = M._malloc(4 * n);
      const po = M._malloc(4 * 5 * MAX_WITNESSES);
      M.HEAPF64.set(x, px / 8);
      M.HEAPF64.set(y, py / 8);
      M.HEAP32.set(pairMap, pp / 4);
      const total = report(px, py, pp, n, nodeR, 0.75 * nodeR, 0.75 * nodeR, 1e-6, po, MAX_WITNESSES);
      const w = new Int32Array(M.HEAP32.buffer, po, 5 * Math.max(0, Math.min(total, MAX_WITNESSES))).slice();
      [px, py, pp, po].forEach((p) => M._free(p));
      if (total < 0) throw new Error(lastError());
      return w;
    },

    dirtyLines(x, y, pairMap, nodeR, lines) {
      if (!lines.length) return 0;
      const n = x.length;
      const vertices = lines.reduce((sum, line) => sum + line.points.length / 2, 0);
      const px = M._malloc(8 * n), py = M._malloc(8 * n), pp = M._malloc(4 * n);
      const pl = M._malloc(12 * lines.length), pv = M._malloc(16 * vertices);
      M.HEAPF64.set(x, px / 8);
      M.HEAPF64.set(y, py / 8);
      M.HEAP32.set(pairMap, pp / 4);
      let at = pv / 8;
      lines.forEach((line, k) => {
        M.HEAP32.set([line.i, line.j, line.points.length / 2], pl / 4 + 3 * k);
        M.HEAPF64.set(line.points, at);
        at += line.points.length;
      });
      const dirty = routedCheck(px, py, pp, n, nodeR, 0.75 * nodeR, 0.75 * nodeR, 1e-6, pl, pv, lines.length);
      [px, py, pp, pl, pv].forEach((p) => M._free(p));
      if (dirty < 0) throw new Error(lastError());
      return dirty;
    },

    overlappingNucleotides(x, y, pairMap, nodeR) {
      const w = this.witnesses(x, y, pairMap, nodeR);
      const hit = new Set<number>();
      const add = (kind: number, index: number) => {
        hit.add(index);
        if (kind === BACKBONE && index + 1 < x.length) hit.add(index + 1);
        if (kind === PAIR && pairMap[index] >= 0) hit.add(pairMap[index]);
      };
      for (let k = 0; k < w.length; k += 5) {
        add(w[k + 1], w[k + 2]);
        add(w[k + 3], w[k + 4]);
      }
      return [...hit].sort((a, b) => a - b);
    },
  };
}

/**
 * Pseudoknot pairs of the structure that the layout could not draw without
 * an overlap and left out: in neither `pairMap`, `crossingPairs` nor
 * `routedLines`. A layout that dropped any is flagged.
 */
export function droppedPairs(structurePairMap: Int32Array, result: LayoutResult): [number, number][] {
  const drawn = new Set([...result.crossingPairs, ...result.routedLines.map((line) => [line.i, line.j])].map(([i]) => i));
  const dropped: [number, number][] = [];
  structurePairMap.forEach((j, i) => {
    if (j > i && result.pairMap[i] !== j && !drawn.has(i) && !drawn.has(j)) dropped.push([i, j]);
  });
  return dropped;
}

/**
 * A layout with everything a renderer shows beside it: pseudoknot pairs the layout left out are
 * added to its `crossingPairs`, and the nucleotides in an overlap are listed for their red rings.
 */
export function drawnLayout(engine: Engine, structure: string, options: LayoutOptions = {}): { result: LayoutResult; overlapping: number[] } {
  const result = engine.layout(structure, options);
  result.crossingPairs.push(...droppedPairs(engine.pairMap(structure), result));
  const checked = result.diagram === "standard" && result.numOverlaps > 0;
  return { result, overlapping: checked ? engine.overlappingNucleotides(result.x, result.y, result.pairMap, result.nodeR) : [] };
}
