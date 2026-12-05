// The TypeScript model must do what the Python `EditorModel` did: every case
// in `model_fixtures.json` (frozen from that model before the Qt editor was deleted)
// is a structure and a sequence of calls with the state Python had after each.
// After a deliberate change to the layout engine, `UPDATE_MODEL_FIXTURES=1 npx vitest run
// src/model/model.test.ts` re-records the positions; it fails if anything else moved.
import { readFileSync, writeFileSync } from "node:fs";
import { afterAll, beforeAll, describe, expect, it } from "vitest";
import { createEngine, UNBOUNDED, type Engine, type Exterior } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { DEFAULT_VIEW } from "./annotations";
import { openDocument, toDocument } from "./document";
import { EditorModel, type ScopeKey, type Template } from "./model";
import { numberLabels } from "./numbers";
import { pairKey, PAIR_SYMBOLS } from "./pairs";

const chainOf = (model: EditorModel) => ({ x: model.x, y: model.y, nodeR: model.nodeR, pairMap: model.layout.pairMap, strandEnds: model.annotations.strandEnds });

interface State {
  x: number[];
  y: number[];
  sequence: string | null;
  view: Record<string, unknown>;
  colors: [number, string][];
  highlights: { indices: number[]; color: string }[];
  pair_symbols: Record<string, string>;
  pairs_in_selection: [number, number][];
  pairs: [number, number, string, string, string][];
  numbers: [number, number, number, string][];
  flagged: boolean;
  overlaps: number[];
  engine: string;
  node_r: number;
  pair_map: number[];
  selected: number[];
  kind: string | null;
  helix: [number, number] | null;
  pivot: [number, number] | null;
  pair: [number, number] | null;
  anchor: number | null;
  clamp: [number | null, number, number];
  scope_path: [string, string, boolean][];
  can_flip: boolean;
  can_reset: boolean;
  can_undo: boolean;
  can_redo: boolean;
  nudge_step: number;
}
interface Step {
  call: string;
  args: unknown[];
  /** The state the call changed. */
  changed: Partial<State>;
}
interface Case {
  structure: string;
  sequence: string | null;
  start: State;
  steps: Step[];
  /** Saved documents with the state, note and re-saved document Python got from each. */
  documents: { document: any; state: State; note: string; resaved: any }[];
}

const FIXTURES = new URL("./model_fixtures.json", import.meta.url);
const UPDATE = process.env.UPDATE_MODEL_FIXTURES === "1";
const fixtures: { symbols: unknown[][]; cases: Record<string, Case> } = JSON.parse(readFileSync(FIXTURES, "utf8"));
const cases = fixtures.cases;
// Layout coordinates differ from native by libm drift (see `core.test.ts`); moves add none.
const TOLERANCE = 1e-6;

/** The interval `set_numbering` last set; the labels are a view of the model, not part of it. */
let numberInterval = 10;

function apply(model: EditorModel, call: string, args: any[]): void {
  const marks = model.annotations;
  const layout = (exterior: Exterior) => ({ exterior, budgets: UNBOUNDED });
  const calls: Record<string, () => unknown> = {
    select: () => model.selectHelix(args[0]),
    select_at: () =>
      args[1] === "residue" ? model.selectResidue(args[0]) : args[1] === "motif" ? model.selectMotif(args[0]) : model.selectHelix(args[0]),
    select_pair: () => model.selectPair(args[0], args[1]),
    select_indices: () => model.selectIndices(args[0]),
    click_select: () => model.clickSelect(args[0], args[1]),
    select_scope: () => model.selectScope(args[0] as ScopeKey),
    deselect: () => model.deselect(),
    rotate_selection: () => model.rotateSelection(args[0], args[1]),
    translate_selection: () => model.translateSelection(args[0], args[1]),
    move_residue: () => model.moveResidue(args[0], args[1], args[2]),
    flip_selection: () => model.flipSelection(),
    nudge_selection: () => model.nudgeSelection(args[0], args[1]),
    reset_selection: () => model.resetSelection(),
    flip_drawing: () => model.flipDrawing(),
    scale_spacing: () => model.scaleSpacing(args[0]),
    orient_layout: () => model.orientLayout(args[0] as Template),
    compact_layout: () => model.compactLayout(),
    relayout: () => model.relayout(layout(args[0])),
    push_undo: () => model.pushUndo(),
    undo: () => model.undo(),
    redo: () => model.redo(),
    set_sequence: () => marks.setSequence(args[0], model.x.length),
    apply_color_to_selection: () => marks.color(model.selected, args[0]),
    clear_color_on_selection: () => marks.uncolor(model.selected),
    clear_all_overrides: () => marks.colors.clear(),
    highlight_selection: () => marks.highlight(model.selected, args[0]),
    remove_highlight: () => marks.removeHighlight(args[0]),
    clear_highlights: () => (marks.highlights = []),
    set_pair_symbol: () => marks.setPairSymbol(model.pairMap, args[0], args[1], args[2]),
    set_pair_symbol_on_selection: () => model.setPairSymbolOnSelection(args[0]),
    clear_pair_symbol: () => marks.pairSymbols.delete(pairKey(args[0], args[1])),
    clear_pair_symbols: () => marks.pairSymbols.clear(),
    set_view: () => Object.assign(marks.view, args[0]),
    set_numbering: () => (numberInterval = Math.max(1, args[1])),
  };
  calls[call]();
}

/** The model's state in the fixture's shape, coordinates aside. */
function observed(model: EditorModel): Omit<State, "x" | "y" | "numbers" | "pivot" | "clamp" | "node_r" | "nudge_step"> {
  const marks = model.annotations;
  return {
    sequence: marks.sequence,
    view: marks.view,
    colors: [...marks.colors].sort((a, b) => a[0] - b[0]),
    highlights: marks.highlights,
    pair_symbols: Object.fromEntries(marks.pairSymbols),
    pairs_in_selection: model.pairsInSelection(),
    pairs: model.drawnPairs().map((pair) => [pair.i, pair.j, pair.kind, pair.bond, pair.symbol]),
    flagged: model.flagged,
    overlaps: model.overlaps,
    engine: model.layout.engine,
    pair_map: [...model.pairMap],
    selected: [...model.selected].sort((a, b) => a - b),
    kind: model.kind,
    helix: model.helix,
    pair: model.pair,
    anchor: model.anchor,
    scope_path: model.scopePath().map((scope) => [scope.key, scope.label, scope.active]),
    can_flip: model.canFlip,
    can_reset: model.canReset,
    can_undo: model.canUndo,
    can_redo: model.canRedo,
  };
}

function expectClose(got: ArrayLike<number> | null, want: ArrayLike<number> | null, what: string): void {
  if (got === null || want === null) return expect(got, what).toBe(want);
  expect(got.length, what).toBe(want.length);
  let worst = 0;
  for (let i = 0; i < want.length; i++) worst = Math.max(worst, Math.abs(got[i] - want[i]));
  expect(worst, what).toBeLessThan(TOLERANCE);
}

function expectState(model: EditorModel, want: State, what: string): void {
  const { x, y, numbers, pivot, clamp, node_r, nudge_step, ...exact } = want;
  // Python's moves did not re-check the routed pseudoknot lines; the port flags a line a move ran through.
  expect(observed(model), what).toEqual({ ...exact, flagged: exact.flagged || model.staleLines > 0 });
  expectClose(model.x, x, `${what}: x`);
  expectClose(model.y, y, `${what}: y`);
  const labels = numberLabels(chainOf(model), numberInterval, model.annotations.view.number_start);
  expect(labels.map((label) => [label.index, label.text]), `${what}: numbers`).toEqual(numbers.map(([index, , , text]) => [index, text]));
  expectClose(labels.flatMap((label) => [label.x, label.y]), numbers.flatMap(([, lx, ly]) => [lx, ly]), `${what}: number positions`);
  expectClose(model.pivot, pivot, `${what}: pivot`);
  expectClose([model.nodeR, model.nudgeStep], [node_r, nudge_step], `${what}: radius`);
  const got = model.clamp;
  expectClose(got && [got.ref, got.lo, got.hi], clamp[0] === null ? null : (clamp as number[]), `${what}: clamp`);
}

/** The positions the model has now, in the fixture's shape and precision. */
function positions(model: EditorModel): Pick<State, "x" | "y" | "numbers" | "pivot" | "clamp" | "node_r" | "nudge_step"> {
  const round = (value: number) => Math.round(value * 1e9) / 1e9;
  const labels = numberLabels(chainOf(model), numberInterval, model.annotations.view.number_start);
  const clamp = model.clamp;
  return {
    x: Array.from(model.x, round),
    y: Array.from(model.y, round),
    numbers: labels.map((label) => [label.index, round(label.x), round(label.y), label.text]),
    pivot: model.pivot && [round(model.pivot[0]), round(model.pivot[1])],
    clamp: clamp ? [round(clamp.ref), round(clamp.lo), round(clamp.hi)] : [null, 0, 0],
    node_r: round(model.nodeR),
    nudge_step: round(model.nudgeStep),
  };
}

/** Checks the state, or when re-recording replaces the fixture's positions with the model's. */
function settle(model: EditorModel, want: State, what: string): State {
  if (!UPDATE) return expectState(model, want, what), want;
  const { flagged, overlaps, ...exact } = observed(model);
  expect(exact, what).toEqual(Object.fromEntries(Object.keys(exact).map((key) => [key, want[key as keyof State]])));
  if (flagged !== want.flagged || overlaps.length !== want.overlaps.length) {
    console.log(`${what}: flagged ${want.flagged} -> ${flagged}, overlaps ${want.overlaps.length} -> ${overlaps.length}`);
  }
  return { ...want, flagged, overlaps, ...positions(model) };
}

let engine: Engine;
beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
});
afterAll(() => {
  if (UPDATE) writeFileSync(FIXTURES, JSON.stringify(fixtures));
});

describe("EditorModel reproduces the Python model", () => {
  for (const [name, fixture] of Object.entries(cases)) {
    it(`${name}: ${fixture.steps.length} calls`, () => {
      const model = EditorModel.fromStructure(engine, fixture.structure, { exterior: "auto", budgets: UNBOUNDED });
      if (fixture.sequence !== null) model.annotations.setSequence(fixture.sequence, model.x.length);
      numberInterval = 10;
      let want = (fixture.start = settle(model, fixture.start, "start"));
      fixture.steps.forEach((step, k) => {
        apply(model, step.call, step.args);
        const before = want;
        want = settle(model, { ...want, ...step.changed }, `step ${k} ${step.call}(${JSON.stringify(step.args)})`);
        const moved = Object.entries(want).filter(([key, value]) => JSON.stringify(value) !== JSON.stringify(before[key as keyof State]));
        if (UPDATE) step.changed = Object.fromEntries(moved);
      });
    });
  }
});

/** `got` equals `want`, numbers within the tolerance. */
function expectJsonClose(got: unknown, want: unknown, path: string): void {
  if (typeof want === "number" && typeof got === "number") return expect(Math.abs(got - want), path).toBeLessThan(TOLERANCE);
  if (want === null || typeof want !== "object") return expect(got, path).toEqual(want);
  expect(Object.keys(got as object).sort(), path).toEqual(Object.keys(want).sort());
  for (const [key, value] of Object.entries(want)) expectJsonClose((got as any)[key], value, `${path}.${key}`);
}

it("keeps position numbers off each other where two numbered nucleotides face the same gap", () => {
  const model = EditorModel.fromStructure(engine, "(((((((..((((........)))).((((.........)))).....(((((.......))))))))))))....");
  const labels = numberLabels(chainOf(model), 10).filter((label) => (label.index + 1) % 10 === 0);
  const gaps = labels.flatMap((a, k) => labels.slice(k + 1).map((b) => Math.hypot(a.x - b.x, a.y - b.y)));
  expect(Math.min(...gaps)).toBeGreaterThan(2 * model.nodeR);
});

describe("documents", () => {
  for (const [name, fixture] of Object.entries(cases)) {
    it(`${name}: opens and saves as Python does`, () => {
      numberInterval = 10;
      for (const [k, { document, state, note, resaved }] of fixture.documents.entries()) {
        const opened = openDocument(engine, document, { exterior: "line", budgets: UNBOUNDED });
        fixture.documents[k].state = settle(opened.model, state, `document ${k}`);
        expect(opened.note, `document ${k}`).toBe(note);
        // Python saves only the settings that were changed; the port saves all of them.
        resaved.source.style_preset.view = { ...DEFAULT_VIEW, ...resaved.source.style_preset.view };
        expectJsonClose(toDocument(opened.model, document), { ...resaved, name: document.name }, `document ${k}`);
      }
    });
  }

  it("rejects what is not a drawing document, or a layout that does not fit", () => {
    const document = cases.hairpin.documents[0].document;
    expect(() => openDocument(engine, { schema: "something/else" })).toThrow(/not an RNA drawing document/);
    const short = structuredClone(document);
    short.derived.layout.coords.pop();
    expect(() => openDocument(engine, short)).toThrow(/does not match/);
  });

  it("opens flagged when only a routed pseudoknot line runs through the drawing", () => {
    const fresh = EditorModel.fromStructure(engine, cases.pk.structure);
    expect(fresh.overlaps).toEqual([]);
    const document = toDocument(fresh);
    const lines = document.derived.layout.crossing_lines;
    const bystander = fresh.pairMap.findIndex((_, k) => lines.every((line: any) => line.i !== k && line.j !== k));
    lines[0].points.splice(1, 0, document.derived.layout.coords[bystander]);
    const { model, note } = openDocument(engine, document);
    expect(model.overlaps).toEqual([]);
    expect(model.flagged).toBe(true);
    expect(note).toMatch(/^loaded layout is NOT clean \(\d+ routed line\(s\) crossing the layout\)/);
  });

  it("keeps a pseudoknot pair drawn as a rung through save and open", () => {
    const fresh = EditorModel.fromStructure(engine, "((([[[[.....<<{]]]]))).>>}");
    const { model, note } = openDocument(engine, toDocument(fresh));
    expect(note).toBe("");
    expect(model.drawnPairs()).toEqual(fresh.drawnPairs());
    expect([...model.x]).toEqual([...fresh.x]);
  });

  it("lays out a blunt duplex end as a clean pair, not a flagged empty hairpin", () => {
    expect(EditorModel.fromStructure(engine, "(((())))").flagged).toBe(true);
    const duplex = EditorModel.fromStructure(engine, "(((())))", {}, [3]);
    expect(duplex.x.length).toBe(8);
    expect(duplex.flagged).toBe(false);
    expect(duplex.relayout().flagged).toBe(false);
  });

  it("keeps the strands through save and open, and writes none for one strand", () => {
    const duplex = EditorModel.fromStructure(engine, "(((())))");
    expect(toDocument(duplex).source.structure).not.toHaveProperty("strand_ends");
    duplex.annotations.strandEnds = [3];
    const saved = toDocument(duplex);
    expect(saved.source.structure).toMatchObject({ ss: "(((())))", strand_ends: [3] });
    expect(openDocument(engine, saved).model.annotations.strandEnds).toEqual([3]);
    duplex.annotations.strandEnds = [];
    expect(toDocument(duplex, saved).source.structure).not.toHaveProperty("strand_ends");
    saved.source.structure.strand_ends = [7, 3, 3, -1, "x"];
    expect(openDocument(engine, saved).model.annotations.strandEnds).toEqual([3]);
  });

  it("skips malformed colors, highlights and pair symbols", () => {
    const document = structuredClone(cases.hairpin.documents[0].document);
    Object.assign(document, {
      color_overrides: { 2: "#123456", x: "#000000", 99: "#000000" },
      highlights: [{ indices: [0, 1], color: "#abcdef" }, { indices: "no" }, { indices: [400] }],
      pair_symbols: { "0-11": "ww_cis", "0-5": "ww_cis", "1-10": "nonsense", bad: "ww_cis" },
    });
    const marks = openDocument(engine, document).model.annotations;
    expect([...marks.colors]).toEqual([[2, "#123456"]]);
    expect(marks.highlights).toEqual([{ indices: [0, 1], color: "#abcdef" }]);
    expect([...marks.pairSymbols]).toEqual([["0-11", "ww_cis"]]);
  });
});

describe("pair symbols", () => {
  it("are the Python table, in picker order", () => {
    const table = [...PAIR_SYMBOLS.values()].map((s) => [s.key, s.label, s.glyph, s.group, s.lines, s.markers, s.filled]);
    expect(table).toEqual(fixtures.symbols);
  });
});

describe("a pseudoknot pair drawn as a rung", () => {
  // The Python model could not open this structure, so there is no recording of it.
  it("is drawn as a crossing pair and selects as unpaired nucleotides", () => {
    const model = EditorModel.fromStructure(engine, "((([[[[.....<<{]]]]))).>>}");
    expect(model.pairMap[14]).toBe(25);
    expect(model.drawnPairs().filter((pair) => pair.i === 14)).toEqual([{ i: 14, j: 25, kind: "crossing", bond: "other", symbol: "line" }]);
    model.clickSelect(14);
    model.clickSelect(14);
    expect(model.kind).toBe("loop");
    expect(model.selectHelix(3)).toBe(true);
    expect(model.rotateSelection(0.2).flagged).toBe(engine.witnesses(model.x, model.y, model.pairMap, model.nodeR).length > 0);
  });
});

describe("pair symbols on a new layout", () => {
  it("are dropped when their pair is not in it", () => {
    const model = EditorModel.fromStructure(engine, "((...))");
    model.annotations.pairSymbols.set("0-6", "ww_cis").set("2-4", "ww_cis");
    model.relayout();
    expect([...model.annotations.pairSymbols.keys()]).toEqual(["0-6"]);
  });
});

describe("EditorModel history", () => {
  it("goes with a drawing opened again from its document, so undo and redo still step", () => {
    const model = EditorModel.fromStructure(engine, "((...))..");
    const before = model.x[2];
    model.pushUndo();
    model.moveResidue(2, before + 40, model.y[2]);
    const again = openDocument(engine, JSON.parse(JSON.stringify(toDocument(model)))).model;
    expect(again.canUndo).toBe(false);
    again.history = model.history;
    expect(again.undo()).toBe(true);
    expect(again.x[2]).toBeCloseTo(before);
    expect(again.redo()).toBe(true);
    expect(again.x[2]).toBeCloseTo(before + 40);
    // The copy steps on its own: the model it came from still has its step.
    expect(model.canUndo).toBe(true);
  });
});

describe("EditorModel is never silent", () => {
  it("flags a move that makes two nucleotides collide, and clears it on undo", () => {
    const model = EditorModel.fromStructure(engine, "((((....))))....((((....))))");
    expect(model.flagged).toBe(false);
    model.pushUndo();
    const result = model.moveResidue(5, model.x[20], model.y[20]);
    expect(result.flagged).toBe(true);
    expect(result.overlaps).toContain(5);
    expect(engine.witnesses(model.x, model.y, model.pairMap, model.nodeR).length).toBeGreaterThan(0);
    expect(model.undo()).toBe(true);
    expect(model.flagged).toBe(false);
    expect(model.overlaps).toEqual([]);
  });

  it("reports flagged exactly when the checker has witnesses, over random moves", () => {
    const model = EditorModel.fromStructure(engine, cases.trna.structure);
    let seed = 7;
    const random = () => ((seed = (seed * 1664525 + 1013904223) >>> 0) / 2 ** 32);
    let flaggedMoves = 0;
    for (let k = 0; k < 300; k++) {
      model.selectHelix(Math.floor(random() * model.x.length));
      model.pushUndo();
      const result = k % 3 === 0 ? model.translateSelection(30 * random() - 15, 30 * random() - 15) : model.rotateSelection(2 * random() - 1);
      const witnesses = engine.witnesses(model.x, model.y, model.pairMap, model.nodeR).length;
      expect(result.flagged, `move ${k}`).toBe(witnesses > 0);
      expect(result.overlaps.length > 0, `move ${k}`).toBe(witnesses > 0);
      flaggedMoves += result.flagged ? 1 : 0;
      if (result.flagged) model.undo();
    }
    expect(flaggedMoves).toBeGreaterThan(20);
    expect(flaggedMoves).toBeLessThan(300);
  });
});

describe("dragging a helix", () => {
  it("carries it rigidly from where the drag began, whatever path the pointer took", () => {
    const model = EditorModel.fromStructure(engine, cases.trna.structure);
    const paired = model.pairMap.findIndex((j, i) => j > i && i > 7);
    model.selectHelix(paired + 1, true);
    const [start, end] = model.helix!;
    expect(start, "a move takes the helix from its base").toBe(paired);
    const from: [Float64Array, Float64Array] = [model.x, model.y];
    const span = () => Math.hypot(model.x[end] - model.x[start], model.y[end] - model.y[start]);
    const rung = span();

    model.dragSelection(300, -200, from);
    const direct = [model.x.slice(), model.y.slice()];
    expect(span()).toBeCloseTo(rung, 9);
    expect(Math.hypot(model.x[start] - from[0][start], model.y[start] - from[1][start])).toBeCloseTo(Math.hypot(300, 200), 6);
    expect(model.x[0]).toBe(from[0][0]);

    model.dragSelection(-80, 45, from);
    model.dragSelection(300, -200, from);
    expect([model.x, model.y]).toEqual(direct);
    model.dragSelection(0, 0, from);
    for (let i = 0; i < model.x.length; i++) expect(Math.hypot(model.x[i] - from[0][i], model.y[i] - from[1][i]), `nucleotide ${i}`).toBeLessThan(1e-9);
  });
});

describe("reactivity on the model", () => {
  const rows = (start: number, letters: string) => [...letters].map((letter, k) => `${start + k}\t${letter}\t${(k + 1) / 10}`).join("\n");

  it("loads a file onto the drawing and reports its coverage", () => {
    const model = EditorModel.fromStructure(engine, "((...))..");
    expect(model.reactivitySummary).toBeNull();
    expect(model.loadReactivity("2\t0.5\n3\tNA\n4\t-0.25\n9\t2\n", "run.shape")).toBe("3 of 9 residues have values (4 rows supplied, 1 missing); the rest are uncoloured");
    expect([...model.reactivity!.values]).toEqual([NaN, 0.5, NaN, -0.25, NaN, NaN, NaN, NaN, 2]);
    expect(model.reactivitySummary).toEqual({ source: "run.shape", covered: 3, total: 9, min: -0.25, max: 2 });
  });

  it("uses the sequence to tell a 0-based file from a 1-based one", () => {
    const model = EditorModel.fromStructure(engine, "((...))..");
    model.annotations.setSequence("GGAAACCAU", 9);
    expect(() => model.loadReactivity(rows(1, "UUUUUU"), "a.map")).toThrow("sequence column matches NEITHER");
    expect(model.loadReactivity(rows(1, "GGAAAC"), "a.map")).toContain("6 of 9 residues have values");
    expect(model.reactivity!.values[0]).toBe(0.1);
    expect(model.loadReactivity(rows(1, "GAAACC"), "a.map")).toContain("6 of 9 residues have values");
    expect(model.reactivity!.values[1]).toBe(0.1);
    expect(() => model.loadReactivity(rows(1, "GAAACC"), "a.map", { base: 1 })).toThrow("the letters match perfectly under a 0-based reading");
  });

  it("keeps what was loaded when a file is refused, and through undo", () => {
    const model = EditorModel.fromStructure(engine, "((...))");
    model.loadReactivity("1\n2\n3\n4\n5\n6\n7\n", "good.txt");
    const loaded = model.reactivity;
    expect(() => model.loadReactivity("1\n2\n3\n", "short.txt")).toThrow("file has 3 values, structure has 7 residues");
    expect(() => model.loadReactivity("a\tb\n", "bad.txt")).toThrow("bad.txt: a header row but no data rows");
    expect(model.reactivity).toBe(loaded);
    model.selectScope("all", 0);
    model.pushUndo();
    model.translateSelection(5, 5);
    model.undo();
    expect(model.reactivity).toBe(loaded);
  });

  it("comes back on redo when the undo of an edit took it away", () => {
    const model = EditorModel.fromStructure(engine, "((...))");
    model.pushUndo();
    model.restructure("((....))", engine.layout("((....))"), Int32Array.from([0, 1, 2, 3, 4, 6, 7]));
    model.loadReactivity("1\n2\n3\n4\n5\n6\n7\n8\n", "longer.txt");
    const loaded = model.reactivity;
    model.undo(); // the shorter molecule never had values
    expect(model.reactivity).toBeNull();
    model.redo();
    expect(model.reactivity).toBe(loaded);
  });
});

describe("the selection across undo", () => {
  it("stays a helix picked to rotate, and a nucleotide picked alone", () => {
    const model = EditorModel.fromStructure(engine, "((((...))))..((...))");
    model.selectHelix(1);
    const [helix, picked] = [model.helix, [...model.selected]];
    model.pushUndo();
    model.rotateSelection(0.2);
    model.keepingSelection(() => model.undo());
    expect([model.kind, model.helix, [...model.selected]]).toEqual(["helix", helix, picked]);
    model.selectResidue(5);
    model.pushUndo();
    model.translateSelection(3, 0);
    model.keepingSelection(() => model.undo());
    expect([model.kind, [...model.selected]]).toEqual(["residue", [5]]);
  });
});
