// The painter against a recording canvas: for every structure × diagram ×
// coloring × style × theme × zoom, what was drawn must be exactly what the
// drawing says — each visible nucleotide once, in its color, nothing else.
import { beforeAll, describe, expect, it } from "vitest";
import { createEngine, drawnLayout, DIAGRAMS, EXTERIORS, type Diagram, type Engine, type Exterior } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import examples from "../examples.json";
import { COLOR_MODES, colorize, legible, type Coloring } from "./color";
import { crossingMarks } from "./crossings";
import { bounds, fitView, hitTest, numberingInterval, paint, STYLES, symbolSpan, toDrawing, toEngine, type Drawing, type Look, type Style, type Theme, type View } from "./paint";
import { PAIR_SYMBOLS } from "../model/pairs";

const WIDTH = 900;
const HEIGHT = 600;
const THEMES: Theme[] = [
  { dark: true, canvas: "#0b0e0d", ink: "#e8ecea", faint: "#6b756f", red: "#e5484d", amber: "#f2c14e", accent: "#f0a94c" },
  { dark: false, canvas: "#fbfcfc", ink: "#1a1f1d", faint: "#8a938f", red: "#d1383d", amber: "#b7791f", accent: "#c7811c" },
];

/** Seeded PRNG, so every run tests the same structures. */
function mulberry32(seed: number): () => number {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** A random well-nested structure of exactly `length` (hairpin loops of 3 or more). */
function randomStructure(length: number, random: () => number): string {
  const parts: string[] = [];
  let left = length;
  while (left > 0) {
    if (left < 5 || random() < 0.35) {
      parts.push(".");
      left -= 1;
    } else {
      const inner = 3 + Math.floor(random() * (left - 4));
      const stem = Math.min(1 + Math.floor(random() * 6), Math.floor((inner - 3) / 2) + 1);
      const core = inner - 2 * (stem - 1);
      parts.push("(".repeat(stem) + randomStructure(core, random) + ")".repeat(stem));
      left -= inner + 2;
    }
  }
  return parts.join("");
}

function randomSequence(length: number, random: () => number): string {
  return Array.from({ length }, () => "ACGU"[Math.floor(random() * 4)]).join("");
}

interface Arc { x: number; y: number; r: number; ccw: boolean }
interface Path { arcs: Arc[]; moves: [number, number][]; lines: [number, number][] }
interface Painted { path: Path; style: string; alpha: number; width: number; dash: number[] }
interface Text { text: string; x: number; y: number; style: string; font: string }

/** Stands in for a 2D context and keeps what was filled, stroked and written. */
class Recorder {
  fillStyle = "";
  strokeStyle = "";
  lineWidth = 1;
  globalAlpha = 1;
  font = "";
  lineCap = "";
  lineJoin = "";
  textAlign = "";
  textBaseline = "";
  fills: Painted[] = [];
  strokes: Painted[] = [];
  texts: Text[] = [];
  numbers: number[] = [];
  cleared = 0;
  private path: Path = { arcs: [], moves: [], lines: [] };
  private dash: number[] = [];
  private saved: number[][] = [];

  private seen(...values: number[]) {
    this.numbers.push(...values, this.lineWidth, this.globalAlpha);
  }
  private painted(style: string): Painted {
    return { path: this.path, style, alpha: this.globalAlpha, width: this.lineWidth, dash: this.dash };
  }
  clearRect(x: number, y: number, w: number, h: number) {
    this.seen(x, y, w, h);
    this.cleared++;
  }
  beginPath() {
    this.path = { arcs: [], moves: [], lines: [] };
  }
  moveTo(x: number, y: number) {
    this.seen(x, y);
    this.path.moves.push([x, y]);
  }
  lineTo(x: number, y: number) {
    this.seen(x, y);
    this.path.lines.push([x, y]);
  }
  arc(x: number, y: number, r: number, a0: number, a1: number, ccw = false) {
    this.seen(x, y, r, a0, a1);
    this.path.arcs.push({ x, y, r, ccw });
  }
  fill() {
    this.fills.push(this.painted(this.fillStyle));
  }
  stroke() {
    this.strokes.push(this.painted(this.strokeStyle));
  }
  fillText(text: string, x: number, y: number) {
    this.seen(x, y);
    this.texts.push({ text, x, y, style: this.fillStyle, font: this.font });
  }
  closePath() {}
  quadraticCurveTo() {}
  /** A curved segment counts as a line to its end point. */
  bezierCurveTo(_c1x: number, _c1y: number, _c2x: number, _c2y: number, x: number, y: number) {
    this.lineTo(x, y);
  }
  setLineDash(dash: number[]) {
    this.seen(...dash);
    this.dash = dash;
  }
  save() {
    this.saved.push(this.dash);
  }
  restore() {
    this.dash = this.saved.pop() ?? [];
  }
}

interface Case {
  label: string;
  drawing: Drawing;
}

const at = (x: number, y: number) => `${x.toFixed(2)},${y.toFixed(2)}`;
const close = (a: number, b: number) => Math.abs(a - b) < 1e-6;

/** Paints once and checks everything that must hold for this drawing, view and look. */
function paintAndCheck(d: Drawing, v: View, look: Look, theme: Theme, hover = -1): Recorder {
  const rec = new Recorder();
  const lod = paint(rec as unknown as CanvasRenderingContext2D, d, v, theme, WIDTH, HEIGHT, look, hover);
  const n = d.x.length;
  const s = v.scale;
  const R = d.nodeR * s;
  const X = (i: number) => d.x[i] * s + v.ox;
  const Y = (i: number) => d.y[i] * s + v.oy;
  const { index, inks } = look.coloring;

  expect(rec.numbers.every(Number.isFinite), "every coordinate, radius and width is finite").toBe(true);
  expect(rec.cleared).toBe(1);
  expect(lod).toBe(R < 1.8 ? 0 : R < 6 ? 1 : 2);

  const visible: number[] = [];
  for (let i = 0; i < n; i++) {
    if (X(i) > -R && X(i) < WIDTH + R && Y(i) > -R && Y(i) < HEIGHT + R) visible.push(i);
  }
  const lettered = d.sequence !== undefined && lod === 2 && R > 4.5;
  const style: Style = look.style === "letters" && !lettered ? "disks" : look.style;
  const trace = lod === 0 || style === "trace";
  // Only a disk shows its color as given; bare on the canvas, a color is made to stand out from it.
  const palette = style === "disks" && !trace ? look.coloring.palette : look.coloring.palette.map((color) => legible(color, theme.canvas));
  const colors = new Set(palette);

  // Overlap rings: every overlapping nucleotide, at any zoom — never silent.
  const warned = rec.strokes.filter((f) => f.style === theme.red);
  expect(warned.flatMap((f) => f.path.arcs).map((a) => at(a.x, a.y)).sort()).toEqual(d.overlapping.map((i) => at(X(i), Y(i))).sort());
  for (const arc of warned.flatMap((f) => f.path.arcs)) expect(arc.r).toBeGreaterThan(R);

  // Nucleotide shapes: one per visible nucleotide, in that nucleotide's color.
  const shapes = (painted: Painted[], radius: number) =>
    painted
      .filter((p) => colors.has(p.style) && p.alpha === 1)
      .flatMap((p) => p.path.arcs.filter((a) => close(a.r, radius)).map((a) => `${at(a.x, a.y)} ${p.style}`))
      .sort();
  const expected = visible.map((i) => `${at(X(i), Y(i))} ${palette[index[i]]}`).sort();
  const ring = style === "rings" ? Math.max(1, 0.24 * R) : 0;
  if (trace) {
    expect(shapes(rec.fills, R)).toEqual([]);
    // Each visible nucleotide's stretch of backbone, in its color.
    const stretches = rec.strokes.filter((p) => colors.has(p.style)).flatMap((p) => p.path.lines.map(([x, y]) => `${at(x, y)} ${p.style}`));
    for (const want of expected) expect(stretches).toContain(want);
    expect(rec.strokes.filter((p) => colors.has(p.style)).reduce((sum, p) => sum + p.path.moves.length, 0)).toBe(visible.length);
  } else if (style === "disks") {
    expect(shapes(rec.fills, R)).toEqual(expected);
  } else {
    // Rings and letters: a canvas-colored mask under each nucleotide, for a letter no wider than the letter needs.
    const masks = rec.fills.filter((f) => f.style === theme.canvas).flatMap((f) => f.path.arcs.filter((a) => (style === "letters" ? a.r <= R : close(a.r, R - ring / 2))));
    expect(masks.map((a) => at(a.x, a.y)).sort()).toEqual(visible.map((i) => at(X(i), Y(i))).sort());
    if (style === "rings") expect(shapes(rec.strokes, R - ring / 2)).toEqual(expected);
    else expect(rec.strokes.filter((p) => colors.has(p.style))).toEqual([]);
  }

  // The gray backbone runs through every nucleotide unless the trace replaces it.
  const backbone = rec.strokes.find((p) => p.path.lines.length === Math.max(n - 1, 0) && p.path.moves.length === 1 && !colors.has(p.style));
  if (!trace && n > 1) expect(backbone, "gray backbone").toBeDefined();

  // Base pairs: one rung (or arch) per drawn pair.
  let pairs = 0;
  for (let i = 0; i < n; i++) if (d.pairMap[i] > i) pairs++;
  if (d.arches) {
    const arches = rec.strokes.flatMap((p) => p.path.arcs.filter((a) => a.ccw));
    expect(arches.length).toBe(pairs);
  } else if (pairs) {
    expect(rec.strokes.some((p) => p.path.moves.length === pairs && p.path.lines.length === pairs && p.dash.length === 0)).toBe(true);
  }

  // Pseudoknot pairs: one dashed line per stack or lone pair, never more lines than pairs.
  const dashed = rec.strokes.filter((p) => p.dash.length > 0);
  if (d.crossingPairs.length || d.routedLines.length) {
    const marks = crossingMarks(d, d.crossingPairs, d.routedLines);
    expect(dashed.length).toBe(1);
    expect(dashed[0].path.moves.length).toBe(marks.links.length);
    expect(marks.links.length).toBeLessThanOrEqual(d.crossingPairs.length + d.routedLines.length);
    expect(marks.runs.length % 2).toBe(0);
  } else expect(dashed).toEqual([]);

  // Text: letters, numbers, ends — only when there is room (level of detail 2).
  const letterTexts = rec.texts.filter((t) => /^[ACGU]$/.test(t.text));
  if (lettered && style !== "trace") {
    const ink = (i: number) => (style === "disks" ? inks[index[i]] : style === "letters" ? palette[index[i]] : theme.ink);
    expect(letterTexts.map((t) => `${t.text} ${t.x.toFixed(2)} ${t.style}`).sort()).toEqual(
      visible.map((i) => `${d.sequence![i]} ${X(i).toFixed(2)} ${ink(i)}`).sort(),
    );
  } else expect(letterTexts).toEqual([]);
  const numberTexts = rec.texts.filter((t) => /^\d+$/.test(t.text)).map((t) => Number(t.text));
  if (lod === 2) {
    const every = numberingInterval(n);
    expect(numberTexts.sort((a, b) => a - b)).toEqual(visible.filter((i) => (i + 1) % every === 0).map((i) => i + 1));
    expect(rec.texts.filter((t) => t.text === "5′" || t.text === "3′").length).toBe(n > 1 ? 2 : 0);
  } else expect(rec.texts).toEqual([]);

  // Hover ring.
  const rings = rec.strokes.filter((p) => p.style === theme.ink && p.path.arcs.length === 1);
  expect(rings.length).toBe(hover >= 0 && hover < n ? 1 : 0);
  if (rings.length) expect(at(rings[0].path.arcs[0].x, rings[0].path.arcs[0].y)).toBe(at(X(hover), Y(hover)));
  return rec;
}

/** Views that reach each level of detail, plus the fitted view. */
function views(d: Drawing): View[] {
  const centered = (radiusPx: number, on: number): View => {
    const scale = radiusPx / d.nodeR;
    return { scale, ox: WIDTH / 2 - (d.x[on] ?? 0) * scale, oy: HEIGHT / 2 - (d.y[on] ?? 0) * scale };
  };
  const middle = Math.floor(d.x.length / 2);
  return [fitView(d, WIDTH, HEIGHT), centered(1, middle), centered(3.5, middle), centered(5, 0), centered(12, middle), centered(40, 0)];
}

let engine: Engine;
const cases: Case[] = [];

function layout(label: string, structure: string, sequence?: string, diagram: Diagram = "standard", exterior: Exterior = "auto") {
  const result = engine.layout(structure, { diagram, exterior });
  const pairMap = result.pairMap;
  const overlapping = diagram === "standard" && result.numOverlaps > 0 ? engine.overlappingNucleotides(result.x, result.y, pairMap, result.nodeR) : [];
  cases.push({
    label: `${label} (${structure.length} nt, ${diagram}/${exterior})`,
    drawing: toDrawing(result, result.x, result.y, { sequence, overlapping }),
  });
}

beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
  const random = mulberry32(20261127);
  const named: [string, string][] = [
    ["one nucleotide", "."],
    ["two nucleotides", ".."],
    ["unpaired strand", ".".repeat(40)],
    ["minimal hairpin", "(...)"],
    ["hairpin", "((((....))))"],
    ["bulge and internal loop", "((.((..((....))...))))"],
    ["three-way junction", "((..((...))..((...))..))"],
    ["two domains", "((((...))))....((((...))))"],
    ["long helix", "(".repeat(60) + "...." + ")".repeat(60)],
    ["H-type pseudoknot", "..((((..[[[[..))))....]]]].."],
    ["kissing hairpins", "((((.[[[.))))....((((.]]].))))"],
    ["three bracket families", "((..[[..{{..))..]]..}}"],
    // Leaves one pair the pseudoknot tier can only draw as a dashed connector.
    ["dashed crossing pair", "((([[[[.....<<{]]]]))).>>}"],
  ];
  for (const [label, structure] of named) {
    layout(label, structure, randomSequence(structure.length, random));
    layout(label, structure);
  }
  for (const length of [7, 16, 33, 60, 120, 250, 500, 900]) {
    for (let k = 0; k < 3; k++) {
      const structure = randomStructure(length, random);
      layout(`random ${k}`, structure, k === 1 ? undefined : randomSequence(length, random));
    }
  }
  for (const example of examples) {
    if (example.structure.length < 1500) layout(example.label, example.structure, "sequence" in example ? example.sequence : undefined);
  }
  // Every diagram and exterior on a few structures.
  for (const structure of [named[6][1], named[9][1], randomStructure(180, random)]) {
    for (const diagram of DIAGRAMS) layout("diagram", structure, randomSequence(structure.length, random), diagram);
    for (const exterior of EXTERIORS) layout("exterior", structure, undefined, "standard", exterior);
  }
  // A layout with overlaps, to exercise the halos: two strands forced onto each other.
  const flat = cases.find((c) => c.label.startsWith("unpaired strand"))!.drawing;
  const y = flat.y.slice();
  const x = flat.x.slice();
  for (let i = 20; i < 40; i++) {
    x[i] = x[39 - i];
    y[i] = y[39 - i] + 3;
  }
  cases.push({ label: "forced overlaps (40 nt)", drawing: { ...flat, x, y, overlapping: engine.overlappingNucleotides(x, y, flat.pairMap, flat.nodeR) } });
});

describe("test structures", () => {
  it("cover the cases the painter must handle", () => {
    expect(cases.length).toBeGreaterThan(60);
    expect(cases.some((c) => c.drawing.crossingPairs.length > 0)).toBe(true);
    expect(cases.some((c) => c.drawing.routedLines.length > 0)).toBe(true);
    expect(cases.some((c) => c.drawing.overlapping.length > 0)).toBe(true);
    expect(cases.some((c) => c.drawing.arches)).toBe(true);
    expect(cases.some((c) => c.drawing.sequence === undefined)).toBe(true);
  });
  it("are valid random structures", () => {
    const random = mulberry32(7);
    for (const length of [1, 4, 5, 6, 50, 400]) {
      const structure = randomStructure(length, random);
      expect(structure.length).toBe(length);
      expect(() => engine.pairMap(structure)).not.toThrow();
      expect(structure).not.toMatch(/\(\.{0,2}\)/);
    }
  });
});

describe("paint", () => {
  // Colors do not move what is drawn, so each coloring takes every `SHARE`th theme and view of a structure,
  // a different one each: every structure is painted in every coloring and style, and every theme and view
  // of it in every style.
  const SHARE = 4;
  COLOR_MODES.forEach((mode, turn) => {
    for (const style of STYLES) {
      it(`draws every visible nucleotide once in its color: ${mode} × ${style}`, () => {
        let paints = 0;
        cases.forEach(({ drawing }, at) => {
          const values = Float64Array.from(drawing.x, (_, i) => (i % 7 === 3 ? NaN : (i * 37) % 11));
          const shown = THEMES.flatMap((theme) => views(drawing).map((view) => ({ theme, view })));
          shown.forEach(({ theme, view }, k) => {
            if ((k + at + turn) % SHARE) return;
            paintAndCheck(drawing, view, { coloring: colorize(mode, { pairMap: drawing.pairMap, sequence: drawing.sequence, values }, theme.dark), style }, theme);
            paints++;
          });
        });
        expect(paints).toBeGreaterThan(700 / SHARE);
      });
    }
  });

  it("rings the hovered nucleotide and ignores an out-of-range hover", () => {
    for (const { drawing, label } of cases) {
      const coloring = colorize("paired", { pairMap: drawing.pairMap }, true);
      const view = fitView(drawing, WIDTH, HEIGHT);
      for (const hover of [0, drawing.x.length - 1, drawing.x.length, 99999]) {
        try { paintAndCheck(drawing, view, { coloring, style: "disks" }, THEMES[0], hover); } catch (e) { throw new Error(`${label} hover ${hover}: ${e}`); }
      }
    }
  });

  it("is deterministic", () => {
    for (const { drawing } of cases.slice(0, 20)) {
      const look: Look = { coloring: colorize("element", { pairMap: drawing.pairMap }, false), style: "rings" };
      const view = fitView(drawing, WIDTH, HEIGHT);
      const first = paintAndCheck(drawing, view, look, THEMES[1]);
      const second = paintAndCheck(drawing, view, look, THEMES[1]);
      expect(second.numbers).toEqual(first.numbers);
      expect(second.texts).toEqual(first.texts);
    }
  });

  it("draws nothing off screen", () => {
    for (const { drawing } of cases) {
      if (drawing.x.length < 30 || drawing.arches) continue;
      const coloring = colorize("position", { pairMap: drawing.pairMap }, true);
      // Zoomed far in on the first nucleotide: most of the structure is outside the canvas.
      const scale = 60 / drawing.nodeR;
      const view = { scale, ox: WIDTH / 2 - drawing.x[0] * scale, oy: HEIGHT / 2 - drawing.y[0] * scale };
      const rec = paintAndCheck(drawing, view, { coloring, style: "disks" }, THEMES[0]);
      const disks = rec.fills.filter((f) => coloring.palette.includes(f.style)).flatMap((f) => f.path.arcs);
      expect(disks.length).toBeLessThan(drawing.x.length);
      for (const arc of disks) {
        expect(arc.x).toBeGreaterThan(-arc.r);
        expect(arc.x).toBeLessThan(WIDTH + arc.r);
      }
    }
  });

  it("handles an empty drawing", () => {
    const empty: Drawing = { x: new Float64Array(0), y: new Float64Array(0), pairMap: new Int32Array(0), nodeR: 10, crossingPairs: [], routedLines: [], overlapping: [], arches: false };
    const coloring: Coloring = colorize("base", { pairMap: empty.pairMap }, true);
    for (const style of STYLES) paintAndCheck(empty, fitView(empty, WIDTH, HEIGHT), { coloring, style }, THEMES[0]);
  });
});

describe("fitView", () => {
  it("keeps the whole drawing inside the canvas, at any canvas size", () => {
    for (const { drawing, label } of cases) {
      for (const [w, h] of [[900, 600], [300, 700], [1600, 200], [120, 90], [40, 40]]) {
        const v = fitView(drawing, w, h);
        expect(v.scale, label).toBeGreaterThan(0);
        expect(v.scale).toBeLessThanOrEqual(4);
        const b = bounds(drawing);
        const R = drawing.nodeR * v.scale;
        expect(b.minX * v.scale + v.ox - R, label).toBeGreaterThanOrEqual(-1e-6);
        expect(b.maxX * v.scale + v.ox + R, label).toBeLessThanOrEqual(w + 1e-6);
        expect(b.maxY * v.scale + v.oy + R, label).toBeLessThanOrEqual(h + 1e-6);
        const top = drawing.arches ? b.minY - (b.maxX - b.minX) / 2 : b.minY;
        expect(top * v.scale + v.oy - R, label).toBeGreaterThanOrEqual(-1e-6);
        for (const line of drawing.routedLines) {
          for (let k = 0; k < line.points.length; k += 2) {
            const sx = line.points[k] * v.scale + v.ox, sy = line.points[k + 1] * v.scale + v.oy;
            expect(sx >= 0 && sx <= w && sy >= 0 && sy <= h, `${label}: routed line inside ${w}×${h}`).toBe(true);
          }
        }
      }
    }
  });
  it("centers the drawing", () => {
    for (const { drawing } of cases) {
      if (drawing.arches) continue;
      const v = fitView(drawing, WIDTH, HEIGHT);
      const b = bounds(drawing);
      expect(((b.minX + b.maxX) / 2) * v.scale + v.ox).toBeCloseTo(WIDTH / 2, 6);
      expect(((b.minY + b.maxY) / 2) * v.scale + v.oy).toBeCloseTo(HEIGHT / 2, 6);
    }
  });
});

describe("toDrawing", () => {
  it("turns the engine's y-up layout into screen coordinates, and toEngine maps a screen point back", () => {
    const structure = "((((...((...))..))))..((...))";
    const result = engine.layout(structure, { diagram: "standard", exterior: "auto" });
    const lines = engine.layout("((..[[..))..]]", { diagram: "standard", exterior: "auto" });
    expect(lines.routedLines.length).toBeGreaterThan(0);
    const drawing = toDrawing(result, result.x, result.y, { overlapping: [], selected: [3], pivot: [1.5, 2.5] });
    expect([...drawing.x]).toEqual([...result.x]);
    expect([...drawing.y]).toEqual([...result.y].map((value) => -value));
    expect(drawing.pivot).toEqual([1.5, -2.5]);
    expect([...drawing.selected!]).toEqual([3]);
    expect(toDrawing(result, result.x, result.y, { overlapping: [] }).pivot).toBeFalsy();
    const flipped = toDrawing(lines, lines.x, lines.y, { overlapping: [] }).routedLines;
    flipped.forEach((line, k) => {
      expect(line.points).toEqual(lines.routedLines[k].points.map((value, at) => (at % 2 ? -value : value)));
    });
    expect(toDrawing(lines, lines.x, lines.y, { overlapping: [] }).routedLines).toBe(flipped); // flipped once per layout
    const view = { scale: 3.5, ox: 40, oy: -12 };
    for (let i = 0; i < result.x.length; i++) {
      const [ex, ey] = toEngine(view, drawing.x[i] * view.scale + view.ox, drawing.y[i] * view.scale + view.oy);
      expect(ex).toBeCloseTo(result.x[i], 9);
      expect(ey).toBeCloseTo(result.y[i], 9);
    }
  });
});

describe("pseudoknot lines", () => {
  it("mark a run in a closed loop on the outside of the loop", () => {
    const { result } = drawnLayout(engine, "((((..[[......))))...]]...");
    const { x, y } = result, loop = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14];
    const center = [loop.reduce((sum, i) => sum + x[i], 0) / loop.length, loop.reduce((sum, i) => sum + y[i], 0) / loop.length];
    const far = (px: number, py: number) => Math.hypot(px - center[0], py - center[1]);
    const [run] = crossingMarks(result, result.crossingPairs, result.routedLines).runs;
    for (const [px, py] of run) expect(far(px, py)).toBeGreaterThan(far(x[6], y[6]));
  });

  it("keep a radius outside the run lines, where there is room", () => {
    const { result } = drawnLayout(engine, "((((..[[[[[......))))....((((..]]]]]......))))..");
    const { x, y, nodeR } = result;
    const [link] = crossingMarks(result, result.crossingPairs, result.routedLines).links;
    expect(link.length).toBeGreaterThan(2);
    for (const [px, py] of link.slice(1, -1)) {
      for (let i = 0; i < x.length; i++) expect(Math.hypot(px - x[i], py - y[i])).toBeGreaterThan(2.5 * nodeR * 0.999);
    }
  });

  it("are straight pieces with few turns", () => {
    // Around one loop to the next, and around a helix: each takes two turns at the most.
    for (const structure of ["((((..[[[[[......))))....((((..]]]]]......))))..", "(((((([....))))))]....", "(([...))......]...."]) {
      const { result } = drawnLayout(engine, structure);
      for (const link of crossingMarks(result, result.crossingPairs, result.routedLines).links) expect(link.length, structure).toBeLessThanOrEqual(5);
    }
  });

  it("go between the nucleotides, never through one", () => {
    // Pairs the engine could not route: out of a hairpin loop, along a helix, across a kissing pair.
    const knots = ["(((((([....))))))]....", "((((..[[......))))...]]...", "(([...))......]....", "((((.[....))))..((((.]....))))", "((.....[[[[[.....)).....((.....]]]]].....))", "((((......(((....))).....((..[[[..))((((....)))).))))..]]]"];
    for (const structure of knots) {
      const { result } = drawnLayout(engine, structure);
      const { x, y, nodeR } = result;
      for (const line of crossingMarks(result, result.crossingPairs, result.routedLines).links) {
        const ends = [line[0], line[line.length - 1]];
        line.slice(1).forEach(([bx, by], k) => {
          const [ax, ay] = line[k], length2 = (bx - ax) ** 2 + (by - ay) ** 2 || 1;
          for (let i = 0; i < x.length; i++) {
            if (ends.some(([ex, ey]) => Math.hypot(ex - x[i], ey - y[i]) < 1e-6)) continue; // the line's own nucleotide
            const t = Math.max(0, Math.min(1, ((x[i] - ax) * (bx - ax) + (y[i] - ay) * (by - ay)) / length2));
            expect(Math.hypot(ax + t * (bx - ax) - x[i], ay + t * (by - ay) - y[i]), `${structure} at ${i + 1}`).toBeGreaterThan(nodeR * 0.999);
          }
        });
      }
    }
  });
});

describe("annotations", () => {
  const theme = THEMES[0];
  const record = (d: Drawing, radius: number, style: Style = "disks", settings: Look["settings"] = {}) => {
    const scale = radius / d.nodeR, b = bounds(d);
    const view = { scale, ox: WIDTH / 2 - ((b.minX + b.maxX) / 2) * scale, oy: HEIGHT / 2 - ((b.minY + b.maxY) / 2) * scale };
    const rec = new Recorder();
    const coloring = colorize("paired", { pairMap: d.pairMap }, theme.dark);
    paint(rec as unknown as CanvasRenderingContext2D, d, view, theme, WIDTH, HEIGHT, { style, coloring, settings });
    return { rec, view };
  };
  const hairpin = (rest: Partial<Drawing>, helixWidth = 1) => {
    const result = engine.layout("(((....)))", { diagram: "standard", exterior: "auto", helixWidth });
    return toDrawing(result, result.x, result.y, { overlapping: [], ...rest });
  };
  const rungs = (rec: Recorder) => rec.strokes.filter((p) => p.dash.length === 0 && p.path.arcs.length === 0 && p.path.moves.length > 0 && p.path.moves.length === p.path.lines.length);

  it("draws pair symbols only when zoomed in: double lines, a wide rung, and markers filled for cis", () => {
    const pairs = [
      { i: 0, j: 9, kind: "nested", bond: "gc", symbol: "gc_cis_wc" },
      { i: 1, j: 8, kind: "nested", bond: "other", symbol: "ws_trans" },
      { i: 2, j: 7, kind: "nested", bond: "au", symbol: "line" },
      { i: 3, j: 6, kind: "crossing", bond: "other", symbol: "circle" }, // pseudoknot connectors stay dashed lines
    ] as Drawing["pairs"];
    const d = hairpin({ pairs }, 1.6); // helices wide enough for two markers at full size
    const far = record(d, 4).rec;
    expect(rungs(far).map((p) => p.path.moves.length)).toEqual([3]);
    expect(far.fills.filter((f) => f.style === theme.canvas)).toEqual([]);

    const { rec, view } = record(d, 16);
    // The plain rung, then the double line; the marker pair has no line behind it.
    expect(rungs(rec).map((p) => p.path.moves.length)).toEqual([1, 2]);
    const X = (i: number) => d.x[i] * view.scale + view.ox, Y = (i: number) => d.y[i] * view.scale + view.oy;
    const [a, b] = rungs(rec)[1].path.moves;
    expect(Math.hypot(a[0] - b[0], a[1] - b[1])).toBeCloseTo(0.4 * 16, 6); // the two lines of GC, 0.2 R either side
    expect((a[0] + b[0]) / 2).toBeCloseTo(X(0), 6);
    const open = rec.fills.find((f) => f.style === theme.canvas)!;
    expect(open.path.arcs.length).toBe(1); // the Watson–Crick circle
    expect(open.path.lines.length).toBe(2); // the sugar triangle's other two corners
    const circle = open.path.arcs[0];
    expect(circle.r).toBeCloseTo(0.36 * 16, 6);
    const middle = [(X(1) + X(8)) / 2, (Y(1) + Y(8)) / 2];
    expect(Math.hypot(circle.x - middle[0], circle.y - middle[1])).toBeCloseTo(1.3 * circle.r, 6);
    expect(Math.hypot(circle.x - X(1), circle.y - Y(1))).toBeLessThan(Math.hypot(circle.x - X(8), circle.y - Y(8))); // first marker toward the 5′ side
    // In a helix of the usual width the markers shrink to fit between the two disks: none runs onto a nucleotide.
    const narrow = hairpin({ pairs });
    const fitted = record(narrow, 16);
    const ring = fitted.rec.fills.find((f) => f.style === theme.canvas)!.path.arcs[0];
    const span = Math.hypot(narrow.x[8] - narrow.x[1], narrow.y[8] - narrow.y[1]) * fitted.view.scale;
    expect(ring.r).toBeLessThan(circle.r);
    expect((1.3 + 1.25) * ring.r).toBeLessThan(span / 2 - 16);
    expect(symbolSpan(PAIR_SYMBOLS.get("ws_trans")!) * 16).toBeLessThanOrEqual(Math.hypot(d.x[8] - d.x[1], d.y[8] - d.y[1]) * view.scale);
    d.pairs![1].symbol = "ww_cis";
    const cis = record(d, 16).rec;
    expect(cis.fills.find((f) => f.style === theme.canvas)!.path.arcs).toEqual([]);
    expect(cis.fills.some((f) => f.style !== theme.canvas && f.path.arcs.length === 1 && close(f.path.arcs[0].r, 0.36 * 16))).toBe(true);
    d.pairs![1].symbol = "large";
    const wide = rungs(record(d, 16).rec);
    expect(wide.map((p) => p.path.moves.length)).toEqual([1, 2, 1]);
    expect(wide[2].width).toBeCloseTo(2.4 * wide[0].width, 6);
  });

  it("draws each highlight group as a tube along the backbone, in its color, at every level of detail", () => {
    const d = hairpin({ highlights: [{ indices: [0, 1, 2], color: "#e69f00" }, { indices: [5], color: "#56b4e9" }] });
    for (const radius of [1, 4, 16]) {
      const { rec, view } = record(d, radius);
      const tubes = rec.strokes.filter((f) => f.style === "#e69f00" || f.style === "#56b4e9");
      // One unbroken run per group: three nucleotides are two segments, a lone one is a dot.
      expect(tubes.map((f) => [f.path.moves.length, f.path.lines.length])).toEqual([[1, 2], [1, 1]]);
      for (const tube of tubes) {
        expect(tube.alpha).toBeLessThan(1);
        expect(tube.width).toBeGreaterThan(2 * d.nodeR * view.scale);
      }
      // The dot is a line with some length, however little: one with none is not drawn.
      const [[mx, my]] = tubes[1].path.moves, [[lx, ly]] = tubes[1].path.lines;
      expect(at(mx, my)).toBe(at(d.x[5] * view.scale + view.ox, d.y[5] * view.scale + view.oy));
      expect(Math.hypot(lx - mx, ly - my)).toBeGreaterThan(0);
      expect(Math.hypot(lx - mx, ly - my)).toBeLessThan(0.1);
    }
  });

  it("numbers every tenth position counted from the first number, outside the disks", () => {
    const structure = "((((....))))....((((....))))";
    const result = engine.layout(structure, { diagram: "standard", exterior: "auto" });
    const d = toDrawing(result, result.x, result.y, { overlapping: [], numberStart: 5 });
    const { rec, view } = record(d, 10);
    const numbers = rec.texts.filter((t) => /^\d+$/.test(t.text));
    expect(numbers.map((t) => t.text)).toEqual(["10", "20", "30"]);
    numbers.forEach((label) => {
      const i = Number(label.text) - 5;
      const sx = d.x[i] * view.scale + view.ox, sy = d.y[i] * view.scale + view.oy;
      // The label's box sits 0.6 radii off the disk, so its center is 2 to 2.3 radii from the nucleotide's.
      const away = Math.hypot(label.x - sx, label.y - sy) / (d.nodeR * view.scale);
      expect(away).toBeGreaterThan(1.95);
      expect(away).toBeLessThan(2.3);
      for (let j = 0; j < d.x.length; j++) {
        expect(Math.hypot(label.x - (d.x[j] * view.scale + view.ox), label.y - (d.y[j] * view.scale + view.oy))).toBeGreaterThan(d.nodeR * view.scale);
      }
    });
  });
});

describe("display settings", () => {
  const theme = THEMES[1];
  const result = () => engine.layout("(((....)))", { diagram: "standard", exterior: "auto" });
  const shot = (settings: Look["settings"], style: Style = "disks", extra: Partial<Drawing> = {}) => {
    const layout = result();
    const d: Drawing = { ...toDrawing(layout, layout.x, layout.y, { overlapping: [], sequence: "GGGAAAACCC" }), ...extra };
    const scale = 12 / d.nodeR, b = bounds(d);
    const view = { scale, ox: WIDTH / 2 - ((b.minX + b.maxX) / 2) * scale, oy: HEIGHT / 2 - ((b.minY + b.maxY) / 2) * scale };
    const rec = new Recorder();
    const coloring = colorize("base", { pairMap: d.pairMap, sequence: d.sequence }, theme.dark);
    const lod = paint(rec as unknown as CanvasRenderingContext2D, d, view, theme, WIDTH, HEIGHT, { style, coloring, settings });
    // As given on a disk, and as drawn bare on the canvas.
    return { rec, lod, colors: new Set([...coloring.palette, ...coloring.palette.map((color) => legible(color, theme.canvas))]), scale };
  };
  const disks = (rec: Recorder, colors: Set<string>) => rec.fills.filter((f) => colors.has(f.style)).flatMap((f) => f.path.arcs);
  const backbone = (rec: Recorder) => rec.strokes.find((p) => p.path.lines.length === 9 && p.path.moves.length === 1);
  const rungs = (rec: Recorder) => rec.strokes.filter((p) => p.path.moves.length === 3 && p.path.lines.length === 3);
  const letters = (rec: Recorder) => rec.texts.filter((t) => /^[ACGU]$/.test(t.text));

  it("sizes the circles without changing the level of detail", () => {
    const plain = shot({}), small = shot({ sphere_pct: 40 });
    expect(disks(plain.rec, plain.colors).every((a) => close(a.r, 12))).toBe(true);
    expect(disks(small.rec, small.colors).length).toBe(10);
    expect(disks(small.rec, small.colors).every((a) => close(a.r, 4.8))).toBe(true);
    expect(small.lod).toBe(2);
    expect(letters(small.rec).length).toBe(10);
  });

  it("hides circles, backbone and pairs when their layer is off", () => {
    const symbol = [{ i: 0, j: 9, kind: "nested", bond: "gc", symbol: "gc_cis_wc" }] as Drawing["pairs"];
    const off = shot({ show_spheres: false, show_backbone: false, show_pairs: false }, "disks", { crossingPairs: [[3, 6]], pairs: symbol });
    expect(off.rec.strokes.filter((p) => p.path.moves.length === 2)).toEqual([]); // nor the GC double line
    expect(shot({}, "disks", { pairs: symbol }).rec.strokes.filter((p) => p.path.moves.length === 2).length).toBe(2); // the two plain rungs, and the double line
    // No circles: the letters stand alone in their base color, on a mask.
    expect(disks(off.rec, off.colors)).toEqual([]);
    expect(letters(off.rec).length).toBe(10);
    expect(letters(off.rec).every((t) => off.colors.has(t.style))).toBe(true);
    expect(backbone(off.rec)).toBeUndefined();
    expect(rungs(off.rec)).toEqual([]);
    expect(off.rec.strokes.filter((p) => p.dash.length > 0)).toEqual([]);
    const on = shot({}, "disks", { crossingPairs: [[3, 6]] });
    expect(backbone(on.rec)).toBeDefined();
    expect(rungs(on.rec).length).toBe(1);
    expect(on.rec.strokes.filter((p) => p.dash.length > 0).length).toBe(1);
    // Without a sequence there is nothing to stand alone: no shapes at all, and the trace keeps its line.
    const bare = shot({ show_spheres: false }, "disks", { sequence: undefined });
    expect(bare.rec.fills.filter((f) => f.path.arcs.length > 0)).toEqual([]);
    const trace = shot({ show_spheres: false }, "trace");
    expect(trace.rec.strokes.filter((p) => trace.colors.has(p.style)).length).toBeGreaterThan(0);
    expect(letters(trace.rec)).toEqual([]);
  });

  it("scales and dashes the lines", () => {
    const plain = shot({}), wide = shot({ backbone_pct: 200, pair_pct: 50, backbone_style: "dash" });
    expect(backbone(wide.rec)!.width).toBeCloseTo(2 * backbone(plain.rec)!.width, 9);
    const [dash, gap] = backbone(wide.rec)!.dash;
    expect(dash / gap).toBeCloseTo(4 / 3, 9);
    expect(dash).toBeLessThanOrEqual(4 * backbone(wide.rec)!.width);
    expect(backbone(plain.rec)!.dash).toEqual([]);
    expect(rungs(wide.rec)[0].width).toBeCloseTo(0.5 * rungs(plain.rec)[0].width, 9);
    expect(rungs(wide.rec)[0].dash).toEqual([]); // the dash does not leak onto the pairs
    const dotted = backbone(shot({ backbone_style: "dot" }).rec)!;
    expect(dotted.dash[0]).toBeLessThan(dotted.dash[1]);
    expect(backbone(shot({ backbone_color: "#ff0000" }).rec)!.style).toBe("#ff0000");
    const fat = backbone(shot({ backbone_style: "dot", backbone_pct: 300 }).rec)!;
    expect(fat.dash[1]).toBeGreaterThanOrEqual(2 * fat.width); // however wide, the dots stay apart
  });

  it("sets the letters' font, weight and size", () => {
    const size = (rec: Recorder) => Number(letters(rec)[0].font.match(/([\d.]+)px/)![1]);
    const plain = shot({}).rec, changed = shot({ letter_font: "mono", letter_bold: false, letter_pct: 50 }).rec;
    expect(letters(plain)[0].font).toMatch(/^600 .*sans-serif$/);
    expect(letters(changed)[0].font).toMatch(/^400 .*monospace$/);
    expect(size(changed)).toBeCloseTo(size(plain) / 2, 1);
    expect(letters(shot({}, "letters").rec)[0].font).toMatch(/^700 /);
  });

  it("numbers at the chosen interval, or not at all", () => {
    const numbers = (extra: Partial<Drawing>) => shot({}, "disks", extra).rec.texts.filter((t) => /^\d+$/.test(t.text)).map((t) => t.text);
    expect(numbers({})).toEqual(["10"]);
    expect(numbers({ numberEvery: 5 })).toEqual(["5", "10"]);
    expect(numbers({ numberEvery: 0 })).toEqual([]);
  });
});

describe("hitTest", () => {
  it("finds the nucleotide under the pointer and nothing in empty space", () => {
    const random = mulberry32(99);
    for (const { drawing, label } of cases) {
      if (drawing.overlapping.length) continue; // coincident nucleotides have no single answer
      const n = drawing.x.length;
      for (const view of views(drawing)) {
        for (let k = 0; k < Math.min(n, 25); k++) {
          const i = Math.floor(random() * n);
          expect(hitTest(drawing, view, drawing.x[i] * view.scale + view.ox, drawing.y[i] * view.scale + view.oy), label).toBe(i);
        }
        const b = bounds(drawing);
        const far = (b.maxX + 10 * drawing.nodeR + 50 / view.scale) * view.scale + view.ox;
        expect(hitTest(drawing, view, far, b.minY * view.scale + view.oy)).toBe(-1);
      }
    }
  });
  it("agrees with a brute-force nearest search at random points", () => {
    const random = mulberry32(5);
    for (const { drawing } of cases) {
      const view = fitView(drawing, WIDTH, HEIGHT);
      for (let k = 0; k < 40; k++) {
        const sx = random() * WIDTH, sy = random() * HEIGHT;
        const reach = Math.max(drawing.nodeR * view.scale, 6);
        let best = -1, bestDistance = reach;
        for (let i = 0; i < drawing.x.length; i++) {
          const distance = Math.hypot(drawing.x[i] * view.scale + view.ox - sx, drawing.y[i] * view.scale + view.oy - sy);
          if (distance <= bestDistance) {
            bestDistance = distance;
            best = i;
          }
        }
        expect(hitTest(drawing, view, sx, sy)).toBe(best);
      }
    }
  });
});
