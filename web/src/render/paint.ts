/** Canvas2D drawing of one laid-out structure, with level of detail by on-screen node radius. */
import { DEFAULT_VIEW, type Highlight, type View as ViewSettings } from "../model/annotations";
import type { DrawnPair } from "../model/model";
import { clearestSpot, labelHalf, numberLabels, type NumberLabel } from "../model/numbers";
import { crossingMarks, segmentsOf, type CrossingMarks, type Point } from "./crossings";
import { PAIR_SYMBOLS, type Marker, type PairSymbol } from "../model/pairs";
import type { LayoutResult, RoutedLine } from "../engine/core";
import { legible, type Coloring } from "./color";

export const STYLES = ["disks", "rings", "letters", "trace"] as const;
export type Style = (typeof STYLES)[number];

/** How the nucleotides are colored and drawn. */
export interface Look {
  coloring: Coloring;
  style: Style;
  /** The document's display settings; anything left out takes its default. */
  settings?: Partial<Settings>;
  /** Cut holes where the canvas color would mask the lines beneath: for an image with no background. */
  cutout?: boolean;
  /** An exported image: the whole drawing at one fixed size, which keeps its letters however small. */
  whole?: boolean;
}

/** The saved display settings the painter honors. */
export type Settings = Pick<
  ViewSettings,
  "sphere_pct" | "letter_pct" | "backbone_pct" | "pair_pct" | "show_spheres" | "show_letters" | "show_backbone" | "show_pairs" | "backbone_style" | "backbone_color" | "letter_font" | "letter_bold"
>;

export interface Drawing {
  x: Float64Array;
  y: Float64Array;
  pairMap: Int32Array;
  nodeR: number;
  sequence?: string;
  /** Last nucleotide of every strand but the final one: the backbone stops there. */
  strandEnds?: readonly number[];
  crossingPairs: [number, number][];
  routedLines: RoutedLine[];
  /** Nucleotides in an overlap, drawn with a red ring. */
  overlapping: number[];
  /** Pairs drawn as arches above the line (the arc plot). */
  arches: boolean;
  /** Selected nucleotides, ringed in the accent color. */
  selected?: Iterable<number>;
  /** Nucleotides whose partner differs between the target structure and the predicted fold, haloed in amber. */
  differing?: number[];
  /** The point a selected helix rotates about. */
  pivot?: [number, number] | null;
  /** Highlighted groups, each a soft band under its nucleotides. */
  highlights?: Highlight[];
  /** Pairs with their symbols; without it every pair is a plain rung. */
  pairs?: DrawnPair[];
  /** The number shown on the first nucleotide (default 1). */
  numberStart?: number;
  /** Number every this many positions; 0 for none, left out to go by length. */
  numberEvery?: number;
}

const screenLines = new WeakMap<LayoutResult, RoutedLine[]>();

/**
 * A layout as the painter draws it. The engine's y axis points up and the
 * screen's points down, so y is negated here and nowhere else: `Drawing`
 * coordinates are screen-oriented, and `toEngine` maps a point back.
 */
export function toDrawing(
  layout: LayoutResult, x: Float64Array, y: Float64Array,
  rest: Pick<Drawing, "sequence" | "strandEnds" | "overlapping" | "selected" | "differing" | "pivot" | "highlights" | "pairs" | "numberStart" | "numberEvery">,
): Drawing {
  let routedLines = screenLines.get(layout);
  if (!routedLines) {
    routedLines = layout.routedLines.map((line) => ({ ...line, points: line.points.map((value, k) => (k % 2 ? -value : value)) }));
    screenLines.set(layout, routedLines);
  }
  return {
    ...rest,
    x,
    y: y.map((value) => -value),
    pairMap: layout.pairMap,
    nodeR: layout.nodeR,
    crossingPairs: layout.crossingPairs,
    routedLines,
    arches: layout.diagram === "arc_plot",
    pivot: rest.pivot && [rest.pivot[0], -rest.pivot[1]],
  };
}

/** The colors a drawing is painted in, read from the page's own where `element` sits. */
export function themeOf(element: Element, dark: boolean): Theme {
  const css = getComputedStyle(element);
  const token = (key: string) => css.getPropertyValue(key).trim();
  return { dark, canvas: token("--canvas"), ink: token("--ink"), faint: token("--faint"), red: token("--red"), amber: token("--amber"), accent: token("--accent") };
}

/** The engine-space point under a screen point. */
export function toEngine(v: View, sx: number, sy: number): [number, number] {
  return [(sx - v.ox) / v.scale, -(sy - v.oy) / v.scale];
}

/** World → screen: `sx = x * scale + ox`, `sy = y * scale + oy`. */
export interface View {
  scale: number;
  ox: number;
  oy: number;
}

export interface Theme {
  dark: boolean;
  canvas: string;
  ink: string;
  faint: string;
  red: string;
  amber: string;
  accent: string;
}

const TAU = 2 * Math.PI;
/** Width of a highlight tube, in node radii: wider than a pair is long, so the two strands of a helix join into one band with no slit between. */
const HIGHLIGHT_WIDTH = 3.2;

/** The box around everything drawn at a position: nucleotide centers and routed pseudoknot lines. */
export function bounds(d: Pick<Drawing, "x" | "y"> & Partial<Pick<Drawing, "routedLines">>): { minX: number; minY: number; maxX: number; maxY: number } {
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
  const add = (x: number, y: number) => {
    minX = Math.min(minX, x);
    maxX = Math.max(maxX, x);
    minY = Math.min(minY, y);
    maxY = Math.max(maxY, y);
  };
  for (let i = 0; i < d.x.length; i++) add(d.x[i], d.y[i]);
  for (const line of d.routedLines ?? []) {
    for (let k = 0; k < line.points.length; k += 2) add(line.points[k], line.points[k + 1]);
  }
  return { minX, minY, maxX, maxY };
}

/** `bounds` grown to what is drawn above the nucleotides: an arc plot's arches rise by half the widest pair's span. */
export function extent(d: Drawing): ReturnType<typeof bounds> {
  const b = bounds(d);
  return d.arches ? { ...b, minY: b.minY - (b.maxX - b.minX) / 2 } : b;
}

/** The view that fits the drawing in a `width × height` canvas with a margin; `labels` fits its end and number labels too. */
export function fitView(d: Drawing, width: number, height: number, margin = 48, labels = false): View {
  if (!d.x.length) return { scale: 1, ox: width / 2, oy: height / 2 };
  const b = extent(d), R = d.nodeR;
  const box = labels ? inkExtent(d) : { minX: b.minX - R, minY: b.minY - R, maxX: b.maxX + R, maxY: b.maxY + R };
  const pad = Math.min(margin, width / 8, height / 8);
  const scale = Math.min((width - 2 * pad) / Math.max(box.maxX - box.minX, 1 + 2 * R), (height - 2 * pad) / Math.max(box.maxY - box.minY, 1 + 2 * R), 4);
  return {
    scale,
    ox: width / 2 - ((box.minX + box.maxX) / 2) * scale,
    oy: height / 2 - ((box.minY + box.maxY) / 2) * scale,
  };
}

interface Beside {
  key: unknown[];
  marks: CrossingMarks;
  ends: { x: number; y: number; text: string }[];
  numbers: NumberLabel[];
}

const besides = new WeakMap<Float64Array, Beside>();

/**
 * What sits beside the nucleotides, in layout coordinates: the pseudoknot
 * marks, then 5′ and 3′ at the ends of every strand, then the position
 * numbers, each label clear of what was placed before it. Placed once per
 * geometry (`y` is new whenever it changes) and set of strands, pairs and numbering.
 */
function besideOf(d: Drawing): Beside {
  const n = d.x.length, R = d.nodeR;
  const every = d.numberEvery || numberingInterval(n), start = d.numberStart ?? 1;
  const key = [d.strandEnds, d.crossingPairs, d.routedLines, every, start];
  let placed = besides.get(d.y);
  if (placed && placed.key.every((value, k) => value === key[k])) return placed;
  const marks = crossingMarks(d, d.crossingPairs, d.routedLines);
  const breaks = d.strandEnds ?? [];
  // Every line drawn, for labels to keep off: pseudoknot marks, backbone, pairs.
  const lines = segmentsOf(marks);
  for (let i = 0; i < n; i++) {
    if (i + 1 < n && !breaks.includes(i)) lines.push([d.x[i], d.y[i], d.x[i + 1], d.y[i + 1]]);
    if (d.pairMap[i] > i) lines.push([d.x[i], d.y[i], d.x[d.pairMap[i]], d.y[d.pairMap[i]]]);
  }
  const ends: Beside["ends"] = [];
  // An end label points away from its strand unless a nucleotide, a line or another end label is in the way,
  // and stays nearest its own nucleotide: where two strands meet, each end is told from the other's.
  const field = { x: d.x, y: d.y, nodeR: R, labels: ends, lines };
  const end = (i: number, toward: number, text: string) => {
    const dx = d.x[i] - d.x[toward], dy = d.y[i] - d.y[toward], length = Math.hypot(dx, dy) || 1;
    const { x, y } = clearestSpot(field, i, text.length, dx / length, dy / length, true);
    ends.push({ x, y, text });
  };
  // A strand of one nucleotide has no direction to label.
  [-1, ...breaks].forEach((before, k) => {
    const first = before + 1, last = breaks[k] ?? n - 1;
    if (last > first) end(first, first + 1, "5′"), end(last, last - 1, "3′");
  });
  // The ends carry 5′ and 3′, so only the interval is numbered.
  const numbers = numberLabels({ x: d.x, y: d.y, nodeR: R, pairMap: d.pairMap, strandEnds: d.strandEnds }, every, start, ends, lines);
  besides.set(d.y, (placed = { key, marks, ends, numbers }));
  return placed;
}

/** The box around all that is drawn: disks, pseudoknot marks, labels, an arc plot's arches. */
export function inkExtent(d: Drawing): ReturnType<typeof bounds> {
  // The pseudoknot marks stand in for the routed lines, which are not all drawn.
  const b = extent({ ...d, routedLines: [] }), R = d.nodeR;
  let [minX, minY, maxX, maxY] = [b.minX - R, b.minY - R, b.maxX + R, b.maxY + R];
  const add = (x: number, y: number, halfWidth = 0, halfHeight = 0) => {
    [minX, minY, maxX, maxY] = [Math.min(minX, x - halfWidth), Math.min(minY, y - halfHeight), Math.max(maxX, x + halfWidth), Math.max(maxY, y + halfHeight)];
  };
  const { marks, ends, numbers } = besideOf(d);
  for (const line of [...marks.runs, ...marks.links]) for (const [x, y] of line) add(x, y);
  for (const label of [...ends, ...numbers]) add(label.x, label.y, ...labelHalf(R, label.text.length));
  return { minX, minY, maxX, maxY };
}

/** Add `line` to the path, its corners rounded by up to `radius`; points map to the screen through `at`. */
function roundedLine(c: CanvasRenderingContext2D, line: readonly Point[], radius: number, at: (p: Point) => Point) {
  const points = line.map(at);
  c.moveTo(...(points[0] as [number, number]));
  for (let k = 1; k + 1 < points.length; k++) {
    const [px, py] = points[k - 1], [x, y] = points[k], [nx, ny] = points[k + 1];
    const before = Math.hypot(x - px, y - py), after = Math.hypot(nx - x, ny - y);
    const cut = Math.min(radius, before / 2, after / 2);
    if (cut < 1e-9) continue;
    c.lineTo(x + ((px - x) / before) * cut, y + ((py - y) / before) * cut);
    c.quadraticCurveTo(x, y, x + ((nx - x) / after) * cut, y + ((ny - y) / after) * cut);
  }
  c.lineTo(...(points[points.length - 1] as [number, number]));
}

/** The smallest font, in pixels, at which letters are drawn on screen. */
const SMALLEST_LETTER = 5.2;
/** How much of the ink a position number is drawn in. */
const NUMBER_INK = 0.7;
/** The radius a letter standing alone keeps clear of lines, in font sizes: half its diagonal. */
const LETTER_ROOM = 0.42;
/** Half the size of a pair marker when there is room, and the width of its outline, in node radii. */
const MARKER_RADII = 0.36, MARKER_LINE = 0.13;
/** How far from the middle of the pair each of two markers is centered, and how far a marker reaches along the pair (the triangle's tip), in marker sizes. */
const MARKER_SHIFT = 1.3, MARKER_REACH = 1.25;
/** How far `symbol`'s markers reach from the middle of the pair, in marker sizes. */
const markerReach = (symbol: PairSymbol) => (symbol.markers.length === 2 ? MARKER_SHIFT + MARKER_REACH : MARKER_REACH);
/**
 * The distance across a pair, in node radii, at which `symbol`'s markers are drawn full size between two
 * disks: a disk, two outline widths of clearance and the markers' reach, either side of the middle.
 */
export const symbolSpan = (symbol: PairSymbol): number => (symbol.markers.length ? 2 * (1 + 2 * MARKER_LINE + MARKER_RADII * markerReach(symbol)) : 0);

/** One marker of a pair symbol, centered on `(x, y)`; the triangle points along `(ux, uy)`. */
function marker(c: CanvasRenderingContext2D, shape: Marker, x: number, y: number, size: number, ux: number, uy: number) {
  if (shape === "circle") {
    c.moveTo(x + size, y);
    c.arc(x, y, size, 0, TAU);
    return;
  }
  const corners = shape === "square" ? [[1, 1], [-1, 1], [-1, -1], [1, -1]] : [[1.25, 0], [-0.85, 1.1], [-0.85, -1.1]];
  corners.forEach(([along, across], k) => {
    const px = x + (along * ux - across * uy) * size, py = y + (along * uy + across * ux) * size;
    k ? c.lineTo(px, py) : c.moveTo(px, py);
  });
  c.closePath();
}

/** Numbering interval by length (the editor's display defaults). */
export function numberingInterval(n: number): number {
  return n < 300 ? 10 : n < 1000 ? 20 : n < 3000 ? 50 : 100;
}

/** Index of the nucleotide under a screen point, or -1. */
export function hitTest(d: Drawing, v: View, sx: number, sy: number): number {
  const wx = (sx - v.ox) / v.scale, wy = (sy - v.oy) / v.scale;
  const reach = Math.max(d.nodeR, 6 / v.scale);
  let best = -1, bestD = reach * reach;
  for (let i = 0; i < d.x.length; i++) {
    const dx = d.x[i] - wx, dy = d.y[i] - wy, dd = dx * dx + dy * dy;
    if (dd <= bestD) {
      bestD = dd;
      best = i;
    }
  }
  return best;
}

/** Draws the structure; returns the level of detail used (0 lines, 1 shapes, 2 shapes + labels). */
export function paint(
  c: CanvasRenderingContext2D, d: Drawing, v: View, theme: Theme, width: number, height: number, look: Look, hover = -1,
): number {
  const n = d.x.length;
  const s = v.scale;
  const X = (i: number) => d.x[i] * s + v.ox;
  const Y = (i: number) => d.y[i] * s + v.oy;
  const set: Settings = { ...DEFAULT_VIEW, ...look.settings };
  // Level of detail goes by the layout's node size, so resizing the circles never hides the labels.
  const lod = d.nodeR * s < 1.8 ? 0 : d.nodeR * s < 6 ? 1 : 2;
  const R = (d.nodeR * s * set.sphere_pct) / 100;
  const visible = (i: number) => {
    const px = X(i), py = Y(i);
    return px > -R && px < width + R && py > -R && py < height + R;
  };

  // With the circles off, the letters stand alone (or only the backbone is left).
  const wanted: Style = set.show_spheres || look.style === "trace" ? look.style : "letters";
  // The letters' font size in radii: on their own they are the nucleotide, so they are larger.
  const letterSize = ((wanted === "letters" ? 1.75 : wanted === "rings" ? 1.05 : 1.15) * set.letter_pct) / 100;
  // Letters need to be switched on, a sequence and, on screen, a size that reads; without any of them they fall
  // back to disks. An exported image is not a zoom level: it keeps its letters at any size.
  const lettered = set.show_letters && d.sequence !== undefined && lod > 1 && (look.whole || R * letterSize > SMALLEST_LETTER);
  const style: Style = wanted === "letters" && !lettered ? "disks" : wanted;
  const { index, inks } = look.coloring;
  // Without a disk behind it, a color has to show against the canvas itself.
  const palette = style === "disks" && lod > 0 ? look.coloring.palette : look.coloring.palette.map((color) => legible(color, theme.canvas));
  // Visible nucleotides by palette slot: one path per color, not per nucleotide.
  const slots: number[][] = palette.map(() => []);
  for (let i = 0; i < n; i++) if (visible(i)) slots[index[i]].push(i);
  // Too small for shapes, or the trace style: the backbone itself carries the color.
  const trace = lod === 0 || look.style === "trace";
  const strandEnds = new Set(d.strandEnds);
  /** Whether `i` is the 5′ end, or the 3′ end, of its strand. */
  const starts = (i: number) => i === 0 || strandEnds.has(i - 1);
  const ends = (i: number) => i === n - 1 || strandEnds.has(i);

  /** Fill the path with the canvas color, hiding the lines beneath; in an image with no background, cut them away instead. */
  const mask = () => {
    if (look.cutout) c.globalCompositeOperation = "destination-out";
    c.fill();
    c.globalCompositeOperation = "source-over";
  };

  c.clearRect(0, 0, width, height);
  c.lineCap = "round";
  c.lineJoin = "round";

  // Backbone.
  // The format's default color stands for "the theme's"; any other is the user's choice.
  c.strokeStyle = set.backbone_color !== DEFAULT_VIEW.backbone_color ? set.backbone_color : theme.dark ? "#616966" : "#888f8c";
  c.lineWidth = (Math.max(0.7, 2.2 * s) * set.backbone_pct) / 100;
  c.beginPath();
  for (let i = 0; i < n; i++) starts(i) ? c.moveTo(X(i), Y(i)) : c.lineTo(X(i), Y(i));
  if (!trace && set.show_backbone) {
    c.save();
    if (set.backbone_style !== "solid") {
      // The pattern goes by the line's width until that no longer fits the step between neighbors: a dash and its gap, or three dots, per step.
      const step = 2 * d.nodeR * s;
      if (set.backbone_style === "dash") {
        const unit = Math.min(c.lineWidth, step / 7);
        c.setLineDash([4 * unit, 3 * unit]);
        c.lineCap = "butt";
      } else {
        const period = Math.min(2.5 * c.lineWidth, step / 3);
        c.lineWidth = Math.min(c.lineWidth, period / 2);
        c.setLineDash([0.01, period]);
      }
    }
    c.stroke();
    c.restore();
  }

  // Pair symbols need room: when zoomed in, a pair that is more than a plain rung is drawn on its own.
  const symbols: { i: number; j: number; symbol: PairSymbol }[] = [];
  if (lod === 2 && !d.arches && set.show_pairs) {
    for (const pair of d.pairs ?? []) {
      const symbol = PAIR_SYMBOLS.get(pair.symbol);
      if (symbol && pair.kind === "nested" && pair.symbol !== "line" && (visible(pair.i) || visible(pair.j))) symbols.push({ i: pair.i, j: pair.j, symbol });
    }
  }
  const own = new Set(symbols.map((pair) => pair.i));

  // Base pairs: rungs, or arches in the arc plot.
  const rung = theme.dark ? "#6c7873" : "#7a8480";
  const rungWidth = (Math.max(0.6, 1.6 * s) * set.pair_pct) / 100;
  c.strokeStyle = rung;
  c.lineWidth = rungWidth;
  c.beginPath();
  for (let i = 0; i < n; i++) {
    const j = d.pairMap[i];
    if (j <= i || own.has(i) || !set.show_pairs) continue;
    if (d.arches) {
      const r = Math.abs(X(j) - X(i)) / 2;
      c.moveTo(X(j), Y(j));
      c.arc((X(i) + X(j)) / 2, Y(i), r, 0, Math.PI, true);
    } else {
      c.moveTo(X(i), Y(i));
      c.lineTo(X(j), Y(j));
    }
  }
  c.stroke();

  if (symbols.length) {
    // Rungs: a wide one ("large") or two parallel lines; markers stand alone, with no line behind them.
    const split = 0.2 * R;
    for (const wide of [false, true]) {
      c.lineWidth = wide ? 2.4 * rungWidth : rungWidth;
      c.beginPath();
      for (const { i, j, symbol } of symbols) {
        if ((symbol.key === "large") !== wide || symbol.markers.length) continue;
        const length = Math.hypot(X(j) - X(i), Y(j) - Y(i)) || 1;
        const ox = (-(Y(j) - Y(i)) / length) * split, oy = ((X(j) - X(i)) / length) * split;
        for (const side of symbol.lines === 2 ? [-1, 1] : [0]) {
          c.moveTo(X(i) + side * ox, Y(i) + side * oy);
          c.lineTo(X(j) + side * ox, Y(j) + side * oy);
        }
      }
      c.stroke();
    }
  }

  // Pseudoknot pairs: a solid line beside each run of a stack, one dashed line joining the two.
  if (set.show_pairs && (d.crossingPairs.length || d.routedLines.length)) {
    const marks = besideOf(d).marks;
    const at = ([px, py]: Point): Point => [px * s + v.ox, py * s + v.oy];
    c.save();
    c.lineWidth = Math.max(0.8, 2 * s);
    c.strokeStyle = theme.dark ? "#8fa7b8" : "#5f7f99";
    c.beginPath();
    for (const line of marks.runs) roundedLine(c, line, R, at);
    c.stroke();
    c.setLineDash([5 * Math.max(s, 0.4), 4 * Math.max(s, 0.4)]);
    c.beginPath();
    for (const line of marks.links) roundedLine(c, line, R, at);
    c.stroke();
    c.restore();
  }

  // Highlights: one soft tube per group, following the backbone through each run of its nucleotides, at every level of detail.
  for (const group of d.highlights ?? []) {
    const marked = new Set(group.indices);
    c.strokeStyle = group.color;
    c.lineWidth = Math.max(HIGHLIGHT_WIDTH * R, 7);
    c.lineCap = c.lineJoin = "round";
    c.globalAlpha = 0.4;
    c.beginPath();
    for (const i of group.indices) {
      if (i >= n || (marked.has(i - 1) && !starts(i))) continue; // each run is drawn from its first nucleotide
      let end = i;
      while (!ends(end) && marked.has(end + 1)) end++;
      // A smooth curve through every nucleotide of the run (Catmull-Rom), so the band bends like a tube instead of in straight pieces.
      c.moveTo(X(i), Y(i));
      if (end === i) c.lineTo(X(i) + 0.01, Y(i)); // one nucleotide: a round dot (a line of no length is not drawn at all)
      for (let k = i; k < end; k++) {
        const before = Math.max(k - 1, i), after = Math.min(k + 2, end);
        c.bezierCurveTo(X(k) + (X(k + 1) - X(before)) / 6, Y(k) + (Y(k + 1) - Y(before)) / 6, X(k + 1) - (X(after) - X(k)) / 6, Y(k + 1) - (Y(after) - Y(k)) / 6, X(k + 1), Y(k + 1));
      }
      // A small hairpin loop inside the run would leave a speck of background at its middle: a dot there closes it.
      for (let k = i; k < end; k++) {
        const partner = d.pairMap[k];
        if (partner <= k || partner > end) continue;
        let inner = true;
        for (let m = k + 1; m < partner && inner; m++) inner = d.pairMap[m] < 0;
        if (!inner) continue;
        let cx = 0, cy = 0;
        for (let m = k; m <= partner; m++) [cx, cy] = [cx + X(m) / (partner - k + 1), cy + Y(m) / (partner - k + 1)];
        if (Math.hypot(X(k) - cx, Y(k) - cy) > c.lineWidth) continue; // a wide loop keeps its open middle
        c.moveTo(cx, cy);
        c.lineTo(cx, cy);
      }
    }
    c.stroke();
    c.globalAlpha = 1;
  }

  // Halos under the shapes: amber where target and fold differ, then the selection in the accent color.
  const ring = Math.max(R + 3.2 * Math.max(s, 0.5), 3.5);
  for (const [list, color] of [[d.differing ?? [], theme.amber], [[...(d.selected ?? [])], theme.accent]] as const) {
    const shown = list.filter(visible);
    if (!shown.length) continue;
    c.fillStyle = color;
    c.globalAlpha = 0.9;
    c.beginPath();
    for (const i of shown) {
      c.moveTo(X(i) + ring, Y(i));
      c.arc(X(i), Y(i), ring, 0, TAU);
    }
    c.fill();
    c.globalAlpha = 1;
  }
  if (d.pivot) {
    const px = d.pivot[0] * s + v.ox, py = d.pivot[1] * s + v.oy;
    c.strokeStyle = theme.accent;
    c.lineWidth = 1.5;
    c.beginPath();
    c.arc(px, py, 5, 0, TAU);
    c.moveTo(px - 9, py);
    c.lineTo(px + 9, py);
    c.moveTo(px, py - 9);
    c.lineTo(px, py + 9);
    c.stroke();
  }

  const circles = (list: number[], radius: number) => {
    c.beginPath();
    for (const i of list) {
      c.moveTo(X(i) + radius, Y(i));
      c.arc(X(i), Y(i), radius, 0, TAU);
    }
  };
  // Each nucleotide's stretch of backbone (midpoint to midpoint) in its color.
  if (trace) {
    c.lineWidth = lod === 0 ? Math.max(1, 2.2 * s) : Math.max(1.5, 0.9 * R);
    slots.forEach((list, slot) => {
      if (!list.length) return;
      c.strokeStyle = palette[slot];
      c.beginPath();
      for (const i of list) {
        const a = starts(i) ? i : i - 1, b = ends(i) ? i : i + 1;
        c.moveTo((X(a) + X(i)) / 2, (Y(a) + Y(i)) / 2);
        c.lineTo(X(i), Y(i));
        c.lineTo((X(i) + X(b)) / 2, (Y(i) + Y(b)) / 2);
      }
      c.stroke();
      // A strand of one nucleotide has no stretch to draw: a dot as wide as the line stands for it.
      c.fillStyle = palette[slot];
      circles(list.filter((i) => starts(i) && ends(i)), c.lineWidth / 2);
      c.fill();
    });
  }
  // The hovered nucleotide, ringed at every level of detail.
  const hoverRing = () => {
    if (hover < 0 || hover >= n) return;
    c.strokeStyle = theme.ink;
    c.lineWidth = Math.max(1.2, 2 * s);
    c.beginPath();
    c.arc(X(hover), Y(hover), Math.max(R + 2.6 * Math.max(s, 0.5), 4), 0, TAU);
    c.stroke();
  };
  // Overlaps, never silent: a red ring around each nucleotide in one, over the shapes so it shows where they pile up.
  const overlapRings = () => {
    if (!d.overlapping.length) return;
    c.strokeStyle = theme.red;
    c.lineWidth = Math.max(1.5, 0.16 * R);
    c.beginPath();
    for (const i of d.overlapping) {
      const r = Math.max(R, 2) + c.lineWidth;
      c.moveTo(X(i) + r, Y(i));
      c.arc(X(i), Y(i), r, 0, TAU);
    }
    c.stroke();
  };
  if (lod === 0) {
    overlapRings();
    hoverRing();
    return lod;
  }

  if (style === "disks" && !set.show_spheres) {
    // nothing to draw: no circles, and no room or no sequence for letters
  } else if (style === "disks") {
    c.lineWidth = Math.max(0.5, 1 * s);
    c.strokeStyle = theme.dark ? "rgba(0,0,0,.35)" : "rgba(0,0,0,.22)";
    slots.forEach((list, slot) => {
      if (!list.length) return;
      c.fillStyle = palette[slot];
      circles(list, R);
      c.fill();
      if (lod < 2) return;
      // The rim lies wholly on the disk: half of it on the canvas reads as a blur around the disk.
      circles(list, R - c.lineWidth / 2);
      c.stroke();
    });
  } else if (style !== "trace") {
    // Rings and letters sit on a canvas-colored disk that masks the lines beneath: a ring's own disk, or
    // the room a letter takes, so the backbone still shows between two letters.
    const ring = style === "rings" ? Math.max(1, 0.24 * R) : 0;
    c.fillStyle = theme.canvas;
    c.lineWidth = ring;
    for (const list of slots) {
      if (!list.length) continue;
      circles(list, style === "letters" ? Math.min(R, LETTER_ROOM * R * letterSize) : R - ring / 2);
      mask();
    }
    slots.forEach((list, slot) => {
      if (!list.length || !ring) return;
      c.strokeStyle = palette[slot];
      circles(list, R - ring / 2);
      c.stroke();
    });
  }

  overlapRings();

  // Pair markers: filled for cis, open for trans; two sit either side of the middle, the first toward the 5′ nucleotide.
  // They take the room between the two nucleotides as drawn (disks or rings, else their letters), less two outline
  // widths of clearance at each end (half a glyph's width is about a third of the font size); with no room, none is drawn.
  const shapeHalf = (style === "disks" || style === "rings") && set.show_spheres ? R : lettered && style !== "trace" ? 0.34 * R * letterSize : 0;
  const markerLine = Math.max(1, MARKER_LINE * R);
  c.strokeStyle = rung;
  c.lineWidth = markerLine;
  for (const filled of symbols.length ? [false, true] : []) {
    c.fillStyle = filled ? rung : theme.canvas;
    c.beginPath();
    for (const { i, j, symbol } of symbols) {
      if (symbol.filled !== filled || !symbol.markers.length) continue;
      const length = Math.hypot(X(j) - X(i), Y(j) - Y(i)) || 1;
      const ux = (X(j) - X(i)) / length, uy = (Y(j) - Y(i)) / length;
      const mx = (X(i) + X(j)) / 2, my = (Y(i) + Y(j)) / 2;
      const two = symbol.markers.length === 2;
      const size = Math.min(MARKER_RADII * R, (length / 2 - shapeHalf - 2 * markerLine) / markerReach(symbol));
      if (size <= 0) continue;
      symbol.markers.forEach((shape, k) => marker(c, shape, mx + ux * (two ? (k ? 1 : -1) * MARKER_SHIFT * size : 0), my + uy * (two ? (k ? 1 : -1) * MARKER_SHIFT * size : 0), size, ux, uy));
    }
    filled ? c.fill() : mask();
    c.stroke();
  }

  if (lod > 1) {
    c.textAlign = "center";
    c.textBaseline = "middle";
    if (lettered && style !== "trace") {
      const size = letterSize;
      const weight = !set.letter_bold ? 400 : style === "letters" ? 700 : 600;
      const family = set.letter_font === "mono" ? "ui-monospace, SFMono-Regular, Menlo, monospace" : "ui-sans-serif, system-ui, sans-serif";
      c.font = `${weight} ${(R * size).toFixed(1)}px ${family}`;
      slots.forEach((list, slot) => {
        c.fillStyle = style === "disks" ? inks[slot] : style === "letters" ? palette[slot] : theme.ink;
        for (const i of list) c.fillText(d.sequence![i], X(i), Y(i) + R * 0.06);
      });
    }
    // Position numbers, each beside its nucleotide on the side with the most room.
    // In the ink, lightened: quieter than the letters and still easy to read (over 4.5 to 1 on either canvas).
    c.fillStyle = theme.ink;
    c.globalAlpha = NUMBER_INK;
    c.font = `${Math.max(9, R * 0.95).toFixed(1)}px ui-monospace, SFMono-Regular, Menlo, monospace`;
    for (const label of d.numberEvery === 0 ? [] : besideOf(d).numbers) {
      if (visible(label.index)) c.fillText(label.text, label.x * s + v.ox, label.y * s + v.oy);
    }
    c.globalAlpha = 1;
    // 5′ / 3′ ends.
    if (n > 1) {
      c.fillStyle = theme.ink;
      c.font = `600 ${Math.max(10, R * 1.05).toFixed(1)}px ui-sans-serif, system-ui, sans-serif`;
      for (const label of besideOf(d).ends) c.fillText(label.text, label.x * s + v.ox, label.y * s + v.oy);
    }
  }

  hoverRing();
  return lod;
}
