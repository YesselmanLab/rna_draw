/** Pseudoknot pairs as drawn: stacked pairs bundled the way Rfam marks a pseudoknot. Mirrors `crossing_marks` in render_svg.cpp. */
import type { RoutedLine } from "../engine/core";
import type { Segment } from "../model/numbers";

export type Point = readonly [number, number];

/** Solid lines beside the runs of a stack, and the dashed lines between: one per stack or lone pair. */
export interface CrossingMarks {
  runs: Point[][];
  links: Point[][];
}

/** How far beside its nucleotides the line along a run sits, in radii. */
const RUN_LINE_RADII = 1.5;
/** How far from the nucleotides a dashed line keeps, in radii: a radius outside a run line where there is room, else beside it, else just off the nucleotides. */
const LINK_RADII = [RUN_LINE_RADII + 1, RUN_LINE_RADII, 1];

interface Link {
  five: number;
  three: number;
  /** From `five` to `three`. */
  path: Point[];
}

interface Chain {
  x: Float64Array;
  y: Float64Array;
  nodeR: number;
  pairMap: Int32Array;
}

const unit = (from: Point, to: Point): Point => {
  const length = Math.hypot(to[0] - from[0], to[1] - from[1]);
  return length < 1e-9 ? [0, 0] : [(to[0] - from[0]) / length, (to[1] - from[1]) / length];
};

/** Normal of the backbone at nucleotide `i` (its neighbours give the tangent). */
function backboneNormal({ x, y }: Chain, i: number): Point {
  const before = Math.max(i - 1, 0), after = Math.min(i + 1, x.length - 1);
  const [tx, ty] = unit([x[before], y[before]], [x[after], y[after]]);
  return [-ty, tx];
}

/**
 * The direction out of the closed loop nucleotide `i` lies in: away from the middle of the loop's
 * nucleotides. Undefined on the exterior loop, which has no inside.
 */
function outOfLoop(chain: Chain, i: number): Point | undefined {
  const { x, y, pairMap } = chain;
  let opener = i - 1;
  while (opener >= 0 && pairMap[opener] <= i) opener--;
  if (opener < 0) return undefined;
  const closer = pairMap[opener];
  let sumX = x[opener] + x[closer], sumY = y[opener] + y[closer], count = 2;
  for (let k = opener + 1; k < closer; k++) {
    [sumX, sumY, count] = [sumX + x[k], sumY + y[k], count + 1];
    // A helix leaving the loop adds its two nearest nucleotides and is stepped over.
    if (pairMap[k] > k && pairMap[k] < closer) [sumX, sumY, count, k] = [sumX + x[pairMap[k]], sumY + y[pairMap[k]], count + 1, pairMap[k]];
  }
  return unit([sumX / count, sumY / count], [x[i], y[i]]);
}

/** The line beside nucleotides `first..last`, on the side `toward` points to from `anchor`, covering its end nucleotides whole. */
function runLine(chain: Chain, first: number, last: number, anchor: number, toward: Point): Point[] {
  const { x, y, nodeR } = chain;
  const [ax, ay] = backboneNormal(chain, anchor);
  const offset = (ax * toward[0] + ay * toward[1] < 0 ? -1 : 1) * nodeR * RUN_LINE_RADII;
  const beside = (i: number, along: number): Point => {
    const [nx, ny] = backboneNormal(chain, i);
    return [x[i] + nx * offset + ny * along, y[i] + ny * offset - nx * along];
  };
  const line = [beside(first, -nodeR)];
  for (let i = first; i <= last; i++) line.push(beside(i, 0));
  line.push(beside(last, nodeR));
  return line;
}

/**
 * The line beside the run `first..last`: outside its loop, so the line joining it need not cross the loop
 * (a run on the exterior takes the side `toward`). Where that line would pass through other nucleotides
 * and the one on the other side would not, it takes the other side.
 */
function besideRun(squares: Squares, first: number, last: number, anchor: number, toward: Point): Point[] {
  const { chain } = squares;
  const [ox, oy] = outOfLoop(chain, anchor) ?? toward;
  const through = (line: Point[]) => line.some((to, k) => k > 0 && !clear(squares, line[k - 1], to, chain.nodeR));
  const outside = runLine(chain, first, last, anchor, [ox, oy]);
  if (!through(outside)) return outside;
  const inside = runLine(chain, first, last, anchor, [-ox, -oy]);
  return through(inside) ? outside : inside;
}

/** The pair of the stack `links[start, end)` whose path joins the runs: the routed one nearest the middle (it goes around the drawing), else the middle pair. */
function joiningLink(links: Link[], start: number, end: number): Link {
  const middle = start + ((end - start) >> 1);
  let best = middle, bestGap = Infinity;
  for (let k = start; k < end; k++) {
    if (links[k].path.length > 2 && Math.abs(k - middle) < bestGap) [best, bestGap] = [k, Math.abs(k - middle)];
  }
  return links[best];
}

/** The point halfway along `line`. */
function midpoint(line: Point[]): Point {
  const pieces = line.slice(1).map((to, k) => Math.hypot(to[0] - line[k][0], to[1] - line[k][1]));
  let left = pieces.reduce((sum, piece) => sum + piece, 0) / 2;
  for (let k = 0; k < pieces.length; k++) {
    if (pieces[k] >= left && pieces[k] > 1e-9) {
      const t = left / pieces[k];
      return [line[k][0] + (line[k + 1][0] - line[k][0]) * t, line[k][1] + (line[k + 1][1] - line[k][1]) * t];
    }
    left -= pieces[k];
  }
  return line[line.length - 1];
}

/** Unit vector from the nucleotide of `first..last` nearest `at` to `at`: straight out from a run to its line. */
function outward({ x, y }: Chain, first: number, last: number, at: Point): Point {
  let nearest = first;
  for (let i = first; i <= last; i++) {
    if (Math.hypot(x[i] - at[0], y[i] - at[1]) < Math.hypot(x[nearest] - at[0], y[nearest] - at[1])) nearest = i;
  }
  return unit([x[nearest], y[nearest]], at);
}

/**
 * Move the end `end` of `path` to `target`, a point on a run line that `out` points straight away from. The vertex
 * `next` shifts sideways with it, so a routed line's first piece keeps its direction; one leaving more than 45 degrees
 * off `out` first steps `step` straight out, so it never runs along the run line.
 */
function attach(path: Point[], end: number, next: number, target: Point, out: Point, step: number): void {
  if (path.length === 2) {
    path[end] = target;
    return;
  }
  const [ax, ay] = unit(path[end], path[next]);
  const length = Math.hypot(path[next][0] - path[end][0], path[next][1] - path[end][1]);
  const shifted = (start: Point) => (start[0] - path[end][0]) * ax + (start[1] - path[end][1]) * ay;
  let start: Point = [target[0] + out[0] * step, target[1] + out[1] * step];
  // The step needs a first piece long enough to take it.
  const stepsOut = ax * out[0] + ay * out[1] < Math.cos(Math.PI / 4) && shifted(start) < length;
  if (!stepsOut) start = target;
  const forward = shifted(start);
  path[next] = [path[next][0] + start[0] - path[end][0] - ax * forward, path[next][1] + start[1] - path[end][1] - ay * forward];
  path[end] = start;
  if (stepsOut && end === 0) path.unshift(target);
  else if (stepsOut) path.push(target);
}

/** A drawing cut into squares one radius wide, with the nucleotides in each: what lies near a point is found without a search. */
interface Squares {
  chain: Chain;
  left: number;
  top: number;
  columns: number;
  rows: number;
  held: number[][];
  /** The places a line may turn at, by how far it keeps from the nucleotides: found once for each distance. */
  turns: Map<number, { stops: Point[]; at: number[][] }>;
}

/** How many squares away two points can be and still be joined or too close: a line no longer than that is checked against these squares only. */
const REACH = Math.ceil(LINK_RADII[0] + 0.5);

function squaresOf(chain: Chain): Squares {
  const { x, y, nodeR } = chain;
  let left = Infinity, top = Infinity, right = -Infinity, bottom = -Infinity;
  for (let i = 0; i < x.length; i++) [left, top, right, bottom] = [Math.min(left, x[i]), Math.min(top, y[i]), Math.max(right, x[i]), Math.max(bottom, y[i])];
  // Room around the drawing for a line to go around it.
  const margin = 2 * REACH * nodeR;
  const columns = Math.ceil((right - left + 2 * margin) / nodeR) + 1, rows = Math.ceil((bottom - top + 2 * margin) / nodeR) + 1;
  const squares: Squares = { chain, left: left - margin, top: top - margin, columns, rows, held: Array.from({ length: columns * rows }, () => []), turns: new Map() };
  for (let i = 0; i < x.length; i++) squares.held[squareOf(squares, [x[i], y[i]])].push(i);
  return squares;
}

const squareOf = ({ chain, left, top, columns, rows }: Squares, [px, py]: Point): number =>
  Math.max(0, Math.min(rows - 1, Math.floor((py - top) / chain.nodeR))) * columns + Math.max(0, Math.min(columns - 1, Math.floor((px - left) / chain.nodeR)));

/** The squares within `REACH` of `square`. */
function* around({ columns, rows }: Squares, square: number): Generator<number> {
  const column = square % columns, row = (square - column) / columns;
  for (let r = Math.max(0, row - REACH); r <= Math.min(rows - 1, row + REACH); r++) {
    for (let c = Math.max(0, column - REACH); c <= Math.min(columns - 1, column + REACH); c++) yield r * columns + c;
  }
}

/**
 * Whether the piece `a`–`b` keeps `radius` from the center of every nucleotide. One nearer than that to an end
 * of the piece is only stayed out of, no deeper than that end already is: a line has to leave where it starts.
 */
function clear(squares: Squares, a: Point, b: Point, radius: number): boolean {
  const { x, y, nodeR } = squares.chain;
  const dx = b[0] - a[0], dy = b[1] - a[1], length2 = dx * dx + dy * dy || 1;
  const steps = Math.ceil(Math.hypot(dx, dy) / nodeR);
  for (let step = 0; step <= steps; step++) {
    for (const square of around(squares, squareOf(squares, [a[0] + (dx * step) / (steps || 1), a[1] + (dy * step) / (steps || 1)]))) {
      for (const i of squares.held[square]) {
        const t = Math.max(0, Math.min(1, ((x[i] - a[0]) * dx + (y[i] - a[1]) * dy) / length2));
        const fromEnd = Math.min(Math.hypot(x[i] - a[0], y[i] - a[1]), Math.hypot(x[i] - b[0], y[i] - b[1]));
        const allowed = fromEnd < radius ? Math.min(nodeR, fromEnd) : radius;
        if (Math.hypot(a[0] + t * dx - x[i], a[1] + t * dy - y[i]) < allowed * (1 - 1e-9)) return false;
      }
    }
  }
  return true;
}

/** How many backbone bonds and pairs the piece `a`–`b` crosses. */
function crossed(squares: Squares, a: Point, b: Point): number {
  const { x, y, nodeR, pairMap } = squares.chain;
  const side = (px: number, py: number, qx: number, qy: number, rx: number, ry: number) => Math.sign((qx - px) * (ry - py) - (qy - py) * (rx - px));
  const found = new Set<number>();
  const steps = Math.ceil(Math.hypot(b[0] - a[0], b[1] - a[1]) / nodeR);
  for (let step = 0; step <= steps; step++) {
    const along = step / (steps || 1);
    for (const square of around(squares, squareOf(squares, [a[0] + (b[0] - a[0]) * along, a[1] + (b[1] - a[1]) * along]))) {
      for (const i of squares.held[square]) {
        // A line from a nucleotide's own center crosses none of its lines.
        for (const j of [i + 1, i - 1, pairMap[i]]) {
          if (j < 0 || j >= x.length) continue;
          const apart = side(a[0], a[1], b[0], b[1], x[i], y[i]) * side(a[0], a[1], b[0], b[1], x[j], y[j]) < 0;
          if (apart && side(x[i], y[i], x[j], y[j], a[0], a[1]) * side(x[i], y[i], x[j], y[j], b[0], b[1]) < 0) found.add(Math.min(i, j) * x.length + Math.max(i, j));
        }
      }
    }
  }
  return found.size;
}

/** Whether `at` is `radius` from the center of every nucleotide. */
function free(squares: Squares, at: Point, radius: number): boolean {
  const { x, y } = squares.chain;
  return [...around(squares, squareOf(squares, at))].every((square) => squares.held[square].every((i) => Math.hypot(x[i] - at[0], y[i] - at[1]) >= radius));
}

/** The places a line keeping `radius` from the nucleotides may turn at; the first two are left for its ends. */
function turnsOf(squares: Squares, radius: number) {
  const { x, y, nodeR } = squares.chain;
  let turns = squares.turns.get(radius);
  if (turns) return turns;
  turns = { stops: [[0, 0], [0, 0]], at: squares.held.map(() => []) };
  squares.turns.set(radius, turns);
  const { stops, at } = turns;
  const add = (stop: Point) => free(squares, stop, radius) && at[squareOf(squares, stop)].push(stops.push(stop) - 1);
  for (let square = 0; square < at.length; square++) add([squares.left + ((square % squares.columns) + 0.5) * nodeR, squares.top + (Math.floor(square / squares.columns) + 0.5) * nodeR]);
  for (let i = 0; i + 1 < x.length; i++) {
    const [tx, ty] = unit([x[i], y[i]], [x[i + 1], y[i + 1]]), middle: Point = [(x[i] + x[i + 1]) / 2, (y[i] + y[i + 1]) / 2];
    // Where two nucleotides touch, the only way between them is straight across the middle of their bond.
    for (const side of [-nodeR, nodeR]) add([middle[0] - ty * side, middle[1] + tx * side]);
  }
  return turns;
}

/** How many backbone bonds and pairs `line` crosses. */
const crossings = (squares: Squares, line: Point[]) => line.slice(1).reduce((sum, to, k) => sum + crossed(squares, line[k], to), 0);

/**
 * A short way from `a` to `b` that keeps `radius` from the nucleotides. It steps between the free
 * square centers and, only when there is no way around, across a backbone bond or a pair;
 * the steps are then pulled into as few straight pieces as keep that far. Empty when there is none.
 */
function detour(squares: Squares, a: Point, b: Point, radius: number): Point[] {
  const { nodeR } = squares.chain;
  const { stops, at } = turnsOf(squares, radius);
  [stops[0], stops[1]] = [a, b];
  const ending = at[squareOf(squares, b)];
  ending.push(1);
  const span = (k: number, m: number) => Math.hypot(stops[k][0] - stops[m][0], stops[k][1] - stops[m][1]);
  // Crossing a bond or a pair costs more than the longest way around, so a line crosses one only when it must.
  const toll = stops.length * (REACH + 1) * 2 * nodeR;
  const cost = new Float64Array(stops.length).fill(Infinity), from = new Int32Array(stops.length);
  // The stops to go on from, nearest the end first: a heap of [cost so far + straight line to the end, stop].
  const open: [number, number][] = [[0, 0]];
  const swap = (k: number, m: number) => ([open[k], open[m]] = [open[m], open[k]]);
  cost[0] = 0;
  while (open.length) {
    const [reached, stop] = open[0];
    const last = open.pop()!;
    if (open.length) open[0] = last;
    for (let k = 0; ; ) {
      let child = 2 * k + 1;
      if (child + 1 < open.length && open[child + 1][0] < open[child][0]) child++;
      if (child >= open.length || open[child][0] >= open[k][0]) break;
      swap(k, child);
      k = child;
    }
    if (stop === 1) break;
    if (reached > cost[stop] + span(stop, 1)) continue; // reached more cheaply since
    for (const square of around(squares, squareOf(squares, stops[stop]))) {
      for (const next of at[square]) {
        const through = cost[stop] + span(stop, next);
        if (through >= cost[next] || !clear(squares, stops[stop], stops[next], radius)) continue;
        const tolled = through + toll * crossed(squares, stops[stop], stops[next]);
        if (tolled >= cost[next]) continue;
        [cost[next], from[next]] = [tolled, stop];
        open.push([tolled + span(next, 1), next]);
        for (let k = open.length - 1, parent; k > 0 && open[(parent = (k - 1) >> 1)][0] > open[k][0]; k = parent) swap(k, parent);
      }
    }
  }
  ending.pop();
  if (cost[1] === Infinity) return [];
  const steps: Point[] = [];
  for (let k = 1; k !== 0; k = from[k]) steps.unshift(stops[k]);
  const way = [a];
  for (let k = -1, m; k < steps.length - 1; k = m) {
    for (m = k + 1; m + 1 < steps.length && clear(squares, way[way.length - 1], steps[m + 1], radius) && !crossed(squares, way[way.length - 1], steps[m + 1]); m++);
    way.push(steps[m]);
  }
  return way;
}

/** Where the piece `p`–`q` carried on past `q` meets the piece `r`–`s` carried on past `s`, if it does. */
function meet(p: Point, q: Point, r: Point, s: Point): Point | undefined {
  const [ax, ay, bx, by] = [q[0] - p[0], q[1] - p[1], s[0] - r[0], s[1] - r[1]];
  const cross = ax * by - ay * bx;
  if (Math.abs(cross) < 1e-9) return undefined;
  const t = ((r[0] - p[0]) * by - (r[1] - p[1]) * bx) / cross, u = ((r[0] - p[0]) * ay - (r[1] - p[1]) * ax) / cross;
  return t >= 1 && u >= 1 ? [p[0] + ax * t, p[1] + ay * t] : undefined;
}

const lengthOf = (line: Point[]) => line.slice(1).reduce((sum, to, k) => sum + Math.hypot(to[0] - line[k][0], to[1] - line[k][1]), 0);

/**
 * `line` in as few straight pieces as keep `radius` from the nucleotides. A turn is left out where the points
 * either side of it can be joined, and two turns in a row become one where the pieces before and after them
 * meet inside the room around the drawing, the one adding the least length first.
 */
function fewestTurns(squares: Squares, line: Point[], radius: number): Point[] {
  const { nodeR } = squares.chain;
  const inside = ([px, py]: Point) => px >= squares.left && py >= squares.top && px <= squares.left + squares.columns * nodeR && py <= squares.top + squares.rows * nodeR;
  /** Whether `pieces` can stand in for `line[from, to]`. */
  const fits = (pieces: Point[], from: number, to: number) =>
    pieces.every((at, k) => k === 0 || clear(squares, pieces[k - 1], at, radius)) && crossings(squares, pieces) <= crossings(squares, line.slice(from, to + 1));
  line = line.slice();
  for (;;) {
    const spare = line.findIndex((_, k) => k > 0 && k + 1 < line.length && fits([line[k - 1], line[k + 1]], k - 1, k + 1));
    if (spare > 0) {
      line.splice(spare, 1);
      continue;
    }
    let first = 0, corner: Point | undefined, least = Infinity;
    for (let k = 1; k + 2 < line.length; k++) {
      const at = meet(line[k - 1], line[k], line[k + 2], line[k + 1]);
      if (!at || !inside(at) || !free(squares, at, radius)) continue;
      const added = lengthOf([line[k - 1], at, line[k + 2]]) - lengthOf(line.slice(k - 1, k + 3));
      if (added < least && fits([line[k - 1], at, line[k + 2]], k - 1, k + 2)) [first, corner, least] = [k, at, added];
    }
    if (!corner) return line;
    line.splice(first, 2, corner);
  }
}

/**
 * The straight pieces from one end of `path` to the other: `path` if it keeps its distance from the nucleotides
 * and crosses no bond or pair, else the way that does, giving the nucleotides as much room as there is and then
 * turning as few times as it can. With no way around, the one crossing the fewest.
 */
function spaced(squares: Squares, path: Point[]): Point[] {
  let best = path, fewest = Infinity, room = squares.chain.nodeR;
  for (const radii of LINK_RADII) {
    const radius = radii * squares.chain.nodeR;
    const kept = path.every((to, k) => k === 0 || clear(squares, path[k - 1], to, radius));
    for (const line of [kept ? path : [], detour(squares, path[0], path[path.length - 1], radius)]) {
      if (line.length && crossings(squares, line) < fewest) [best, fewest, room] = [line, crossings(squares, line), radius];
    }
    if (fewest === 0) break;
  }
  return fewestTurns(squares, best, room);
}

/** The marks for a drawing's pseudoknot pairs; `lines` hold flat points in the drawing's coordinates. */
export function crossingMarks(chain: Chain, pairs: readonly (readonly [number, number])[], lines: readonly RoutedLine[]): CrossingMarks {
  const { x, y, nodeR } = chain;
  const links: Link[] = [];
  const add = (i: number, j: number, path: Point[]) => links.push(i < j ? { five: i, three: j, path } : { five: j, three: i, path: path.reverse() });
  for (const [i, j] of pairs) {
    // A pair placed as a helix has its rung drawn with the other pairs.
    if (chain.pairMap[i] !== j) add(i, j, [[x[i], y[i]], [x[j], y[j]]]);
  }
  for (const line of lines) {
    const path: Point[] = [];
    for (let k = 0; k + 1 < line.points.length; k += 2) path.push([line.points[k], line.points[k + 1]]);
    if (path.length >= 2) add(line.i, line.j, path);
  }
  links.sort((a, b) => a.five - b.five);
  const marks: CrossingMarks = { runs: [], links: [] };
  let squares: Squares | undefined;
  for (let start = 0, end = 1; start < links.length; start = end, end++) {
    while (end < links.length && links[end].five === links[end - 1].five + 1 && links[end].three + 1 === links[end - 1].three) end++;
    const middle = joiningLink(links, start, end);
    squares ??= squaresOf(chain);
    const path = middle.path.slice();
    if (end - start > 1) {
      const leaves = unit(path[0], path[1]), arrives = unit(path[path.length - 1], path[path.length - 2]);
      marks.runs.push(besideRun(squares, links[start].five, links[end - 1].five, middle.five, leaves));
      marks.runs.push(besideRun(squares, links[end - 1].three, links[start].three, middle.three, arrives));
      // The joining line runs from the middle of one run line to the middle of the other.
      const from = midpoint(marks.runs[marks.runs.length - 2]), to = midpoint(marks.runs[marks.runs.length - 1]);
      attach(path, path.length - 1, path.length - 2, to, outward(chain, links[end - 1].three, links[start].three, to), nodeR * RUN_LINE_RADII);
      attach(path, 0, 1, from, outward(chain, links[start].five, links[end - 1].five, from), nodeR * RUN_LINE_RADII);
    }
    marks.links.push(spaced(squares, path));
  }
  return marks;
}

/** Every straight piece of the marks, for labels to keep off. */
export function segmentsOf(marks: CrossingMarks): Segment[] {
  return [...marks.runs, ...marks.links].flatMap((line) => line.slice(1).map((to, k): Segment => [line[k][0], line[k][1], to[0], to[1]]));
}
