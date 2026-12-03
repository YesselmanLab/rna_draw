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
  for (let start = 0, end = 1; start < links.length; start = end, end++) {
    while (end < links.length && links[end].five === links[end - 1].five + 1 && links[end].three + 1 === links[end - 1].three) end++;
    const middle = joiningLink(links, start, end);
    const path = middle.path.slice();
    if (end - start > 1) {
      const leaves = unit(path[0], path[1]), arrives = unit(path[path.length - 1], path[path.length - 2]);
      marks.runs.push(runLine(chain, links[start].five, links[end - 1].five, middle.five, leaves));
      marks.runs.push(runLine(chain, links[end - 1].three, links[start].three, middle.three, arrives));
      // The joining line runs from the middle of one run line to the middle of the other.
      const from = midpoint(marks.runs[marks.runs.length - 2]), to = midpoint(marks.runs[marks.runs.length - 1]);
      attach(path, path.length - 1, path.length - 2, to, outward(chain, links[end - 1].three, links[start].three, to), nodeR * RUN_LINE_RADII);
      attach(path, 0, 1, from, outward(chain, links[start].five, links[end - 1].five, from), nodeR * RUN_LINE_RADII);
    }
    marks.links.push(path);
  }
  return marks;
}

/** Every straight piece of the marks, for labels to keep off. */
export function segmentsOf(marks: CrossingMarks): Segment[] {
  return [...marks.runs, ...marks.links].flatMap((line) => line.slice(1).map((to, k): Segment => [line[k][0], line[k][1], to[0], to[1]]));
}
