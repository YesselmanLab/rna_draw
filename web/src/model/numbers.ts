/** Position numbers placed beside the drawing. */

export interface NumberLabel {
  index: number;
  x: number;
  y: number;
  text: string;
}

/** The directions a label can turn to, around the circle. */
const DIRECTIONS = 16;
/** The most turns from the direction asked for that still point to its side: under a quarter circle. */
const OUTWARD_TURNS = DIRECTIONS / 4 - 1;

/** A straight piece of a line beside the drawing: `[x1, y1, x2, y2]`. */
export type Segment = readonly [number, number, number, number];

/** What a label keeps clear of. */
export interface LabelField {
  x: Float64Array;
  y: Float64Array;
  nodeR: number;
  /** Labels already placed, by their centers; each counts as a disk. */
  labels: readonly { x: number; y: number }[];
  /** Every line drawn: backbone, pairs, pseudoknot marks. */
  lines: readonly Segment[];
}

/** Half the width of a label per character, and half its height, in radii (the fonts are about one radius tall). */
const HALF_CHARACTER = 0.29, HALF_HEIGHT = 0.4;
/** Half the width and height of a label `characters` long beside nucleotides of radius `nodeR`. */
export const labelHalf = (nodeR: number, characters: number): [number, number] => [nodeR * HALF_CHARACTER * characters, nodeR * HALF_HEIGHT];
/** Gaps tried between a nucleotide and its label, in radii: the next only when the one before leaves no clear spot. */
const GAPS = [0.6, 1.4, 2.2];
/** A label with this much room around it, in radii, is clear. */
const CLEAR = 0.15;
/** Half the width of the widest line drawn, in radii: the backbone of the trace style. */
const LINE_HALF = 0.45;

function distanceTo([ax, ay, bx, by]: Segment, px: number, py: number): number {
  const dx = bx - ax, dy = by - ay, lengthSq = dx * dx + dy * dy;
  const along = lengthSq < 1e-18 ? 0 : Math.min(1, Math.max(0, ((px - ax) * dx + (py - ay) * dy) / lengthSq));
  return Math.hypot(px - ax - dx * along, py - ay - dy * along);
}

/**
 * Where the label of nucleotide `i`, `characters` long, goes. It sits in the direction `(ox, oy)`, at the
 * nearest gap from the disk, whenever its box is clear there of the other disks, the placed labels and the
 * lines. Only when something is in the way does it turn, a sixteenth of a circle at a time to either side,
 * or move out a gap: first among the directions on the side `(ox, oy)` points to, then among the rest.
 * `clear` is false when every spot touches something; the spot is then the one that touches least.
 * With `own`, a spot nearer another nucleotide than `i` is passed over while any other is clear: the label reads as that one's.
 */
export function clearestSpot(field: LabelField, i: number, characters: number, ox: number, oy: number, own = false): { x: number; y: number; clear: boolean } {
  const { x, y, nodeR } = field;
  const [halfWidth, halfHeight] = labelHalf(nodeR, characters);
  const reach = nodeR * (4 + GAPS[GAPS.length - 1]) + 2 * halfWidth;
  const close = (qx: number, qy: number) => Math.abs(qx - x[i]) < reach && Math.abs(qy - y[i]) < reach;
  const near: number[] = [];
  for (let j = 0; j < x.length; j++) if (j !== i && close(x[j], y[j])) near.push(j);
  const taken = field.labels.filter((label) => close(label.x, label.y));
  const lines = field.lines.filter(([ax, ay, bx, by]) => Math.min(ax, bx) < x[i] + reach && Math.max(ax, bx) > x[i] - reach && Math.min(ay, by) < y[i] + reach && Math.max(ay, by) > y[i] - reach);
  /** From the box centered on `(px, py)` to the point `(qx, qy)`. */
  const fromBox = (px: number, py: number, qx: number, qy: number) => Math.hypot(Math.max(Math.abs(qx - px) - halfWidth, 0), Math.max(Math.abs(qy - py) - halfHeight, 0));
  const preferred = Math.atan2(oy, ox);
  const samples = Math.ceil((2 * halfWidth) / halfHeight);
  let clearest = -Infinity, fallback = { x: x[i] + ox * nodeR * 2, y: y[i] + oy * nodeR * 2 };
  // Turns of less than a quarter circle keep the label on the side asked for; they are tried at every gap first.
  for (const [from, to] of [[0, OUTWARD_TURNS], [OUTWARD_TURNS + 1, DIRECTIONS / 2]]) {
    for (const gap of GAPS) {
      for (let turn = from; turn <= to; turn++) {
        for (const side of turn === 0 || turn === DIRECTIONS / 2 ? [1] : [1, -1]) {
          const angle = preferred + (side * turn * 2 * Math.PI) / DIRECTIONS;
          const dx = Math.cos(angle), dy = Math.sin(angle);
          const out = nodeR * (1 + gap) + halfWidth * Math.abs(dx) + halfHeight * Math.abs(dy);
          const px = x[i] + dx * out, py = y[i] + dy * out;
          if (own && near.some((j) => Math.hypot(px - x[j], py - y[j]) < Math.hypot(px - x[i], py - y[i]))) continue;
          let room = Infinity;
          for (const j of near) room = Math.min(room, fromBox(px, py, x[j], y[j]) - nodeR);
          for (const placed of taken) room = Math.min(room, fromBox(px, py, placed.x, placed.y) - nodeR);
          // Along the label's midline, no further apart than the label is tall: a line cannot cross between two of them unseen.
          for (const line of lines) for (let k = 0; k <= samples; k++) room = Math.min(room, distanceTo(line, px - halfWidth + (2 * halfWidth * k) / samples, py) - halfHeight - nodeR * LINE_HALF);
          if (room >= nodeR * CLEAR) return { x: px, y: py, clear: true };
          if (room > clearest) [clearest, fallback] = [room, { x: px, y: py }];
        }
      }
    }
  }
  // No clear spot of its own: a clear one nearer a neighbor is better than one on top of something.
  return own ? clearestSpot(field, i, characters, ox, oy) : { ...fallback, clear: false };
}

/** The strands and pairs a number is placed beside. */
export interface Chain {
  x: Float64Array;
  y: Float64Array;
  nodeR: number;
  pairMap: ArrayLike<number>;
  /** The last nucleotide of every strand but the last. */
  strandEnds?: readonly number[];
}

/**
 * The outside of the drawing at nucleotide `i`, as a unit vector: away from its partner when it is paired across the strand,
 * away from the inside of the bend its strand makes when it is not, and where the strand runs straight,
 * the side of it that faces away from the middle of the drawing `(cx, cy)`.
 */
function outside({ x, y, nodeR, pairMap, strandEnds = [] }: Chain, i: number, cx: number, cy: number): [number, number] {
  const unit = (dx: number, dy: number): [number, number] | null => (Math.hypot(dx, dy) > 1e-6 * nodeR ? [dx / Math.hypot(dx, dy), dy / Math.hypot(dx, dy)] : null);
  const partner = pairMap[i];
  const before = i > 0 && !strandEnds.includes(i - 1) ? i - 1 : i, after = i + 1 < x.length && !strandEnds.includes(i) ? i + 1 : i;
  const away = unit(x[i] - cx, y[i] - cy) ?? [0, -1];
  const along = unit(x[after] - x[before], y[after] - y[before]);
  const side: [number, number] | null = along && (-along[1] * away[0] + along[0] * away[1] >= 0 ? [-along[1], along[0]] : [along[1], -along[0]]);
  // A bend of under a thousandth of a radius is a straight run.
  const bend = Math.hypot(x[i] - (x[before] + x[after]) / 2, y[i] - (y[before] + y[after]) / 2) > 1e-3 * nodeR ? unit(x[i] - (x[before] + x[after]) / 2, y[i] - (y[before] + y[after]) / 2) : null;
  // A partner along the strand itself (an arc plot's line) has no side to be away from.
  const across = partner >= 0 && along ? Math.abs(along[0] * (y[partner] - y[i]) - along[1] * (x[partner] - x[i])) > 1e-3 * nodeR : partner >= 0;
  return (across ? unit(x[i] - x[partner], y[i] - y[partner]) : before !== i && after !== i ? bend : null) ?? side ?? away;
}

/**
 * Labels for every `interval`-th nucleotide counted from `start`, each on the outside of the drawing at
 * its nucleotide (`outside`) unless something is in the way there (`clearestSpot`), clear of `lines`.
 * A number with no clear spot is left out. `avoid` holds other labels beside the drawing (5′ and 3′),
 * which a number stays off.
 */
export function numberLabels(chain: Chain, interval: number, start = 1, avoid: readonly { x: number; y: number }[] = [], lines: readonly Segment[] = []): NumberLabel[] {
  const { x, y, nodeR } = chain;
  const n = x.length;
  if (n === 0) return [];
  let cx = 0, cy = 0;
  for (let i = 0; i < n; i++) {
    cx += x[i];
    cy += y[i];
  }
  cx /= n;
  cy /= n;
  const step = Math.max(1, Math.trunc(interval));
  const placed = [...avoid];
  const field: LabelField = { x, y, nodeR, labels: placed, lines };
  const labels: NumberLabel[] = [];
  for (let i = 0; i < n; i++) {
    if ((i + start) % step !== 0) continue;
    const text = String(i + start);
    const { clear, ...spot } = clearestSpot(field, i, text.length, ...outside(chain, i, cx, cy));
    if (!clear) continue;
    labels.push({ index: i, ...spot, text });
    placed.push(spot);
  }
  return labels;
}
