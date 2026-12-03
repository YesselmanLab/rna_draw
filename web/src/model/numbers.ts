/** Position numbers placed beside the drawing. */

export interface NumberLabel {
  index: number;
  x: number;
  y: number;
  text: string;
}

const DIRECTIONS = 16;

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

function distanceTo([ax, ay, bx, by]: Segment, px: number, py: number): number {
  const dx = bx - ax, dy = by - ay, lengthSq = dx * dx + dy * dy;
  const along = lengthSq < 1e-18 ? 0 : Math.min(1, Math.max(0, ((px - ax) * dx + (py - ay) * dy) / lengthSq));
  return Math.hypot(px - ax - dx * along, py - ay - dy * along);
}

/**
 * Where the label of nucleotide `i`, `characters` long, goes: one of 16 directions, its box the nearest gap
 * from the disk that leaves it clear of the other disks, the placed labels and the lines. Among spots about
 * as clear (a radius of room is as good as more), the one nearest the direction `(ox, oy)` wins. `clear` is
 * false when every spot touches something; the spot is then the one that touches least.
 */
export function clearestSpot(field: LabelField, i: number, characters: number, ox: number, oy: number): { x: number; y: number; clear: boolean } {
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
  let clearest = -Infinity, fallback = { x: x[i] + ox * nodeR * 2, y: y[i] + oy * nodeR * 2 };
  for (const gap of GAPS) {
    let best = -Infinity, room = -Infinity, spot = fallback;
    for (let k = 0; k < DIRECTIONS; k++) {
      const angle = (2 * Math.PI * k) / DIRECTIONS;
      const dx = Math.cos(angle), dy = Math.sin(angle);
      const out = nodeR * (1 + gap) + halfWidth * Math.abs(dx) + halfHeight * Math.abs(dy);
      const px = x[i] + dx * out, py = y[i] + dy * out;
      let clear = nodeR;
      for (const j of near) clear = Math.min(clear, fromBox(px, py, x[j], y[j]) - nodeR);
      for (const placed of taken) clear = Math.min(clear, fromBox(px, py, placed.x, placed.y) - nodeR);
      for (const line of lines) clear = Math.min(clear, Math.min(distanceTo(line, px, py), distanceTo(line, px - halfWidth, py), distanceTo(line, px + halfWidth, py)) - halfHeight);
      const score = clear + nodeR * 0.5 * (dx * ox + dy * oy);
      if (score > best) [best, room, spot] = [score, clear, { x: px, y: py }];
    }
    if (room >= nodeR * CLEAR) return { ...spot, clear: true };
    if (room > clearest) [clearest, fallback] = [room, spot];
  }
  return { ...fallback, clear: false };
}

/**
 * Labels for every `interval`-th nucleotide counted from `start`, each beside its
 * nucleotide where `clearestSpot` puts it, clear of `lines`; it points away from the
 * drawing's centroid when it can. A number with no clear spot is left out.
 * `avoid` holds other labels beside the drawing (5′ and 3′), which a number stays off.
 */
export function numberLabels(x: Float64Array, y: Float64Array, nodeR: number, interval: number, start = 1, avoid: readonly { x: number; y: number }[] = [], lines: readonly Segment[] = []): NumberLabel[] {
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
    const outward = Math.hypot(x[i] - cx, y[i] - cy) || 1;
    const text = String(i + start);
    const { clear, ...spot } = clearestSpot(field, i, text.length, (x[i] - cx) / outward, (y[i] - cy) / outward);
    if (!clear) continue;
    labels.push({ index: i, ...spot, text });
    placed.push(spot);
  }
  return labels;
}
