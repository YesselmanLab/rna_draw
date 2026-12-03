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

/** What a label keeps clear of, and how its spot is scored. */
export interface LabelField {
  x: Float64Array;
  y: Float64Array;
  nodeR: number;
  /** Labels already placed. A label is wider than a disk, so each counts as a radius nearer. */
  labels: readonly { x: number; y: number }[];
  /** Pseudoknot lines. */
  lines: readonly Segment[];
  /** Only disks and labels this close to a nucleotide can touch its label. */
  reach: number;
  /** Clearance beyond this is worth no more, so the preferred direction decides. */
  enough: number;
}

function distanceTo([ax, ay, bx, by]: Segment, px: number, py: number): number {
  const dx = bx - ax, dy = by - ay, lengthSq = dx * dx + dy * dy;
  const along = lengthSq < 1e-18 ? 0 : Math.min(1, Math.max(0, ((px - ax) * dx + (py - ay) * dy) / lengthSq));
  return Math.hypot(px - ax - dx * along, py - ay - dy * along);
}

/** The clearest of 16 spots `offset` from nucleotide `i`; among spots about as clear, the one nearest the direction `(ox, oy)` wins. */
export function clearestSpot(field: LabelField, i: number, offset: number, ox: number, oy: number): { x: number; y: number } {
  const { x, y, nodeR, reach } = field;
  const close = (qx: number, qy: number) => Math.abs(qx - x[i]) < reach && Math.abs(qy - y[i]) < reach;
  const near: number[] = [];
  for (let j = 0; j < x.length; j++) if (j !== i && close(x[j], y[j])) near.push(j);
  const taken = field.labels.filter((label) => close(label.x, label.y));
  let best = -Infinity, spot = { x: x[i] + ox * offset, y: y[i] + oy * offset };
  for (let k = 0; k < DIRECTIONS; k++) {
    const angle = (2 * Math.PI * k) / DIRECTIONS;
    const dx = Math.cos(angle), dy = Math.sin(angle);
    const px = x[i] + dx * offset, py = y[i] + dy * offset;
    let clear = near.length ? field.enough : Math.min(field.enough, reach); // nothing near: the preferred direction decides
    for (const j of near) clear = Math.min(clear, Math.hypot(px - x[j], py - y[j]));
    for (const placed of taken) clear = Math.min(clear, Math.hypot(px - placed.x, py - placed.y) - nodeR);
    for (const line of field.lines) clear = Math.min(clear, distanceTo(line, px, py));
    const score = clear + nodeR * 0.5 * (dx * ox + dy * oy);
    if (score > best) [best, spot] = [score, { x: px, y: py }];
  }
  return spot;
}

/**
 * Labels for the first nucleotide, the last, and every `interval`-th counted
 * from `start`. Each sits 2.2 radii from its nucleotide, in whichever of 16
 * directions is farthest from the neighbouring disks, the labels already
 * placed and the pseudoknot `lines`; pointing away from the drawing's centroid breaks ties.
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
  const offset = nodeR * 2.2;
  // The end labels are not drawn (the ends carry 5′ and 3′), so only the interval's labels are in the way of later ones.
  const placed = [...avoid];
  const field: LabelField = { x, y, nodeR, labels: placed, lines, reach: offset + nodeR * 2, enough: Infinity };
  const labels: NumberLabel[] = [];
  for (let i = 0; i < n; i++) {
    const counted = (i + start) % step === 0;
    if (i !== 0 && i !== n - 1 && !counted) continue;
    const outward = Math.hypot(x[i] - cx, y[i] - cy) || 1;
    const label = { index: i, ...clearestSpot(field, i, offset, (x[i] - cx) / outward, (y[i] - cy) / outward), text: String(i + start) };
    labels.push(label);
    if (counted) placed.push(label);
  }
  return labels;
}
