/** Position numbers placed beside the drawing. */

export interface NumberLabel {
  index: number;
  x: number;
  y: number;
  text: string;
}

const DIRECTIONS = 16;

/**
 * Labels for the first nucleotide, the last, and every `interval`-th counted
 * from `start`. Each sits 2.2 radii from its nucleotide, in whichever of 16
 * directions is farthest from the neighbouring disks and from the labels
 * already placed; pointing away from the drawing's centroid breaks ties.
 * `avoid` holds other labels beside the drawing (5′ and 3′), which a number stays off.
 */
export function numberLabels(x: Float64Array, y: Float64Array, nodeR: number, interval: number, start = 1, avoid: readonly { x: number; y: number }[] = []): NumberLabel[] {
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
  const reach = offset + nodeR * 2; // only disks this close can touch a label
  const labels: NumberLabel[] = [];
  for (let i = 0; i < n; i++) {
    if (i !== 0 && i !== n - 1 && (i + start) % step !== 0) continue;
    const near: number[] = [];
    for (let j = 0; j < n; j++) {
      if (j !== i && Math.abs(x[j] - x[i]) < reach && Math.abs(y[j] - y[i]) < reach) near.push(j);
    }
    // Labels already placed are in the way too, and a number is wider than a disk, so they count as a radius nearer; the end labels are not drawn (the ends carry 5′ and 3′), so they are not.
    const taken = [...labels.filter((l) => (l.index + start) % step === 0), ...avoid].filter((l) => Math.abs(l.x - x[i]) < reach && Math.abs(l.y - y[i]) < reach);
    const outward = Math.hypot(x[i] - cx, y[i] - cy) || 1;
    const ox = (x[i] - cx) / outward, oy = (y[i] - cy) / outward;
    let best = -1, bx = x[i] + ox * offset, by = y[i] + oy * offset;
    for (let k = 0; k < DIRECTIONS; k++) {
      const angle = (2 * Math.PI * k) / DIRECTIONS;
      const dx = Math.cos(angle), dy = Math.sin(angle);
      const px = x[i] + dx * offset, py = y[i] + dy * offset;
      let clear = near.length ? Infinity : reach;
      for (const j of near) clear = Math.min(clear, Math.hypot(px - x[j], py - y[j]));
      for (const placed of taken) clear = Math.min(clear, Math.hypot(px - placed.x, py - placed.y) - nodeR);
      const score = clear + nodeR * 0.5 * (dx * ox + dy * oy);
      if (score > best) [best, bx, by] = [score, px, py];
    }
    labels.push({ index: i, x: bx, y: by, text: String(i + start) });
  }
  return labels;
}
