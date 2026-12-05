/** Export: the painter run on a context that writes SVG, so a file shows what the canvas shows. */
import type { Legend } from "./color";
import { inkExtent, paint, type Drawing, type Look, type Theme, type View } from "./paint";

const TAU = 2 * Math.PI;
const num = (value: number) => String(+value.toFixed(2));
/**
 * A paint as the attributes `name` and `name-opacity`: a canvas color with an alpha is written as a plain
 * color and its opacity, which every SVG reader takes (Inkscape drops an `rgba()` stroke).
 */
function paintOf(name: "fill" | "stroke", color: string): string {
  const [, r, g, b, alpha] = color.match(/^rgba\((\d+),\s*(\d+),\s*(\d+),\s*([\d.]+)\)$/) ?? [];
  if (alpha === undefined) return `${name}="${color}"`;
  const hex = [r, g, b].map((part) => Number(part).toString(16).padStart(2, "0")).join("");
  return `${name}="#${hex}" ${name}-opacity="${num(Number(alpha))}"`;
}
const escape = (text: string) => text.replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);

/** The part of the 2D canvas context `paint` uses, writing SVG elements instead of pixels. */
class SvgContext {
  fillStyle = "#000";
  strokeStyle = "#000";
  lineWidth = 1;
  globalAlpha = 1;
  font = "";
  lineCap = "butt";
  lineJoin = "miter";
  textAlign = "start";
  textBaseline = "alphabetic";
  globalCompositeOperation = "source-over";
  readonly elements: string[] = [];
  /** The holes cut last, and how many elements there were then: holes cut one after another share a mask. */
  private cut: { paths: string[]; id: number; size: number } | null = null;
  private cuts = 0;
  /** `tag` keeps the mask names of one drawing apart from another's in the same file. */
  constructor(private tag = "") {}
  private path = "";
  private dash: number[] = [];
  private saved: number[][] = [];

  private opacity(): string {
    return this.globalAlpha < 1 ? ` opacity="${num(this.globalAlpha)}"` : "";
  }
  clearRect() {}
  beginPath() {
    this.path = "";
  }
  moveTo(x: number, y: number) {
    this.path += `M${num(x)} ${num(y)}`;
  }
  lineTo(x: number, y: number) {
    this.path += `L${num(x)} ${num(y)}`;
  }
  quadraticCurveTo(cx: number, cy: number, x: number, y: number) {
    this.path += `Q${num(cx)} ${num(cy)} ${num(x)} ${num(y)}`;
  }
  bezierCurveTo(c1x: number, c1y: number, c2x: number, c2y: number, x: number, y: number) {
    this.path += `C${num(c1x)} ${num(c1y)} ${num(c2x)} ${num(c2y)} ${num(x)} ${num(y)}`;
  }
  closePath() {
    this.path += "Z";
  }
  /** Circular arc from angle `a0` to `a1` (canvas convention: y down, clockwise unless `ccw`). */
  arc(x: number, y: number, r: number, a0: number, a1: number, ccw = false) {
    const at = (angle: number) => `${num(x + r * Math.cos(angle))} ${num(y + r * Math.sin(angle))}`;
    const sweep = ccw ? 0 : 1;
    this.path += `${this.path.endsWith("Z") || !this.path ? "M" : "L"}${at(a0)}`;
    if (Math.abs(a1 - a0) >= TAU) {
      // A full circle is two half turns: one SVG arc cannot end where it starts.
      this.path += `A${num(r)} ${num(r)} 0 1 ${sweep} ${at(a0 + Math.PI)}A${num(r)} ${num(r)} 0 1 ${sweep} ${at(a0)}`;
      return;
    }
    const turned = (((ccw ? a0 - a1 : a1 - a0) % TAU) + TAU) % TAU;
    this.path += `A${num(r)} ${num(r)} 0 ${turned > Math.PI ? 1 : 0} ${sweep} ${at(a1)}`;
  }
  /** "destination-out": everything drawn so far goes under a mask with the path as a hole. */
  private cutAway() {
    if (this.cut?.size === this.elements.length) this.cut.paths.push(this.path);
    else {
      this.cut = { paths: [this.path], id: ++this.cuts, size: this.elements.length + 3 };
      this.elements.splice(0, this.elements.length, "", `<g mask="url(#cut${this.tag}${this.cut.id})">`, ...this.elements, "</g>");
    }
    this.elements[0] = `<mask id="cut${this.tag}${this.cut.id}" maskUnits="userSpaceOnUse" x="0" y="0" width="100%" height="100%"><rect width="100%" height="100%" fill="#fff"/><path d="${this.cut.paths.join("")}" fill="#000"/></mask>`;
  }
  fill() {
    if (this.path && this.globalCompositeOperation === "destination-out") return this.cutAway();
    if (this.path) this.elements.push(`<path d="${this.path}" ${paintOf("fill", this.fillStyle)}${this.opacity()}/>`);
  }
  stroke() {
    if (!this.path) return;
    const dash = this.dash.length ? ` stroke-dasharray="${this.dash.map(num).join(" ")}"` : "";
    this.elements.push(
      `<path d="${this.path}" fill="none" ${paintOf("stroke", this.strokeStyle)} stroke-width="${num(this.lineWidth)}" stroke-linecap="${this.lineCap}" stroke-linejoin="${this.lineJoin}"${dash}${this.opacity()}/>`,
    );
  }
  fillText(text: string, x: number, y: number) {
    // The canvas font shorthand is "<weight> <size>px <family>", the weight optional.
    const [, weight = "400", size, family] = this.font.match(/^(?:(\d+) )?([\d.]+)px (.+)$/) ?? [];
    this.elements.push(
      `<text x="${num(x)}" y="${num(y)}" ${paintOf("fill", this.fillStyle)} font-family="${escape(family ?? "sans-serif")}" font-size="${size ?? 10}" font-weight="${weight}" text-anchor="middle" dominant-baseline="central"${this.opacity()}>${escape(text)}</text>`,
    );
  }
  setLineDash(dash: number[]) {
    this.dash = dash;
  }
  save() {
    this.saved.push(this.dash);
  }
  restore() {
    this.dash = this.saved.pop() ?? [];
  }
}

/** Radius of a nucleotide in an exported image, in pixels: large enough for letters and numbers. */
const EXPORT_NODE_R = 10;

/** The measurement legend of an exported image, in pixels: its letters, its color ramp, the gaps between its parts and the row it takes. */
const LEGEND = { font: 11, rampWidth: 120, rampHeight: 10, gap: 8, row: 28 };
/** A legend label's width, near enough to set the parts side by side: the letters are drawn centered on their part. */
const labelWidth = (label: string) => label.length * LEGEND.font * 0.6;
/** The parts of a ramp legend from left to right, each with its width: lowest value, ramp, highest value, then the color and label of a missing value. */
function legendParts(legend: Legend & { kind: "ramp" }) {
  const parts: ({ label: string } | { colors: string[] })[] = [{ label: legend.low }, { colors: legend.colors }, { label: legend.high }];
  if (legend.missing) parts.push({ colors: [legend.missing] }, { label: "no data" });
  return parts.map((part) => ({ ...part, width: "label" in part ? labelWidth(part.label) : part.colors.length > 1 ? LEGEND.rampWidth : LEGEND.rampHeight }));
}
const legendWidth = (legend: Legend & { kind: "ramp" }) => legendParts(legend).reduce((sum, part) => sum + part.width + LEGEND.gap, LEGEND.gap);

/** The scale the values are colored on, with a ramp legend only: centered in a row whose top is `top`. */
function paintLegend(c: CanvasRenderingContext2D, legend: Legend, theme: Theme, width: number, top: number) {
  if (legend.kind !== "ramp") return;
  const middle = top + LEGEND.row / 2;
  let x = (width - legendWidth(legend)) / 2 + LEGEND.gap;
  c.globalAlpha = 1;
  c.font = `${LEGEND.font}px ui-sans-serif, system-ui, sans-serif`;
  c.textAlign = "center";
  c.textBaseline = "middle";
  for (const part of legendParts(legend)) {
    if ("label" in part) {
      c.fillStyle = theme.ink;
      c.fillText(part.label, x + part.width / 2, middle);
    } else {
      const step = part.width / part.colors.length;
      part.colors.forEach((color, k) => {
        c.fillStyle = color;
        c.beginPath();
        // Each step reaches a little under the next, so no seam shows between them.
        const [x0, x1, y0, y1] = [x + k * step, x + Math.min(part.width, (k + 1) * step + 0.5), middle - LEGEND.rampHeight / 2, middle + LEGEND.rampHeight / 2];
        c.moveTo(x0, y0);
        c.lineTo(x1, y0);
        c.lineTo(x1, y1);
        c.lineTo(x0, y1);
        c.closePath();
        c.fill();
      });
    }
    x += part.width + LEGEND.gap;
  }
}

/**
 * The view and size of an exported image: the whole drawing, labels included, with a margin.
 * With a ramp `legend`, a row under the drawing holds it, and the image is at least as wide.
 */
export function exportFrame(d: Drawing, legend?: Legend): { view: View; width: number; height: number } {
  const scale = d.x.length ? EXPORT_NODE_R / d.nodeR : 1;
  const box = d.x.length ? inkExtent(d) : { minX: 0, minY: 0, maxX: 0, maxY: 0 };
  const pad = 1.5 * EXPORT_NODE_R; // the same margin on every side of what is drawn
  const ramp = legend?.kind === "ramp" ? legend : null;
  const inked = Math.ceil((box.maxX - box.minX) * scale + 2 * pad);
  const width = Math.max(inked, ramp ? Math.ceil(legendWidth(ramp)) : 0), height = Math.ceil((box.maxY - box.minY) * scale + 2 * pad) + (ramp ? LEGEND.row : 0);
  return { view: { scale, ox: pad - box.minX * scale + (width - inked) / 2, oy: pad - box.minY * scale }, width, height };
}

/** Paint an export onto `context`: the drawing whole, and under it the legend of its values when `legend` is asked for. */
export function paintExport(context: CanvasRenderingContext2D, d: Drawing, look: Look, theme: Theme, legend = false): { width: number; height: number } {
  const key = legend ? look.coloring.legend : undefined;
  const { view, width, height } = exportFrame(d, key);
  paint(context, exportDrawing(d), view, theme, width, height, { ...look, whole: true });
  if (key) paintLegend(context, key, theme, width, height - LEGEND.row);
  return { width, height };
}

/** What an export shows: the drawing without the editor's selection marks. */
export function exportDrawing(d: Drawing): Drawing {
  return { ...d, selected: undefined, differing: undefined, pivot: null };
}

/**
 * The drawing as a standalone SVG file.
 *
 * @param background Fill behind the drawing, or null for a transparent image.
 * @param legend Whether the scale of the measurements is drawn under the drawing.
 */
export function toSvg(d: Drawing, look: Look, theme: Theme, background: string | null, tag = "", legend = false): string {
  const context = new SvgContext(tag);
  const { width, height } = paintExport(context as unknown as CanvasRenderingContext2D, d, look, theme, legend);
  const backdrop = background ? [`<rect width="${width}" height="${height}" fill="${background}"/>`] : [];
  return [
    `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}">`,
    ...backdrop,
    ...context.elements,
    "</svg>",
    "",
  ].join("\n");
}

/** Height of the name above each drawing of a grid, in pixels. */
const GRID_LABEL = 22;

/**
 * Several drawings as one SVG file: a grid `columns` wide in the order given, every
 * drawing at the same size per nucleotide and centered in its cell, its name above it.
 */
export function gridSvg(tiles: { drawing: Drawing; look: Look; label: string }[], columns: number, theme: Theme, background: string | null, legend = false): string {
  const frames = tiles.map(({ drawing, look }) => exportFrame(drawing, legend ? look.coloring.legend : undefined));
  const cellW = Math.max(...frames.map((frame) => frame.width)), cellH = Math.max(...frames.map((frame) => frame.height)) + GRID_LABEL;
  const width = cellW * Math.min(columns, tiles.length), height = cellH * Math.ceil(tiles.length / columns);
  const cells = tiles.map(({ drawing, look, label }, k) => {
    const x = (k % columns) * cellW, y = Math.floor(k / columns) * cellH, frame = frames[k];
    const inner = toSvg(drawing, look, theme, null, `t${k}-`, legend).replace("<svg ", `<svg x="${x + (cellW - frame.width) / 2}" y="${y + GRID_LABEL + (cellH - GRID_LABEL - frame.height) / 2}" `);
    return `${inner}<text x="${x + cellW / 2}" y="${y + GRID_LABEL / 2}" fill="${theme.ink}" font-family="sans-serif" font-size="12" text-anchor="middle" dominant-baseline="central">${escape(label)}</text>`;
  });
  const backdrop = background ? `<rect width="${width}" height="${height}" fill="${background}"/>\n` : "";
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}">\n${backdrop}${cells.join("\n")}\n</svg>\n`;
}
