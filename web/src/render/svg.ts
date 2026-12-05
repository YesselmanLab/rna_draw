/** Export: the painter run on a context that writes SVG, so a file shows what the canvas shows. */
import { inkExtent, paint, type Drawing, type Look, type Theme, type View } from "./paint";

const TAU = 2 * Math.PI;
const num = (value: number) => String(+value.toFixed(2));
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
    if (this.path) this.elements.push(`<path d="${this.path}" fill="${this.fillStyle}"${this.opacity()}/>`);
  }
  stroke() {
    if (!this.path) return;
    const dash = this.dash.length ? ` stroke-dasharray="${this.dash.map(num).join(" ")}"` : "";
    this.elements.push(
      `<path d="${this.path}" fill="none" stroke="${this.strokeStyle}" stroke-width="${num(this.lineWidth)}" stroke-linecap="${this.lineCap}" stroke-linejoin="${this.lineJoin}"${dash}${this.opacity()}/>`,
    );
  }
  fillText(text: string, x: number, y: number) {
    // The canvas font shorthand is "<weight> <size>px <family>", the weight optional.
    const [, weight = "400", size, family] = this.font.match(/^(?:(\d+) )?([\d.]+)px (.+)$/) ?? [];
    this.elements.push(
      `<text x="${num(x)}" y="${num(y)}" fill="${this.fillStyle}" font-family="${escape(family ?? "sans-serif")}" font-size="${size ?? 10}" font-weight="${weight}" text-anchor="middle" dominant-baseline="central"${this.opacity()}>${escape(text)}</text>`,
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

/** The view and size of an exported image: the whole drawing, labels included, with a margin. */
export function exportFrame(d: Drawing): { view: View; width: number; height: number } {
  const scale = d.x.length ? EXPORT_NODE_R / d.nodeR : 1;
  const box = d.x.length ? inkExtent(d) : { minX: 0, minY: 0, maxX: 0, maxY: 0 };
  const pad = 1.5 * EXPORT_NODE_R; // the same margin on every side of what is drawn
  const width = Math.ceil((box.maxX - box.minX) * scale + 2 * pad), height = Math.ceil((box.maxY - box.minY) * scale + 2 * pad);
  return { view: { scale, ox: pad - box.minX * scale, oy: pad - box.minY * scale }, width, height };
}

/** What an export shows: the drawing without the editor's selection marks. */
export function exportDrawing(d: Drawing): Drawing {
  return { ...d, selected: undefined, differing: undefined, pivot: null };
}

/**
 * The drawing as a standalone SVG file.
 *
 * @param background Fill behind the drawing, or null for a transparent image.
 */
export function toSvg(d: Drawing, look: Look, theme: Theme, background: string | null, tag = ""): string {
  const { view, width, height } = exportFrame(d);
  const context = new SvgContext(tag);
  paint(context as unknown as CanvasRenderingContext2D, exportDrawing(d), view, theme, width, height, look);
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
export function gridSvg(tiles: { drawing: Drawing; look: Look; label: string }[], columns: number, theme: Theme, background: string | null): string {
  const frames = tiles.map(({ drawing }) => exportFrame(drawing));
  const cellW = Math.max(...frames.map((frame) => frame.width)), cellH = Math.max(...frames.map((frame) => frame.height)) + GRID_LABEL;
  const width = cellW * Math.min(columns, tiles.length), height = cellH * Math.ceil(tiles.length / columns);
  const cells = tiles.map(({ drawing, look, label }, k) => {
    const x = (k % columns) * cellW, y = Math.floor(k / columns) * cellH, frame = frames[k];
    const inner = toSvg(drawing, look, theme, null, `t${k}-`).replace("<svg ", `<svg x="${x + (cellW - frame.width) / 2}" y="${y + GRID_LABEL + (cellH - GRID_LABEL - frame.height) / 2}" `);
    return `${inner}<text x="${x + cellW / 2}" y="${y + GRID_LABEL / 2}" fill="${theme.ink}" font-family="sans-serif" font-size="12" text-anchor="middle" dominant-baseline="central">${escape(label)}</text>`;
  });
  const backdrop = background ? `<rect width="${width}" height="${height}" fill="${background}"/>\n` : "";
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}">\n${backdrop}${cells.join("\n")}\n</svg>\n`;
}
