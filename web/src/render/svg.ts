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
  readonly elements: string[] = [];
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
  fill() {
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
export function toSvg(d: Drawing, look: Look, theme: Theme, background: string | null): string {
  const { view, width, height } = exportFrame(d);
  const context = new SvgContext();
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
