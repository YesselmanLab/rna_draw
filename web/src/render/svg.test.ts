import { beforeAll, describe, expect, it } from "vitest";
import { createEngine, type Diagram, type Engine } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { colorize } from "./color";
import { toDrawing, type Drawing, type Style, type Theme } from "./paint";
import { exportFrame, gridSvg, toSvg } from "./svg";

const THEME: Theme = { dark: false, canvas: "#fbfcfc", ink: "#101418", faint: "#7a8580", red: "#d92d20", amber: "#b7791f", accent: "#0f9d8f" };
let engine: Engine;
beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
});

function drawing(structure: string, sequence?: string, diagram: Diagram = "standard", rest: Partial<Drawing> = {}): Drawing {
  const result = engine.layout(structure, { diagram, exterior: "auto" });
  return { ...toDrawing(result, result.x, result.y, { sequence, overlapping: [] }), ...rest };
}
const svg = (d: Drawing, style: Style = "disks", background: string | null = THEME.canvas) =>
  toSvg(d, { style, coloring: colorize("base", { pairMap: d.pairMap, sequence: d.sequence }, false) }, THEME, background);
const count = (text: string, piece: string) => text.split(piece).length - 1;
/** Every x/y pair a path moves or draws a line to. */
const points = (text: string) => [...text.matchAll(/[ML](-?[\d.]+) (-?[\d.]+)/g)].map((m) => [Number(m[1]), Number(m[2])]);

describe("gridSvg", () => {
  it("holds every drawing in order with its name, in cells of one size, with no mask name used twice", () => {
    const tiles = [["((...))", "GGAAACC", "one"], [".....", "AAAAA", "two & <three>"], ["(((...)))", "GGGAAACCC", "four"]].map(([structure, sequence, label]) => {
      const d = drawing(structure, sequence);
      return { drawing: d, label, look: { style: "rings" as Style, cutout: true, coloring: colorize("base", { pairMap: d.pairMap, sequence: d.sequence }, false) } };
    });
    const text = gridSvg(tiles, 2, THEME, null);
    expect(count(text, "<svg ")).toBe(4);
    expect(text.indexOf(">one<")).toBeLessThan(text.indexOf(">two &amp; &lt;three&gt;<"));
    expect(text.indexOf(">two &amp; &lt;three&gt;<")).toBeLessThan(text.indexOf(">four<"));
    const frames = tiles.map((tile) => exportFrame(tile.drawing));
    const cellW = Math.max(...frames.map((frame) => frame.width));
    expect(text).toContain(`width="${cellW * 2}"`);
    // The third drawing starts the second row, centered in the first cell.
    expect(text).toContain(`<svg x="${(cellW - frames[2].width) / 2}"`);
    const masks = [...text.matchAll(/<mask id="([^"]+)"/g)].map((m) => m[1]);
    expect(masks.length).toBeGreaterThan(0);
    expect(new Set(masks).size).toBe(masks.length);
  });
});

describe("toSvg", () => {
  it("writes the whole drawing inside its frame, with letters, numbers and ends", () => {
    const d = drawing("(((....)))", "GGGAAAACCC");
    const { width, height, view } = exportFrame(d);
    const text = svg(d);
    expect(text.startsWith(`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}" width="${width}" height="${height}">`)).toBe(true);
    expect(text.trimEnd().endsWith("</svg>")).toBe(true);
    expect(d.nodeR * view.scale).toBeCloseTo(10, 9);
    expect(count(text, "<text")).toBe(10 + 1 + 2); // letters, the number 10, 5′ and 3′
    expect(text).toContain(">10</text>");
    expect(text).toContain(">5′</text>");
    expect(points(text).length).toBeGreaterThan(20);
    for (const [x, y] of points(text)) {
      expect(x).toBeGreaterThanOrEqual(0);
      expect(x).toBeLessThanOrEqual(width);
      expect(y).toBeGreaterThanOrEqual(0);
      expect(y).toBeLessThanOrEqual(height);
    }
    for (const label of text.matchAll(/<text x="([\d.]+)" y="([\d.]+)"/g)) {
      expect(Number(label[1])).toBeGreaterThan(8);
      expect(Number(label[1])).toBeLessThan(width - 8);
      expect(Number(label[2])).toBeGreaterThan(8);
      expect(Number(label[2])).toBeLessThan(height - 8);
    }
    // Ten disks, each a full circle made of two half turns back to its start.
    const disks = [...text.matchAll(/<path d="([^"]+)" fill="#[0-9a-f]{6}"\/>/g)].flatMap((m) => m[1].split("M").filter(Boolean));
    expect(disks.length).toBe(10);
    for (const disk of disks) {
      const [start, , end] = [...disk.matchAll(/(-?[\d.]+ -?[\d.]+)(?=A|$)/g)].map((m) => m[1]);
      expect(count(disk, "A10 10 0 1 1")).toBe(2);
      expect(end).toBe(start);
    }
  });

  it("stops the backbone at a strand end and labels both ends of every strand", () => {
    const result = engine.layout("(((())))");
    const svgOf = (strandEnds: number[]) => {
      const d = toDrawing(result, result.x, result.y, { sequence: "GGCCGGCC", strandEnds, overlapping: [] });
      return toSvg(d, { style: "disks", coloring: colorize("strand", { pairMap: d.pairMap, strandEnds }, false) }, THEME, null);
    };
    const backbone = (svg: string) => svg.match(/<path d="([^"]+)" fill="none"/)![1];
    const count = (svg: string, text: string) => svg.split(text).length - 1;
    const [chain, duplex] = [svgOf([]), svgOf([3])];
    expect([count(backbone(chain), "M"), count(backbone(duplex), "M")]).toEqual([1, 2]);
    expect([count(chain, ">5′<"), count(chain, ">3′<")]).toEqual([1, 1]);
    expect([count(duplex, ">5′<"), count(duplex, ">3′<")]).toEqual([2, 2]);
    // A strand of one nucleotide has no direction: it gets neither label.
    expect([count(svgOf([0]), ">5′<"), count(svgOf([0]), ">3′<")]).toEqual([1, 1]);
  });

  /** A molecule as typed, drawn with settings of its own. */
  const typed = (text: string, style: Style, settings = {}, background: string | null = THEME.canvas) => {
    const { structure, sequence, strandEnds } = engine.parseStructure(text);
    const result = engine.layout(structure, { exterior: "auto", strandEnds });
    const d = toDrawing(result, result.x, result.y, { sequence, strandEnds, overlapping: [] });
    return { d, text: toSvg(d, { style, settings, cutout: !background, coloring: colorize("base", { pairMap: d.pairMap, sequence }, false) }, THEME, background) };
  };
  /** Where a label is written, in the frame of the export. */
  const labelAt = (text: string, label: string) => text.match(new RegExp(`<text x="(-?[\\d.]+)" y="(-?[\\d.]+)"[^>]*>${label}</text>`))!.slice(1).map(Number);

  it("keeps every letter in an export, however small the circles", () => {
    for (const sphere_pct of [40, 45, 50, 60, 100]) {
      for (const background of [THEME.canvas, null]) {
        const { text } = typed("ACGUAC\n......", "letters", { sphere_pct }, background);
        expect("ACGU".split("").map((letter) => count(text, `>${letter}</text>`)), `${sphere_pct}% ${background}`).toEqual([2, 2, 1, 1]);
      }
    }
  });

  it("draws a strand of one nucleotide in the trace as a point", () => {
    const dots = (text: string) => count(text, "A4.5 4.5 0 1 1") / 2;
    expect(dots(typed("U\n.", "trace").text)).toBe(1);
    expect(dots(typed("AA+U+CC\n..+.+..", "trace").text)).toBe(1);
    expect(dots(typed("AAA\n...", "trace").text)).toBe(0);
  });

  it("writes each end label nearest its own nucleotide where two strands meet", () => {
    const { d, text } = typed("AAA+CCC\n...+...", "disks");
    const { view } = exportFrame(d);
    const nearest = (label: string, nth: number) => {
      const marks = [...text.matchAll(new RegExp(`<text x="(-?[\\d.]+)" y="(-?[\\d.]+)"[^>]*>${label}</text>`, "g"))].map((m) => [Number(m[1]), Number(m[2])]);
      const [x, y] = marks[nth], far = (i: number) => Math.hypot(d.x[i] * view.scale + view.ox - x, d.y[i] * view.scale + view.oy - y);
      return [0, 1, 2, 3, 4, 5].reduce((best, i) => (far(i) < far(best) ? i : best));
    };
    expect([nearest("5′", 0), nearest("3′", 0), nearest("5′", 1), nearest("3′", 1)]).toEqual([0, 2, 3, 5]);
  });

  it("leaves a piece of backbone between letters at their default size, and none when it is hidden", () => {
    const masked = (settings = {}) => {
      const { d, text } = typed("ACGUAC\n......", "letters", settings, null);
      const hole = Number(text.match(/A([\d.]+) [\d.]+ 0 1 1/)?.[1] ?? 0);
      return { hole, gap: Math.hypot(d.x[1] - d.x[0], d.y[1] - d.y[0]) * exportFrame(d).view.scale, text };
    };
    const shown = masked();
    expect(shown.hole).toBeGreaterThan(0);
    expect(shown.gap - 2 * shown.hole).toBeGreaterThan(3); // more than a fleck of line in every gap
    expect(masked({ show_backbone: false }).text).not.toContain('fill="none" stroke=');
  });

  it("writes a see-through color as a color and an opacity, which every reader of SVG takes", () => {
    const { text } = typed("((...))\nGGAAACC", "disks");
    expect(text).not.toContain("rgba(");
    expect(text).toMatch(/stroke="#000000" stroke-opacity="0?\.22"/);
  });

  it("fills the background unless it is transparent, and leaves out the selection", () => {
    const d = drawing("(((....)))", "GGGAAAACCC", "standard", { selected: [0, 1], pivot: [0, 0] });
    expect(count(svg(d), `<rect width=`)).toBe(1);
    expect(svg(d)).toContain(`fill="${THEME.canvas}"/>`);
    expect(count(svg(d, "disks", null), "<rect")).toBe(0);
    expect(svg(d)).not.toContain(THEME.accent);
    expect(d.selected).toEqual([0, 1]); // the drawing on screen keeps its selection
  });

  it("cuts holes instead of painting the canvas color when there is no background", () => {
    const d = drawing("(((....)))", "GGGAAAACCC");
    for (const style of ["rings", "letters"] as const) {
      const look = { style, coloring: colorize("base", { pairMap: d.pairMap, sequence: d.sequence }, false) };
      expect(toSvg(d, look, THEME, null)).toContain(`fill="${THEME.canvas}"`);
      const cut = toSvg(d, { ...look, cutout: true }, THEME, null);
      expect(cut).not.toContain(`fill="${THEME.canvas}"`);
      expect(count(cut, "<mask ")).toBe(1); // every nucleotide's hole shares one mask
    }
  });

  it("keeps the overlap rings: a flagged drawing is never exported as clean", () => {
    const d = drawing("(((....)))", undefined, "standard", { overlapping: [2, 3] });
    expect(count(svg(d), `stroke="${THEME.red}"`)).toBe(1);
  });

  it("draws arches, dashes and escaped text", () => {
    const arcs = drawing("((...))", undefined, "arc_plot");
    const text = svg(arcs);
    const { view } = exportFrame(arcs);
    const X = (i: number) => +(arcs.x[i] * view.scale + view.ox).toFixed(2), Y = (i: number) => +(arcs.y[i] * view.scale + view.oy).toFixed(2);
    // The outer pair's arch: from nucleotide 7 up and over to nucleotide 1, counter-clockwise on screen.
    const radius = +((X(6) - X(0)) / 2).toFixed(2);
    expect(text).toContain(`M${X(6)} ${Y(6)}L${X(6)} ${Y(6)}A${radius} ${radius} 0 0 0 ${X(0)} ${Y(0)}`);
    const knot = svg(drawing("((..[[..))..]]"));
    expect(count(knot, "stroke-dasharray=")).toBe(1);
    const odd = svg(drawing("(((....)))", "G&<AAAACCC"));
    expect(odd).toContain(">&amp;</text>");
    expect(odd).toContain(">&lt;</text>");
    expect(odd).toMatch(/font-family="ui-sans-serif, system-ui, sans-serif" font-size="[\d.]+" font-weight="600" text-anchor="middle"/);
  });

  it("draws the scale of the measurements under the drawing when asked, in a taller frame", () => {
    const d = drawing("((...))", "GGAAACC");
    const look = { style: "disks" as Style, coloring: colorize("data", { pairMap: d.pairMap, values: Float64Array.of(0, NaN, NaN, 0.2, NaN, NaN, 20) }, false) };
    const plain = toSvg(d, look, THEME, null), keyed = toSvg(d, look, THEME, null, "", true);
    expect(plain).not.toContain("no data");
    for (const label of [">0<", ">20<", ">no data<"]) expect(keyed).toContain(label);
    expect(exportFrame(d, look.coloring.legend).height).toBeGreaterThan(exportFrame(d).height);
    expect(exportFrame(d, look.coloring.legend).width).toBeGreaterThanOrEqual(exportFrame(d).width);
    // A scale from 0 to 100 is not the picture of one from 0 to 20.
    const other = { ...look, coloring: colorize("data", { pairMap: d.pairMap, values: Float64Array.of(0, NaN, NaN, 1, NaN, NaN, 100) }, false) };
    expect(toSvg(d, other, THEME, null, "", true)).not.toBe(keyed);
  });

  it("handles an empty drawing", () => {
    const empty = svg(drawing(""));
    expect(empty).toMatch(/^<svg [^>]*viewBox="0 0 \d+ \d+"/);
    expect(empty).not.toContain("NaN");
    expect(empty).not.toContain("Infinity");
  });
});
