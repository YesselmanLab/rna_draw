/**
 * rna_draw as a library: a secondary structure in, an SVG out, with the editor's layout engine and
 * renderer. Published to npm as `rna-draw` (`npm run build:lib`).
 *
 *     import { draw } from "rna-draw";
 *     const { svg, flagged } = await draw("((((....))))", { sequence: "GGCAGAAAUGCC" });
 */
import { createEngine, drawnLayout, type Engine, type LayoutOptions, type LayoutResult } from "./engine/core";
import createRnaLayout from "./engine/wasm/rna_layout.mjs";
import { colorize, type ColorMode } from "./render/color";
import { toDrawing, type Style, type Theme } from "./render/paint";
import { exportFrame, toSvg } from "./render/svg";

export type { ColorMode, LayoutResult, Style, Theme };

/** The editor's two themes (the `--canvas`, `--ink`, … of App.svelte). */
export const THEMES: { light: Theme; dark: Theme } = {
  light: { dark: false, canvas: "#fbfcfc", ink: "#1a1f1d", faint: "#8a938f", red: "#d1383d", amber: "#b7791f", accent: "#0f9d8f" },
  dark: { dark: true, canvas: "#0b0e0d", ink: "#e8ecea", faint: "#6b756f", red: "#e5484d", amber: "#f2c14e", accent: "#2bd4c2" },
};

/** How the structure is laid out; every key is optional. */
export type LayoutChoices = Pick<LayoutOptions, "exterior" | "diagram" | "orientation" | "dockPseudoknots" | "helixWidth">;

export interface DrawOptions extends LayoutChoices {
  /** One letter per nucleotide; may instead be the first line of the structure text. */
  sequence?: string;
  /** What colors the nucleotides. Default: `base` with a sequence, `paired` without, `data` with data. */
  color?: ColorMode;
  /** `disks` (default), `rings`, `letters` or `trace`. */
  style?: Style;
  /** One value per nucleotide, such as reactivity; `null` or `NaN` marks a missing one. */
  data?: ArrayLike<number | null>;
  /** `false` for no position numbers, or the interval between them; left out to go by length. */
  numbers?: number | false;
  /** Colors for a dark page. */
  dark?: boolean;
  /** Fill behind the drawing; left out for a transparent image. */
  background?: string;
  /** Colors of the letters, lines and labels, over those of the theme. */
  theme?: Partial<Theme>;
}

export interface Drawn {
  /** A standalone SVG document. */
  svg: string;
  /** Its size in pixels. */
  width: number;
  height: number;
  /** True when nucleotides overlap; they are ringed in red. Never silent. */
  flagged: boolean;
  /** Where the SVG draws each nucleotide's center, in its pixels. */
  x: Float64Array;
  y: Float64Array;
}

let engine: Promise<Engine> | undefined;
const loaded = () => (engine ??= createRnaLayout().then(createEngine));

/** A structure as given: dot-bracket, optionally under its sequence line, strands split by `+` or `&`. */
async function read(structure: string, sequence?: string) {
  return (await loaded()).parseStructure([sequence, structure].filter(Boolean).join("\n"));
}

/** Lay `structure` out without drawing it: engine coordinates (y up) and whether it is flagged. */
export async function layout(structure: string, options: LayoutChoices = {}): Promise<LayoutResult> {
  const input = await read(structure);
  return (await loaded()).layout(input.structure, { ...options, strandEnds: input.strandEnds });
}

/** Draw `structure` (dot-bracket; pseudoknots in `[]`, `{}`, `<>`; strands split by `+` or `&`) as an SVG. */
export async function draw(structure: string, options: DrawOptions = {}): Promise<Drawn> {
  const { sequence: letters, color, style = "disks", data, numbers, dark = false, background, theme, ...choices } = options;
  const { structure: brackets, sequence, strandEnds } = await read(structure, letters);
  if (data && data.length !== brackets.length) throw new Error(`data has ${data.length} values for ${brackets.length} nucleotides.`);
  const { result, overlapping } = drawnLayout(await loaded(), brackets, { ...choices, strandEnds });
  const drawing = toDrawing(result, result.x, result.y, { sequence, strandEnds, overlapping, numberEvery: numbers === false ? 0 : numbers });
  const values = data && Float64Array.from(data, (value) => value ?? NaN);
  const coloring = colorize(color ?? (values ? "data" : sequence ? "base" : "paired"), { pairMap: result.pairMap, sequence, values, strandEnds }, dark);
  const svg = toSvg(drawing, { coloring, style }, { ...THEMES[dark ? "dark" : "light"], ...theme }, background ?? null);
  const { view, width, height } = exportFrame(drawing);
  return {
    svg, width, height,
    flagged: result.flagged || overlapping.length > 0,
    x: drawing.x.map((value) => value * view.scale + view.ox),
    y: drawing.y.map((value) => value * view.scale + view.oy),
  };
}
