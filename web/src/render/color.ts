/** Coloring modes: one palette index per nucleotide, computed once per change, never per frame. */

export const COLOR_MODES = ["base", "paired", "element", "position", "strand", "data", "plain"] as const;
export type ColorMode = (typeof COLOR_MODES)[number];

export type Legend =
  | { kind: "swatches"; items: { label: string; color: string }[] }
  | { kind: "ramp"; colors: string[]; low: string; high: string; missing?: string };

export interface Coloring {
  /** Palette slot of each nucleotide. */
  index: Uint8Array | Uint16Array;
  palette: string[];
  /** Text color readable on each palette color. */
  inks: string[];
  legend: Legend;
}

export interface ColorInput {
  pairMap: Int32Array;
  /** Every pair, a pseudoknot's too, where `pairMap` holds only the nested ones; those nucleotides are paired as well. */
  allPairs?: Int32Array;
  sequence?: string;
  /** One value per nucleotide, `NaN` where there is no measurement. */
  values?: Float64Array;
  /** Last nucleotide of every strand but the final one. */
  strandEnds?: readonly number[];
}

/** [dark theme, light theme]. */
type Pair = [string, string];
const BASES: Record<string, Pair> = {
  A: ["#5cb1ff", "#2d8fe6"],
  U: ["#f3b55a", "#dd9a2f"],
  G: ["#5ccb84", "#2fae5e"],
  C: ["#f27a92", "#dd5876"],
};
const OTHER_BASE: Pair = ["#6b756f", "#8a938f"];
const PAIRED: Pair = ["#6f8fae", "#4f7399"];
const UNPAIRED: Pair = ["#b9a56a", "#b08f3c"];
const PLAIN: Pair = ["#9aa7b1", "#6f7f8c"];
const NO_DATA: Pair = ["#565f5b", "#b4bcb8"];
/** Okabe–Ito hues (distinguishable with color-vision deficiency), in `ELEMENTS` order. */
const ELEMENT_COLORS: Pair[] = [
  ["#5aa9e6", "#0072b2"],
  ["#f0a94c", "#d98c00"],
  ["#4fc79a", "#009e73"],
  ["#e98bb8", "#cc79a7"],
  ["#a7b0ac", "#8a938f"],
];
/** One hue per strand; later strands reuse them in order (`strand_colors` in `render_svg.cpp`). */
const STRAND_COLORS = ELEMENT_COLORS.slice(0, 4);
export const ELEMENTS = ["Helix", "Hairpin loop", "Internal loop / bulge", "Multiloop", "Exterior"] as const;

/**
 * Ramp stops per theme, [dark, light]: each end must stay visible against
 * that theme's canvas, where rings, letters and traces have no outline.
 */
const POSITION_RAMP: [string[], string[]] = [
  ["#7b6ee0", "#4c8fe0", "#2fb5c4", "#3ccf91", "#9bdc4a", "#fde725"],
  ["#440154", "#482878", "#3e4a89", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#a5d02c"],
];
const DATA_RAMP: [string[], string[]] = [
  ["#fff3b0", "#fecc5c", "#fd8d3c", "#f4502f", "#e0264a"],
  ["#e3cc6a", "#f8b64c", "#f58a36", "#e3432a", "#a8102c"],
];
const RAMP_STEPS = 32;

function rgb(hex: string): [number, number, number] {
  const v = parseInt(hex.slice(1), 16);
  return [v >> 16, (v >> 8) & 255, v & 255];
}

/** `steps` colors evenly spaced along the piecewise-linear ramp through `stops`. */
export function ramp(stops: string[], steps = RAMP_STEPS): string[] {
  const out: string[] = [];
  for (let k = 0; k < steps; k++) {
    const t = (k / (steps - 1)) * (stops.length - 1);
    const i = Math.min(Math.floor(t), stops.length - 2);
    const a = rgb(stops[i]), b = rgb(stops[i + 1]);
    const mix = a.map((channel, c) => Math.round(channel + (b[c] - channel) * (t - i)));
    out.push(`#${mix.map((channel) => channel.toString(16).padStart(2, "0")).join("")}`);
  }
  return out;
}

/** WCAG relative luminance of a color. */
function luminance(hex: string): number {
  const [r, g, b] = rgb(hex).map((channel) => {
    const c = channel / 255;
    return c <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4;
  });
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}

const contrast = (a: number, b: number) => (Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05);

/** Dark or white text, whichever has the higher contrast on `hex`. */
function inkOn(hex: string): string {
  const fill = luminance(hex);
  return contrast(fill, luminance("#0f1413")) > contrast(fill, 1) ? "#0f1413" : "#ffffff";
}

/** The contrast a color drawn bare on the canvas must reach (WCAG 1.4.11, graphics and large text). */
const BARE_CONTRAST = 3;
/** Steps from a color to black or white among which `legible` picks. */
const LEGIBLE_STEPS = 16;

/**
 * `hex` as drawn with no disk behind it (a letter, ring or trace on `canvas`): itself when it shows well enough, else
 * moved toward black on a light canvas or white on a dark one, by the fewest sixteenths that do. Mirrors `legible` in
 * render_svg.cpp.
 */
export function legible(hex: string, canvas: string): string {
  const ground = luminance(canvas), toward = ground > 0.18 ? 0 : 255;
  for (let step = 0; step <= LEGIBLE_STEPS; step++) {
    const mixed = `#${rgb(hex).map((channel) => Math.round(channel + ((toward - channel) * step) / LEGIBLE_STEPS).toString(16).padStart(2, "0")).join("")}`;
    if (contrast(luminance(mixed), ground) >= BARE_CONTRAST) return mixed;
  }
  return hex;
}

/**
 * Structure element of each nucleotide, as an index into `ELEMENTS`: paired
 * nucleotides are helix; an unpaired one takes the kind of the loop that
 * encloses it (by how many helices branch off it), or exterior.
 */
export function elements(pairMap: Int32Array): Uint8Array {
  const n = pairMap.length;
  const owner = new Int32Array(n).fill(-1); // opening nucleotide of the enclosing pair
  const branches = new Int32Array(n);
  const open: number[] = [];
  for (let i = 0; i < n; i++) {
    const j = pairMap[i];
    if (j < 0) owner[i] = open.length ? open[open.length - 1] : -1;
    else if (j > i) {
      if (open.length) branches[open[open.length - 1]]++;
      open.push(i);
    } else open.pop();
  }
  const kind = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    if (pairMap[i] >= 0) kind[i] = 0;
    else if (owner[i] < 0) kind[i] = 4;
    else kind[i] = Math.min(branches[owner[i]], 2) + 1;
  }
  return kind;
}

function swatches(entries: { label: string; color: Pair }[], index: Uint8Array, dark: boolean): Coloring {
  const palette = entries.map((entry) => entry.color[dark ? 0 : 1]);
  const used = new Set(index);
  return {
    index,
    palette,
    inks: palette.map(inkOn),
    legend: { kind: "swatches", items: entries.map((entry, k) => ({ label: entry.label, color: palette[k] })).filter((_, k) => used.has(k)) },
  };
}

/** Values binned along a ramp; non-finite values take one extra "no data" slot. */
function ramped(stops: string[], values: ArrayLike<number>, low: string, high: string, dark: boolean): Coloring {
  let min = Infinity, max = -Infinity, missing = false;
  for (let i = 0; i < values.length; i++) {
    const value = values[i];
    if (Number.isFinite(value)) {
      min = Math.min(min, value);
      max = Math.max(max, value);
    } else missing = true;
  }
  const colors = ramp(stops);
  const span = max - min || 1;
  const index = new Uint8Array(values.length);
  for (let i = 0; i < values.length; i++) {
    index[i] = Number.isFinite(values[i]) ? Math.round(((values[i] - min) / span) * (RAMP_STEPS - 1)) : RAMP_STEPS;
  }
  const palette = [...colors, NO_DATA[dark ? 0 : 1]];
  return {
    index,
    palette,
    inks: palette.map(inkOn),
    legend: { kind: "ramp", colors, low, high, missing: missing ? palette[RAMP_STEPS] : undefined },
  };
}

/** `coloring` with per-nucleotide fills ("#rrggbb") that win over the mode's colors. */
export function withFills(coloring: Coloring, fills: ReadonlyMap<number, string>): Coloring {
  if (!fills.size) return coloring;
  const palette = [...coloring.palette];
  const index = Uint16Array.from(coloring.index);
  const slots = new Map<string, number>();
  for (const [i, color] of fills) {
    if (i >= index.length) continue;
    if (!slots.has(color)) slots.set(color, palette.push(color) - 1);
    index[i] = slots.get(color)!;
  }
  return { ...coloring, index, palette, inks: palette.map(inkOn) };
}

const format = (value: number) => (Number.isFinite(value) ? String(+value.toPrecision(3)) : "–");

/** The coloring for `mode`. Modes missing their input fall back: base → paired, data → all "no data". */
export function colorize(mode: ColorMode, input: ColorInput, dark: boolean): Coloring {
  const n = input.pairMap.length;
  const index = new Uint8Array(n);
  if (mode === "base" && input.sequence) {
    const letters = ["A", "U", "G", "C"];
    for (let i = 0; i < n; i++) {
      const base = input.sequence[i]?.toUpperCase().replace("T", "U");
      const slot = letters.indexOf(base);
      index[i] = slot < 0 ? 4 : slot;
    }
    return swatches([...letters.map((label) => ({ label, color: BASES[label] })), { label: "Other", color: OTHER_BASE }], index, dark);
  }
  if (mode === "element") {
    const kinds = elements(input.pairMap);
    input.allPairs?.forEach((partner, i) => partner >= 0 && (kinds[i] = 0)); // a pseudoknot's pairs are helix too
    return swatches(ELEMENTS.map((label, k) => ({ label, color: ELEMENT_COLORS[k] })), kinds, dark);
  }
  if (mode === "position") {
    return ramped(POSITION_RAMP[dark ? 0 : 1], Float64Array.from({ length: n }, (_, i) => i), "5′", "3′", dark);
  }
  if (mode === "strand") {
    const ends = input.strandEnds ?? [];
    for (let i = 0, strand = 0; i < n; i++) {
      index[i] = strand % STRAND_COLORS.length;
      if (i === ends[strand]) strand++;
    }
    const shown = Math.min(ends.length + 1, STRAND_COLORS.length);
    const label = (k: number) => (ends.length < STRAND_COLORS.length ? `Strand ${k + 1}` : `Strand ${k + 1}, ${k + 1 + STRAND_COLORS.length}, …`);
    return swatches(STRAND_COLORS.slice(0, shown).map((color, k) => ({ label: label(k), color })), index, dark);
  }
  if (mode === "data") {
    const values = input.values?.length === n ? input.values : new Float64Array(n).fill(NaN);
    let min = Infinity, max = -Infinity;
    for (const value of values) {
      if (Number.isFinite(value)) {
        min = Math.min(min, value);
        max = Math.max(max, value);
      }
    }
    return ramped(DATA_RAMP[dark ? 0 : 1], values, format(min), format(max), dark);
  }
  if (mode === "plain") return swatches([{ label: "Nucleotide", color: PLAIN }], index, dark);
  for (let i = 0; i < n; i++) index[i] = input.pairMap[i] >= 0 || (input.allPairs?.[i] ?? -1) >= 0 ? 0 : 1;
  return swatches([{ label: "Paired", color: PAIRED }, { label: "Unpaired", color: UNPAIRED }], index, dark);
}
