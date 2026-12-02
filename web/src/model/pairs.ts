/**
 * Base-pair symbols: what is drawn on the rung between two paired nucleotides.
 *
 * A Leontis–Westhof pair type (edges, cis/trans) comes from 3D structure, not
 * from a dot-bracket, so the automatic styles use base composition only
 * (`AUTO_BY_BOND`); every edge symbol is a manual annotation. Symbol keys are
 * a saved file format: never rename one.
 */

export type Bond = "gc" | "au" | "gu" | "other";
export type Marker = "circle" | "square" | "triangle";

export interface PairSymbol {
  key: string;
  label: string;
  /** Short glyph for the picker. */
  glyph: string;
  group: "quick" | "canonical" | "edge";
  /** 1 rung line, or 2 parallel lines. */
  lines: 1 | 2;
  /** None, one at the midpoint, or two (the first on the 5′ nucleotide's side). */
  markers: Marker[];
  /** Markers filled (cis) or open (trans). */
  filled: boolean;
}

const EDGES = {
  w: { name: "WC", marker: "circle", glyphs: "●○" },
  h: { name: "Hoogsteen", marker: "square", glyphs: "■□" },
  s: { name: "Sugar", marker: "triangle", glyphs: "▶▷" },
} as const;
type Edge = keyof typeof EDGES;
/** Edge pairs with their picker label; each gets a cis and a trans symbol. */
const EDGE_ROWS: [Edge, Edge, string][] = [
  ["w", "w", "WC / WC"],
  ["w", "h", "WC / Hoogsteen"],
  ["w", "s", "WC / Sugar"],
  ["h", "h", "Hoogsteen / Hoog"],
  ["h", "s", "Hoog / Sugar"],
  ["s", "s", "Sugar / Sugar"],
];

function edgeSymbol(a: Edge, b: Edge, label: string, cis: boolean): PairSymbol {
  const sides = a === b ? [a] : [a, b];
  return {
    key: `${a}${b}_${cis ? "cis" : "trans"}`,
    label: `${label} · ${cis ? "cis" : "trans"}`,
    glyph: sides.map((edge) => EDGES[edge].glyphs[cis ? 0 : 1]).join(""),
    group: "edge",
    lines: 1,
    markers: sides.map((edge) => EDGES[edge].marker),
    filled: cis,
  };
}

const SYMBOL_LIST: PairSymbol[] = [
  { key: "large", label: "Large (plain rung)", glyph: "—", group: "quick", lines: 1, markers: [], filled: false },
  { key: "circle", label: "Circle", glyph: "○", group: "quick", lines: 1, markers: ["circle"], filled: false },
  { key: "line", label: "Line (single rung)", glyph: "─", group: "quick", lines: 1, markers: [], filled: false },
  { key: "unknown", label: "Non-canonical · type unknown", glyph: "•", group: "quick", lines: 1, markers: ["circle"], filled: true },
  { key: "au_cis_wc", label: "AU · cis Watson–Crick", glyph: "—", group: "canonical", lines: 1, markers: [], filled: false },
  { key: "gc_cis_wc", label: "GC · cis Watson–Crick", glyph: "═", group: "canonical", lines: 2, markers: [], filled: false },
  // Drawn open although its picker glyph is filled: the wobble's orientation is unknown.
  { key: "gu_wobble", label: "GU wobble", glyph: "●", group: "canonical", lines: 1, markers: ["circle"], filled: false },
  { key: "gu_wobble_trans", label: "GU wobble · trans", glyph: "○", group: "canonical", lines: 1, markers: ["circle"], filled: false },
  ...EDGE_ROWS.flatMap(([a, b, label]) => [edgeSymbol(a, b, label, true), edgeSymbol(a, b, label, false)]),
];
export const PAIR_SYMBOLS: ReadonlyMap<string, PairSymbol> = new Map(SYMBOL_LIST.map((symbol) => [symbol.key, symbol]));

/** The symbol each base composition gets automatically: the whole inferable set. */
export const AUTO_BY_BOND: Record<Bond, string> = { gc: "gc_cis_wc", au: "au_cis_wc", gu: "gu_wobble", other: "unknown" };

/** A pair's composition class, T read as U; "other" for anything non-canonical or unknown. */
export function bondType(a: string, b: string): Bond {
  const pair = [a, b].map((base) => base.toUpperCase().replace("T", "U").trim()).sort().join("");
  return pair === "CG" ? "gc" : pair === "AU" ? "au" : pair === "GU" ? "gu" : "other";
}

/**
 * The symbol to draw for one pair. A per-pair override wins; then the
 * document's pair style: an explicit Leontis–Westhof default, a quick pick,
 * "classic" (by composition), or "auto": a plain gapped line on disks, the
 * composition symbol between letters.
 */
export function resolvePairSymbol(
  bond: Bond,
  override: string | undefined,
  style: { pair_style: string; pair_lw_default: string; render_style: string },
): string {
  if (override !== undefined) return override;
  if (style.pair_style === "lw") return style.pair_lw_default;
  if (["large", "circle", "line"].includes(style.pair_style)) return style.pair_style;
  if (style.pair_style !== "classic" && style.render_style !== "letters") return "line";
  return AUTO_BY_BOND[bond];
}

/** The saved key of pair `(i, j)`: "lower-higher". */
export function pairKey(i: number, j: number): string {
  return `${Math.min(i, j)}-${Math.max(i, j)}`;
}

/** `pairKey` read back as `[lower, higher]`, or null when malformed. */
export function parsePairKey(key: string): [number, number] | null {
  if (!/^\d+-\d+$/.test(key)) return null;
  const [a, b] = key.split("-").map(Number);
  return [Math.min(a, b), Math.max(a, b)];
}
