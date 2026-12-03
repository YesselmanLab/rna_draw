/** What a drawing carries besides coordinates: sequence, display settings, colors, highlights, pair symbols. */
import { pairKey, PAIR_SYMBOLS } from "./pairs";

/**
 * Display settings saved with a document (`.rnastyle.json` → `extra.view`), so
 * the keys are a file format. Sizes are percentages of the default look.
 */
export const DEFAULT_VIEW = {
  /** "" follows the theme; any "#rrggbb" is an explicit fill. */
  background: "",
  backbone_color: "#8a8f98",
  backbone_style: "solid" as "solid" | "dash" | "dot",
  nt_edge_color: "#2b2f36",
  letter_color: "#101418",
  pair_line_style: "solid" as "solid" | "dash" | "dot",
  routed_style: "dash" as "solid" | "dash" | "dot",
  render_type: "none" as "none" | "res_type" | "paired",
  render_style: "spheres" as "spheres" | "letters",
  data_palette: "Reds",
  data_overlay: false,
  /** null: taken from the data. */
  data_vmin: null as number | null,
  data_vmax: null as number | null,
  /** Bases left uncolored by data, e.g. "GU" for DMS. */
  data_ignore_restype: "",
  sphere_pct: 100,
  letter_pct: 100,
  edge_pct: 100,
  pair_pct: 100,
  backbone_pct: 100,
  routed_pct: 100,
  bond_gap_pct: 100,
  pair_gap_pct: 100,
  show_spheres: true,
  show_letters: true,
  show_backbone: true,
  show_pairs: true,
  pair_style: "auto" as "large" | "auto" | "circle" | "lw" | "classic" | "line",
  /** The symbol every pair gets when `pair_style` is "lw". */
  pair_lw_default: "ww_cis",
  letter_font: "sans" as "sans" | "mono",
  letter_bold: true,
  /** The number shown on the first nucleotide. */
  number_start: 1,
};
export type View = typeof DEFAULT_VIEW;

export interface Highlight {
  indices: number[];
  color: string;
}

export class Annotations {
  sequence: string | null = null;
  /** Last nucleotide of every strand but the final one: the backbone stops there. */
  strandEnds: readonly number[] = [];
  view: View = { ...DEFAULT_VIEW };
  /** Per-nucleotide fill that wins over the coloring mode. */
  colors = new Map<number, string>();
  /** Highlighted groups; a nucleotide is in at most one. */
  highlights: Highlight[] = [];
  /** Manual pair symbols by `pairKey`. */
  pairSymbols = new Map<string, string>();

  clone(): Annotations {
    const copy = new Annotations();
    copy.sequence = this.sequence;
    copy.strandEnds = this.strandEnds;
    copy.view = { ...this.view };
    copy.colors = new Map(this.colors);
    copy.highlights = this.highlights.map((group) => ({ indices: [...group.indices], color: group.color }));
    copy.pairSymbols = new Map(this.pairSymbols);
    return copy;
  }

  /**
   * Set the letters: uppercased, whitespace removed, then padded with spaces
   * or cut to `length`. Returns a note when the length had to change, else "".
   */
  setSequence(text: string, length: number): string {
    const cleaned = text.toUpperCase().replace(/\s/g, "");
    this.sequence = cleaned.slice(0, length).padEnd(length, " ");
    if (!length || cleaned.length === length) return "";
    const change = cleaned.length > length ? "truncated" : "padded";
    return `sequence length ${cleaned.length} != structure length ${length}; ${change} to fit`;
  }

  color(indices: Iterable<number>, color: string): void {
    for (const i of indices) this.colors.set(i, color);
  }

  uncolor(indices: Iterable<number>): void {
    for (const i of indices) this.colors.delete(i);
  }

  /** Highlight `indices` as one group, taking them out of any group they were in. */
  highlight(indices: Iterable<number>, color: string): void {
    const claimed = new Set(indices);
    if (!claimed.size) return;
    this.highlights = this.highlights
      .map((group) => ({ ...group, indices: group.indices.filter((i) => !claimed.has(i)) }))
      .filter((group) => group.indices.length);
    this.highlights.push({ indices: [...claimed].sort((a, b) => a - b), color });
  }

  removeHighlight(position: number): void {
    if (position >= 0 && position < this.highlights.length) this.highlights.splice(position, 1);
  }

  /** Carry the marks onto an edited molecule, where nucleotide `i` is now `map[i]` (-1: deleted). */
  remap(map: Int32Array): void {
    const kept = (indices: number[]) => indices.map((i) => map[i]).filter((i) => i >= 0);
    this.colors = new Map([...this.colors].filter(([i]) => map[i] >= 0).map(([i, color]) => [map[i], color]));
    this.highlights = this.highlights.map((group) => ({ ...group, indices: kept(group.indices) })).filter((group) => group.indices.length);
    this.pairSymbols = new Map(
      [...this.pairSymbols]
        .map(([key, symbol]) => [kept(key.split("-").map(Number)), symbol] as const)
        .filter(([ends]) => ends.length === 2)
        .map(([[i, j], symbol]) => [pairKey(i, j), symbol]),
    );
  }

  /** Give pair `(i, j)` a symbol; false (nothing written) unless it is a pair and `key` a known symbol. */
  setPairSymbol(pairMap: Int32Array, i: number, j: number, key: string): boolean {
    const low = Math.min(i, j);
    if (!PAIR_SYMBOLS.has(key) || low < 0 || low === Math.max(i, j) || pairMap[low] !== Math.max(i, j)) return false;
    this.pairSymbols.set(pairKey(i, j), key);
    return true;
  }

  /** Drop symbols on pairs that no longer exist, so none survives onto a different pair. */
  prunePairSymbols(pairMap: Int32Array): void {
    for (const key of this.pairSymbols.keys()) {
      const [low, high] = key.split("-").map(Number);
      if (pairMap[low] !== high) this.pairSymbols.delete(key);
    }
  }
}
