/**
 * `.rnadoc.json`: a saved drawing, in the format the Python package reads and
 * writes (`rna_draw/document.py`). A file holds the structure and sequence,
 * the display settings, and the coordinates as the user left them.
 */
import { ENGINES, type Engine, type LayoutOptions, type LayoutResult } from "../engine/core";
import { DEFAULT_VIEW, type Highlight } from "./annotations";
import { EditorModel } from "./model";
import { parsePairKey } from "./pairs";

export const SCHEMA = "rna_draw/document";
const STYLE_SCHEMA = "rna_draw/style";

type Json = Record<string, any>;

/** The saved form of a model's layout: coordinates as drawn now, not as first laid out. */
function layoutBand(model: EditorModel): Json {
  const points = (flat: Float64Array) => Array.from({ length: flat.length / 2 }, (_, k) => [flat[2 * k], flat[2 * k + 1]]);
  return {
    node_r: model.nodeR,
    coords: Array.from(model.x, (x, i) => [x, model.y[i]]),
    pair_map: [...model.pairMap],
    crossing_pairs: model.layout.crossingPairs,
    crossing_lines: model.layout.routedLines.map((line) => ({ i: line.i, j: line.j, points: points(line.points) })),
    engine_name: model.layout.engine,
    flagged: model.flagged,
    // Advice only: every reader re-checks the coordinates.
    checker: { verdict: model.overlaps.length ? "overlap" : "passed", node_r: model.nodeR },
  };
}

/**
 * The model as a document. Everything in `base` (the document it was opened
 * from) that the editor does not own is kept, so fields written by other
 * versions survive a save.
 */
export function toDocument(model: EditorModel, base: Json = {}): Json {
  const { sequence, strandEnds, view, colors, highlights, pairSymbols } = model.annotations;
  const source = base.source ?? {};
  // Left out of a one-strand drawing, so a reader that knows no strands sees the file it always did.
  const { strand_ends: _, ...molecule } = source.structure ?? {};
  const strands = strandEnds.length ? { strand_ends: [...strandEnds] } : {};
  const preset = typeof source.style_preset === "object" && source.style_preset ? source.style_preset : { name: "default" };
  const document: Json = {
    ...base,
    schema: SCHEMA,
    version: base.version ?? 1,
    source: {
      ...source,
      // `ss` and `seq` stay one chain, which every reader understands; the strands are beside them.
      structure: { ...molecule, ss: model.structure, seq: sequence ?? "", ...strands },
      coloring: { color_str: null, default_color: null, data: null, ...source.coloring, render_type: view.render_type },
      style_preset: { schema: STYLE_SCHEMA, version: 1, ...preset, view: { ...view } },
      style_overrides: source.style_overrides ?? {},
    },
    derived: { ...base.derived, layout: { ...base.derived?.layout, ...layoutBand(model) } },
    color_overrides: Object.fromEntries([...colors].sort((a, b) => a[0] - b[0])),
    highlights: highlights.map((group) => ({ ...group, indices: [...group.indices] })),
    pair_symbols: Object.fromEntries([...pairSymbols].sort((a, b) => parsePairKey(a[0])![0] - parsePairKey(b[0])![0])),
  };
  for (const key of ["color_overrides", "highlights", "pair_symbols"]) {
    if (!Object.keys(document[key]).length) delete document[key];
  }
  return document;
}

/** A stored layout as the engine would have returned it; its overlap claims are not carried over. */
function storedLayout(band: Json): LayoutResult {
  const coords: [number, number][] = band.coords;
  return {
    x: Float64Array.from(coords, (point) => point[0]),
    y: Float64Array.from(coords, (point) => point[1]),
    pairMap: Int32Array.from(band.pair_map),
    nodeR: band.node_r,
    engine: ENGINES.includes(band.engine_name) ? band.engine_name : "production",
    crossingPairs: band.crossing_pairs ?? [],
    routedLines: (band.crossing_lines ?? []).map((line: Json) => ({ i: line.i, j: line.j, points: Float64Array.from(line.points.flat()) })),
    flagged: false,
    numOverlaps: 0,
    exteriorUsed: "line",
    diagram: "standard",
    aspect: 1,
  };
}

/** Colors, highlights and pair symbols from a document; malformed entries are skipped. */
function restoreMarks(model: EditorModel, document: Json): void {
  const marks = model.annotations;
  const n = model.x.length;
  const inside = (i: unknown): i is number => Number.isInteger(i) && (i as number) >= 0 && (i as number) < n;
  for (const [key, color] of Object.entries(document.color_overrides ?? {})) {
    if (/^\d+$/.test(key) && inside(Number(key))) marks.colors.set(Number(key), String(color));
  }
  for (const group of (document.highlights ?? []) as Partial<Highlight>[]) {
    if (Array.isArray(group?.indices) && group.indices.every(inside)) {
      marks.highlights.push({ indices: [...group.indices], color: String(group.color ?? "#ffff00") });
    }
  }
  for (const [key, symbol] of Object.entries(document.pair_symbols ?? {})) {
    const pair = parsePairKey(key);
    if (pair) marks.setPairSymbol(model.pairMap, pair[0], pair[1], String(symbol));
  }
}

/**
 * Open a document. Stored coordinates are used as they are and re-checked: a
 * drawing that overlaps opens flagged, with `note` saying why (else ""). A
 * document without coordinates is laid out fresh, with `options`.
 *
 * @throws Error if `data` is not an `rna_draw/document`, or its layout does
 *   not fit its structure.
 */
export function openDocument(engine: Engine, data: unknown, options: LayoutOptions = {}): { model: EditorModel; note: string } {
  const document = data as Json;
  const structure = document?.source?.structure;
  if (document?.schema !== SCHEMA || typeof structure?.ss !== "string") {
    throw new Error(`not an RNA drawing document (expected schema "${SCHEMA}")`);
  }
  const band = document.derived?.layout;
  const n = structure.ss.length;
  if (band && (band.coords?.length !== n || band.pair_map?.length !== n)) {
    throw new Error(`the stored layout does not match the structure's ${n} nucleotides`);
  }
  const ends: unknown[] = Array.isArray(structure.strand_ends) ? structure.strand_ends : [];
  const strandEnds = [...new Set(ends)].filter((end): end is number => Number.isInteger(end) && (end as number) >= 0 && (end as number) < n - 1).sort((a, b) => a - b);
  const model = band ? new EditorModel(engine, structure.ss, storedLayout(band)) : EditorModel.fromStructure(engine, structure.ss, options, strandEnds);
  model.annotations.strandEnds = strandEnds;
  if (structure.seq) model.annotations.setSequence(structure.seq, n);
  const preset = document.source.style_preset;
  model.annotations.view = { ...DEFAULT_VIEW, ...(typeof preset === "object" ? preset?.view : null) };
  restoreMarks(model, document);

  const problems: string[] = [];
  if (band && model.overlaps.length) {
    const count = engine.witnesses(model.x, model.y, model.pairMap, model.nodeR).length / 5;
    problems.push(`${count} disk/backbone/pair overlap(s)`);
  }
  if (band && model.staleLines) problems.push(`${model.staleLines} routed line(s) crossing the layout`);
  const note = problems.length ? `loaded layout is NOT clean (${problems.join("; ")}) -- shown flagged, not silently clean` : "";
  return { model, note };
}
