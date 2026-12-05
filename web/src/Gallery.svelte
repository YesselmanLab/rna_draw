<script lang="ts">
  // Many structures drawn side by side, each fitted to its tile; a click opens one in the editor.
  import type { Engine, LayoutOptions, LayoutResult } from "./engine/core";
  import type { Entry } from "./io/table";
  import { parseValues } from "./io/parse";
  import { openDocument } from "./model/document";
  import type { EditorModel } from "./model/model";
  import { colorize, withFills, type ColorMode, type Coloring } from "./render/color";
  import { fitView, paint, themeOf, toDrawing, type Drawing, type Settings, type Style } from "./render/paint";

  /** A scene's own look: how it is colored and drawn, and what a fresh layout of it is made with. */
  type TileLook = { colorMode: ColorMode; style: Style; settings: Settings; numberEvery?: number; options?: LayoutOptions };

  interface Props {
    /** The structures to draw, each with its row in the table. */
    /** A tile with a `look` of its own is drawn with it, the rest with the look given for all. */
    /** `drawn` is a drawing ready to paint (the scene in the editor); `document` a saved one, shown with its own coordinates, colors and marks. */
    tiles: { at: number; entry: Entry; look?: TileLook; document?: Record<string, unknown> | null; drawn?: { drawing: Drawing; coloring: Coloring } }[];
    engine: Engine;
    options: LayoutOptions;
    colorMode: ColorMode;
    style: Style;
    settings: Settings;
    dark: boolean;
    /** The scene the editor holds, marked among the tiles. */
    current: number;
    onpick: (at: number) => void;
  }
  const { tiles, engine, options, colorMode, style, settings, dark, current, onpick }: Props = $props();

  /** Room between a drawing and the edge of its tile, in pixels. */
  const TILE_MARGIN = 14;
  /** How many laid-out structures are kept for paging back and for a change of colors. */
  const KEPT_LAYOUTS = 400;

  let root = $state<HTMLElement>();
  let width = $state(0), height = $state(0);
  $effect(() => {
    const observer = new ResizeObserver(([{ contentRect }]) => ([width, height] = [contentRect.width, contentRect.height]));
    observer.observe(root!);
    return () => observer.disconnect();
  });
  /** The number of columns that gives the largest square in each cell: two scenes on a wide window sit side by side. */
  const columns = $derived.by(() => {
    const size = (count: number) => Math.min(width / count, height / Math.ceil(tiles.length / count));
    return tiles.reduce((best, _, k) => (size(k + 1) > size(best) ? k + 1 : best), 1);
  });

  const layouts = new Map<string, LayoutResult>();
  function layoutOf(structure: string, strandEnds: readonly number[], made: LayoutOptions): LayoutResult {
    const key = `${made.exterior}|${made.diagram}|${made.orientation}|${made.dockPseudoknots}|${made.helixWidth}|${structure}|${strandEnds}`;
    let layout = layouts.get(key);
    if (!layout) {
      if (layouts.size >= KEPT_LAYOUTS) layouts.clear();
      layouts.set(key, (layout = engine.layout(structure, { ...made, strandEnds })));
    }
    return layout;
  }
  /** Saved drawings opened once each: a scene's document is replaced, never changed, when the scene is kept again. */
  const opened = new WeakMap<object, EditorModel>();
  function modelOf(document: Record<string, unknown>): EditorModel {
    let model = opened.get(document);
    if (!model) opened.set(document, (model = openDocument(engine, document).model));
    return model;
  }

  /** A row's values for a molecule of `length`; a list that does not fit or cannot be read leaves the tile its structure. */
  function valuesOf(entry: Entry, length: number) {
    if (entry.values?.length !== length) return undefined;
    try {
      return parseValues(entry.values.join(" "), length);
    } catch {
      return undefined;
    }
  }

  /** How much of a sequence a tile shows to tell it from another of the same name, in letters. */
  const PREVIEW = 12;
  /** The names more than one tile carries. */
  const sameName = $derived(new Set(tiles.map(({ entry }) => entry.label).filter((label, k, all) => all.indexOf(label) !== k)));

  const canvases = $state<HTMLCanvasElement[]>([]);

  /**
   * Draw every tile fitted to its own room, so a small structure beside a large
   * one is as easy to see. What cannot be drawn says why.
   */
  function drawAll() {
    const theme = themeOf(root!, dark);
    const ready = prepare();
    paintAll(ready, theme);
  }

  /** The tiles on screen as drawings, in order, and how many the grid puts in a row: what an export of the grid shows. */
  export function grid() {
    const drawings = prepare().flatMap((tile, k) => (typeof tile === "string" ? [] : [{ drawing: tile.drawing, look: { coloring: tile.coloring, style: tile.look.style, settings: tile.look.settings }, label: tiles[k].entry.label }]));
    return { tiles: drawings, columns };
  }

  /** Each tile as a drawing with its look and colors, or why it cannot be drawn. */
  function prepare() {
    return tiles.map(({ entry, look, document, drawn }) => {
      try {
        if (drawn) return { ...drawn, look: look ?? { colorMode, style, settings } };
        const stored = (document?.derived as { layout?: unknown } | undefined)?.layout && (look?.options?.diagram ?? "standard") === "standard";
        if (document && stored && look) {
          // A saved drawing is shown as it was left: moved by hand, with the colors, marks and pair symbols it was given.
          const model = modelOf(document), marks = model.annotations, sequence = marks.sequence?.trim() || undefined;
          const values = valuesOf(entry, model.structure.length);
          const coloring = colorize(look.colorMode, { pairMap: model.layout.pairMap, allPairs: engine.pairMap(model.structure), sequence, values, strandEnds: marks.strandEnds }, dark);
          return {
            drawing: toDrawing(model.layout, model.x, model.y, { sequence, strandEnds: marks.strandEnds, overlapping: [], highlights: marks.highlights, pairs: model.drawnPairs(), numberStart: marks.view.number_start, numberEvery: look.numberEvery }),
            look, coloring: withFills(coloring, marks.colors),
          };
        }
        const { structure, sequence, strandEnds } = engine.parseStructure([entry.sequence, entry.structure].filter(Boolean).join("\n"));
        const allPairs = engine.pairMap(structure); // unmatched brackets are refused here, before a layout is made of them
        const layout = layoutOf(structure, strandEnds, look?.options ?? options);
        const values = valuesOf(entry, structure.length);
        return { drawing: toDrawing(layout, layout.x, layout.y, { sequence, strandEnds, overlapping: [] }), look: look ?? { colorMode, style, settings }, coloring: colorize(look?.colorMode ?? colorMode, { pairMap: layout.pairMap, allPairs, sequence, values, strandEnds }, dark) };
      } catch (err) {
        return err instanceof Error ? err.message : String(err);
      }
    });
  }

  function paintAll(ready: ReturnType<typeof prepare>, theme: ReturnType<typeof themeOf>) {
    const ratio = window.devicePixelRatio || 1;
    const fits = ready.map((tile, k) => (typeof tile === "string" ? null : fitView(tile.drawing, canvases[k].clientWidth, canvases[k].clientHeight, TILE_MARGIN, true)));
    ready.forEach((tile, k) => {
      const canvas = canvases[k], fit = fits[k];
      const context = canvas.getContext("2d")!;
      const [w, h] = [canvas.clientWidth, canvas.clientHeight];
      [canvas.width, canvas.height] = [w * ratio, h * ratio];
      context.setTransform(ratio, 0, 0, ratio, 0, 0);
      if (typeof tile === "string" || !fit) {
        canvas.title = String(tile);
        context.fillStyle = theme.red;
        context.font = "12px ui-sans-serif, system-ui, sans-serif";
        // Why, in the tile itself and wrapped to it: a row that cannot be read is not mistaken for one that can.
        const lines = [""];
        for (const word of `Cannot be drawn: ${tile}`.split(" ")) {
          const longer = `${lines.at(-1)} ${word}`.trim();
          if (context.measureText(longer).width > w - 20 && lines.at(-1)) lines.push(word);
          else lines[lines.length - 1] = longer;
        }
        lines.forEach((line, row) => context.fillText(line, 10, 20 + 16 * row));
        return;
      }
      canvas.title = "";
      paint(context, tile.drawing, fit, theme, w, h, { coloring: tile.coloring, style: tile.look.style, settings: tile.look.settings });
    });
  }

  // Redraw after the page has laid the tiles out, whenever the rows, the look or the room changes.
  $effect(() => {
    void [tiles, colorMode, style, settings, dark, options, width, height, columns];
    const timer = setTimeout(drawAll);
    return () => clearTimeout(timer);
  });
</script>

<div class="gallery" bind:this={root} style:grid-template-columns={`repeat(${columns}, minmax(0, 1fr))`}>
  {#each tiles as { at, entry }, k (at)}
    <button class:on={at === current} aria-current={at === current} onclick={() => onpick(at)} title={entry.detail ?? "Open in the editor"}>
      <span>{entry.label}<small>{sameName.has(entry.label) && entry.sequence ? `${entry.sequence.slice(0, PREVIEW)}${entry.sequence.length > PREVIEW ? "…" : ""} · ` : ""}{entry.structure.replace(/[&+\s]/g, "").length.toLocaleString()} nt</small></span>
      <canvas bind:this={canvases[k]}></canvas>
    </button>
  {/each}
</div>

<style>
  .gallery {
    position: absolute;
    inset: 0;
    z-index: 3;
    display: grid;
    grid-auto-rows: minmax(0, 1fr);
    gap: 8px;
    padding: 10px;
    background: var(--canvas);
  }
  button {
    display: grid;
    grid-template-rows: auto minmax(0, 1fr);
    min-width: 0;
    padding: 0;
    overflow: hidden;
    font: inherit;
    color: var(--ink);
    background: var(--canvas);
    border: 1px solid var(--line);
    border-radius: 8px;
    cursor: pointer;
  }
  button:hover { border-color: var(--accent); }
  button.on { border-color: var(--accent); box-shadow: 0 0 0 2px color-mix(in srgb, var(--accent) 35%, transparent); }
  canvas { width: 100%; height: 100%; min-height: 0; }
  span { display: flex; justify-content: space-between; gap: 8px; padding: 4px 8px; border-bottom: 1px solid var(--line); font-size: 12.5px; font-weight: 600; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  small { color: var(--muted); font-weight: 400; }
</style>
