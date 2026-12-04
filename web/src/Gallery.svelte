<script lang="ts">
  // Many structures drawn side by side at one scale; a click opens one in the editor.
  import type { Engine, LayoutOptions, LayoutResult } from "./engine/core";
  import type { Entry } from "./io/table";
  import { parseValues } from "./io/parse";
  import { colorize, type ColorMode } from "./render/color";
  import { fitView, paint, themeOf, toDrawing, type Settings, type Style } from "./render/paint";

  interface Props {
    /** The structures to draw, each with its row in the table. */
    tiles: { at: number; entry: Entry }[];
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
  /** Width over height the tiles aim for. */
  const TILE_ASPECT = 1.3;
  /** How many laid-out structures are kept for paging back and for a change of colors. */
  const KEPT_LAYOUTS = 400;

  let root = $state<HTMLElement>();
  let width = $state(0), height = $state(0);
  $effect(() => {
    const observer = new ResizeObserver(([{ contentRect }]) => ([width, height] = [contentRect.width, contentRect.height]));
    observer.observe(root!);
    return () => observer.disconnect();
  });
  /** The number of columns that gives the largest tiles: each count's tile is as wide as its cell allows at the tile's shape. */
  const columns = $derived.by(() => {
    const size = (count: number) => Math.min(width / count, (TILE_ASPECT * height) / Math.ceil(tiles.length / count));
    return tiles.reduce((best, _, k) => (size(k + 1) > size(best) ? k + 1 : best), 1);
  });

  const layouts = new Map<string, LayoutResult>();
  function layoutOf(structure: string, strandEnds: readonly number[]): LayoutResult {
    const key = `${options.exterior}|${options.diagram}|${options.orientation}|${structure}|${strandEnds}`;
    let layout = layouts.get(key);
    if (!layout) {
      if (layouts.size >= KEPT_LAYOUTS) layouts.clear();
      layouts.set(key, (layout = engine.layout(structure, { ...options, strandEnds })));
    }
    return layout;
  }

  const canvases = $state<HTMLCanvasElement[]>([]);

  /**
   * Draw every tile at one scale, the largest at which each fits its tile, so
   * nucleotides are the same size across the window and all show the same
   * detail. What cannot be drawn says why.
   */
  function drawAll() {
    const theme = themeOf(root!, dark);
    const ready = tiles.map(({ entry }) => {
      try {
        const { structure, sequence, strandEnds } = engine.parseStructure([entry.sequence, entry.structure].filter(Boolean).join("\n"));
        const layout = layoutOf(structure, strandEnds);
        const values = entry.values?.length === structure.length ? parseValues(entry.values.join(" "), structure.length) : undefined;
        return { drawing: toDrawing(layout, layout.x, layout.y, { sequence, strandEnds, overlapping: [] }), coloring: colorize(colorMode, { pairMap: layout.pairMap, sequence, values, strandEnds }, dark) };
      } catch (err) {
        return err instanceof Error ? err.message : String(err);
      }
    });
    const ratio = window.devicePixelRatio || 1;
    const fits = ready.map((tile, k) => (typeof tile === "string" ? null : fitView(tile.drawing, canvases[k].clientWidth, canvases[k].clientHeight, TILE_MARGIN, true)));
    const scale = Math.min(...fits.flatMap((fit) => (fit ? [fit.scale] : [])));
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
        context.fillText("cannot be drawn (hover for why)", 10, 20);
        return;
      }
      canvas.title = "";
      // The same point stays at the tile's centre as the scale drops from this tile's own fit to the shared one.
      const shrink = scale / fit.scale;
      const view = { scale, ox: w / 2 - (w / 2 - fit.ox) * shrink, oy: h / 2 - (h / 2 - fit.oy) * shrink };
      paint(context, tile.drawing, view, theme, w, h, { coloring: tile.coloring, style, settings });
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
      <canvas bind:this={canvases[k]}></canvas>
      <span>{entry.label}<small>{entry.structure.length.toLocaleString()} nt</small></span>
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
    grid-template-rows: minmax(0, 1fr) auto;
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
  span { display: flex; justify-content: space-between; gap: 8px; padding: 4px 8px; border-top: 1px solid var(--line); font-size: 12px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  small { color: var(--muted); }
</style>
