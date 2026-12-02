<script lang="ts">
  // Many structures drawn side by side, each fitted to its tile; a click opens one in the editor.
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
    onpick: (at: number) => void;
  }
  const { tiles, engine, options, colorMode, style, settings, dark, onpick }: Props = $props();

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
  /** Columns that keep every tile on screen and near `TILE_ASPECT`. */
  const columns = $derived(Math.max(1, Math.min(tiles.length, Math.round(Math.sqrt((tiles.length * width) / (TILE_ASPECT * Math.max(height, 1)))))));

  const layouts = new Map<string, LayoutResult>();
  function layoutOf(structure: string): LayoutResult {
    const key = `${options.exterior}|${options.diagram}|${options.orientation}|${structure}`;
    let layout = layouts.get(key);
    if (!layout) {
      if (layouts.size >= KEPT_LAYOUTS) layouts.clear();
      layouts.set(key, (layout = engine.layout(structure, options)));
    }
    return layout;
  }

  /** Tiles waiting to be drawn, one per turn of the event loop so the page stays live. */
  const waiting = new Map<HTMLCanvasElement, () => void>();
  function drawNext() {
    const [first] = waiting;
    if (!first) return;
    waiting.delete(first[0]);
    first[1]();
    if (waiting.size) setTimeout(drawNext);
  }

  /** Draw `entry` on its canvas, now and whenever it or the look changes; what cannot be drawn says why. */
  function drawn(canvas: HTMLCanvasElement, tile: { entry: Entry; look: unknown }) {
    const queue = ({ entry }: { entry: Entry; look: unknown }) => {
      if (!waiting.size) setTimeout(drawNext);
      waiting.set(canvas, () => {
        const context = canvas.getContext("2d")!;
        const ratio = window.devicePixelRatio || 1;
        const [w, h] = [canvas.clientWidth, canvas.clientHeight];
        [canvas.width, canvas.height] = [w * ratio, h * ratio];
        context.setTransform(ratio, 0, 0, ratio, 0, 0);
        const theme = themeOf(canvas, dark);
        try {
          const { structure, sequence } = engine.parseStructure([entry.sequence, entry.structure].filter(Boolean).join("\n"));
          const layout = layoutOf(structure);
          const drawing = toDrawing(layout, layout.x, layout.y, { sequence, overlapping: [] });
          const values = entry.values?.length === structure.length ? parseValues(entry.values.join(" "), structure.length) : undefined;
          const coloring = colorize(colorMode, { pairMap: layout.pairMap, sequence, values }, dark);
          paint(context, drawing, fitView(drawing, w, h, TILE_MARGIN), theme, w, h, { coloring, style, settings });
          canvas.title = "";
        } catch (err) {
          context.clearRect(0, 0, w, h);
          canvas.title = err instanceof Error ? err.message : String(err);
          context.fillStyle = theme.red;
          context.font = "12px ui-sans-serif, system-ui, sans-serif";
          context.fillText("cannot be drawn (hover for why)", 10, 20);
        }
      });
    };
    queue(tile);
    return { update: queue, destroy: () => void waiting.delete(canvas) };
  }
</script>

<div class="gallery" bind:this={root} style:grid-template-columns={`repeat(${columns}, minmax(0, 1fr))`}>
  {#each tiles as { at, entry } (at)}
    <button onclick={() => onpick(at)} title={entry.detail ?? "Open in the editor"}>
      <canvas use:drawn={{ entry, look: [colorMode, style, settings, dark, options, width, height, columns] }}></canvas>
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
  canvas { width: 100%; height: 100%; min-height: 0; }
  span { display: flex; justify-content: space-between; gap: 8px; padding: 4px 8px; border-top: 1px solid var(--line); font-size: 12px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  small { color: var(--muted); }
</style>
