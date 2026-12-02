/// <reference lib="webworker" />
// Layout runs here so a multi-second layout of a large structure never freezes the UI.
import { createEngine, droppedPairs, type Engine, type LayoutOptions, type LayoutResult } from "./core";
import createRnaLayout from "./wasm/rna_layout.mjs";

export interface LayoutRequest {
  id: number;
  structure: string;
  options: LayoutOptions;
}
export type LayoutReply =
  | { id: number; ok: true; result: LayoutResult; pairMap: Int32Array; overlapping: number[]; seconds: number }
  | { id: number; ok: false; error: string };

let engine: Promise<Engine> | undefined;

self.onmessage = async (event: MessageEvent<LayoutRequest>) => {
  const { id, structure, options } = event.data;
  try {
    engine ??= createRnaLayout().then(createEngine);
    const e = await engine;
    const t0 = performance.now();
    const result = e.layout(structure, options);
    const seconds = (performance.now() - t0) / 1000;
    const pairMap = result.pairMap;
    // Left-out pseudoknot pairs still show, as straight dashed connectors (the drawing is flagged).
    result.crossingPairs.push(...droppedPairs(e.pairMap(structure), result));
    const standard = result.diagram === "standard";
    const overlapping =
      standard && result.numOverlaps > 0 ? e.overlappingNucleotides(result.x, result.y, pairMap, result.nodeR) : [];
    const reply: LayoutReply = { id, ok: true, result, pairMap, overlapping, seconds };
    self.postMessage(reply);
  } catch (err) {
    const reply: LayoutReply = { id, ok: false, error: err instanceof Error ? err.message : String(err) };
    self.postMessage(reply);
  }
};
