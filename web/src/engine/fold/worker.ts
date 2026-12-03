/// <reference lib="webworker" />
// Folding runs here: ViennaRNA's minimum free energy fold takes seconds on a long sequence.
import createRnaFold from "./rna_fold.mjs";

export interface FoldRequest {
  id: number;
  /** One strand of A, C, G, U or T. */
  sequence: string;
}
export type FoldReply = { id: number; sequence: string } & ({ structure: string; energy: number } | { error: string });

const module = createRnaFold();

self.onmessage = async ({ data: { id, sequence } }: MessageEvent<FoldRequest>) => {
  let reply: FoldReply;
  try {
    const m = await module;
    const bytes = m.lengthBytesUTF8(sequence) + 1, letters = m._malloc(bytes), brackets = m._malloc(bytes);
    m.stringToUTF8(sequence, letters, bytes);
    const energy = m._rf_fold(letters, brackets);
    reply = { id, sequence, structure: m.UTF8ToString(brackets), energy };
    m._free(letters);
    m._free(brackets);
  } catch (err) {
    reply = { id, sequence, error: err instanceof Error ? err.message : String(err) };
  }
  self.postMessage(reply);
};
