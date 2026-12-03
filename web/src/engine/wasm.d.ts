// The Emscripten modules: the layout engine (`npm run wasm`) and the folding module (`npm run wasm:fold`).
declare module "*/wasm/rna_layout.mjs" {
  const createRnaLayout: (options?: object) => Promise<import("./core").RnaLayoutModule>;
  export default createRnaLayout;
}

declare module "*/rna_fold.mjs" {
  const createRnaFold: () => Promise<{
    _malloc(bytes: number): number;
    _free(pointer: number): void;
    /** Folds the sequence at `sequence` into the buffer at `structure`; returns kcal/mol. */
    _rf_fold(sequence: number, structure: number): number;
    lengthBytesUTF8(text: string): number;
    stringToUTF8(text: string, pointer: number, bytes: number): void;
    UTF8ToString(pointer: number): string;
  }>;
  export default createRnaFold;
}
