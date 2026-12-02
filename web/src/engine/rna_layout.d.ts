// The Emscripten module built from `src/layout_core/bindings_wasm.cpp` (`npm run wasm`).
declare module "*/wasm/rna_layout.mjs" {
  const createRnaLayout: (options?: object) => Promise<import("./core").RnaLayoutModule>;
  export default createRnaLayout;
}
