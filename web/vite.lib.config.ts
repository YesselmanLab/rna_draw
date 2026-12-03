// Builds the npm package `rna-draw` (src/lib.ts) into npm/dist: the library as one ES module, with the
// engine (rna_layout.mjs and its .wasm) left as files beside it so that Node, browsers and bundlers all find it.
import { copyFileSync } from "node:fs";
import { defineConfig } from "vite";

const ENGINE = ["rna_layout.mjs", "rna_layout.wasm"];

export default defineConfig({
  publicDir: false,
  build: {
    outDir: "npm/dist",
    lib: { entry: "src/lib.ts", formats: ["es"], fileName: "rna-draw" },
  },
  plugins: [
    {
      name: "engine-beside-the-library",
      enforce: "pre",
      resolveId: (source) => (source.endsWith(`/${ENGINE[0]}`) ? { id: `./${ENGINE[0]}`, external: true } : null),
      closeBundle: () => {
        ENGINE.forEach((file) => copyFileSync(`src/engine/wasm/${file}`, `npm/dist/${file}`));
        copyFileSync("../LICENSE", "npm/LICENSE"); // npm packs the licence beside package.json
      },
    },
  ],
});
