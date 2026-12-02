import { svelte } from "@sveltejs/vite-plugin-svelte";
import { defineConfig } from "vitest/config";

export default defineConfig({
  plugins: [svelte()],
  base: "./",
  worker: { format: "es" },
  test: { include: ["src/**/*.test.ts"], testTimeout: 120_000 },
});
