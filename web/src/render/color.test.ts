import { describe, expect, it } from "vitest";
import { createEngine } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { COLOR_MODES, colorize, elements, ramp, withFills } from "./color";

const { pairMap: pairMapFromStructure } = createEngine(await createRnaLayout());

describe("elements", () => {
  it("names each nucleotide's structure element", () => {
    //            exterior . helix ( hairpin ... internal . multiloop
    const kinds = elements(pairMapFromStructure(".((.(...).((..))(...).))."));
    // 0 helix, 1 hairpin, 2 internal loop / bulge, 3 multiloop, 4 exterior
    expect([...kinds].join("")).toBe("4003011103001100011103004");
  });
  it("calls a loop with one branch internal", () => {
    expect([...elements(pairMapFromStructure("(.(...)..)"))].join("")).toBe("0201110220");
  });
});

describe("colorize", () => {
  const pairMap = pairMapFromStructure("((...))..");
  it("gives every nucleotide a palette slot with an ink, in every mode and theme", () => {
    for (const mode of COLOR_MODES) {
      for (const dark of [true, false]) {
        const coloring = colorize(mode, { pairMap, sequence: "GGAAACCNX" }, dark);
        expect(coloring.index.length).toBe(9);
        expect(Math.max(...coloring.index)).toBeLessThan(coloring.palette.length);
        expect(coloring.inks.length).toBe(coloring.palette.length);
      }
    }
  });
  it("colors by base, falling back to paired without a sequence", () => {
    expect([...colorize("base", { pairMap, sequence: "GGAAACCUT" }, true).index]).toEqual([2, 2, 0, 0, 0, 3, 3, 1, 1]);
    expect([...colorize("base", { pairMap }, true).index]).toEqual([0, 0, 1, 1, 1, 0, 0, 1, 1]);
  });
  it("colors each strand, reusing the hues past the fourth", () => {
    const pairMap = new Int32Array(6).fill(-1);
    const two = colorize("strand", { pairMap, strandEnds: [2] }, false);
    expect([...two.index]).toEqual([0, 0, 0, 1, 1, 1]);
    expect(two.legend).toMatchObject({ kind: "swatches", items: [{ label: "Strand 1" }, { label: "Strand 2" }] });
    expect([...colorize("strand", { pairMap, strandEnds: [0, 1, 2, 3] }, false).index]).toEqual([0, 1, 2, 3, 0, 0]);
    expect(colorize("strand", { pairMap }, true).legend).toMatchObject({ items: [{ label: "Strand 1" }] });
  });
  it("puts data on a ramp and missing values in their own slot", () => {
    const values = Float64Array.from([0, 1, 2, NaN, 4, 4, 4, 4, 2]);
    const coloring = colorize("data", { pairMap, values }, false);
    expect(coloring.index[0]).toBe(0);
    expect(coloring.index[4]).toBe(31);
    expect(coloring.index[3]).toBe(32);
    expect(coloring.legend).toMatchObject({ kind: "ramp", low: "0", high: "4", missing: coloring.palette[32] });
  });
});

describe("palettes", () => {
  // The canvas colors of the two themes (`--canvas` in App.svelte).
  const CANVAS = { dark: "#0b0e0d", light: "#fbfcfc" };
  const luminance = (hex: string) => {
    const [r, g, b] = [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16) / 255).map((c) => (c <= 0.03928 ? c / 12.92 : ((c + 0.055) / 1.055) ** 2.4));
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
  };
  const contrast = (a: string, b: string) => {
    const [hi, lo] = [luminance(a), luminance(b)].sort((x, y) => y - x);
    return (hi + 0.05) / (lo + 0.05);
  };
  const pairMap = pairMapFromStructure(".((.(...).((..))(...).)).");
  const input = { pairMap, sequence: "ACGUNACGUACGUACGUACGUACGU", values: Float64Array.from(pairMap, (_, i) => (i === 2 ? NaN : i)) };

  it("stay visible on the canvas in both themes, with no outline to help", () => {
    for (const mode of COLOR_MODES) {
      for (const dark of [true, false]) {
        const { palette, legend } = colorize(mode, input, dark);
        // Categories must be easy to see; a ramp's faint end only has to be findable.
        const floor = legend.kind === "swatches" ? 2 : 1.5;
        for (const color of palette) {
          expect(contrast(color, CANVAS[dark ? "dark" : "light"]), `${mode} ${color} on ${dark ? "dark" : "light"}`).toBeGreaterThan(floor);
        }
      }
    }
  });
  it("give letters on a disk a readable ink", () => {
    for (const mode of COLOR_MODES) {
      for (const dark of [true, false]) {
        const { palette, inks } = colorize(mode, input, dark);
        palette.forEach((color, k) => expect(contrast(color, inks[k]), `${mode} ${color}`).toBeGreaterThan(3));
      }
    }
  });
  it("keep categories apart from each other", () => {
    for (const mode of ["base", "paired", "element"] as const) {
      for (const dark of [true, false]) {
        const { palette } = colorize(mode, input, dark);
        const rgb = (hex: string) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));
        for (let a = 0; a < palette.length; a++) {
          for (let b = a + 1; b < palette.length; b++) {
            const distance = Math.hypot(...rgb(palette[a]).map((channel, k) => channel - rgb(palette[b])[k]));
            expect(distance, `${mode} ${palette[a]} vs ${palette[b]}`).toBeGreaterThan(60);
          }
        }
      }
    }
  });
  it("run ramps monotonically from the low end to the high end", () => {
    for (const mode of ["position", "data"] as const) {
      for (const dark of [true, false]) {
        const { index } = colorize(mode, { pairMap, values: Float64Array.from(pairMap, (_, i) => i * i) }, dark);
        for (let i = 1; i < index.length; i++) expect(index[i]).toBeGreaterThanOrEqual(index[i - 1]);
        expect(index[0]).toBe(0);
        expect(index[index.length - 1]).toBe(31);
      }
    }
  });
});

describe("withFills", () => {
  const base = colorize("paired", { pairMap: pairMapFromStructure("((...))") }, true);

  it("returns the coloring untouched when there are no fills", () => {
    expect(withFills(base, new Map())).toBe(base);
  });

  it("gives filled nucleotides their color with readable ink, sharing a slot per color", () => {
    const filled = withFills(base, new Map([[0, "#f0e442"], [3, "#0b0b40"], [6, "#f0e442"], [99, "#ffffff"]]));
    expect(filled.palette.length).toBe(base.palette.length + 2);
    expect(filled.palette[filled.index[0]]).toBe("#f0e442");
    expect(filled.index[6]).toBe(filled.index[0]);
    expect(filled.palette[filled.index[3]]).toBe("#0b0b40");
    expect(filled.inks[filled.index[0]]).toBe("#0f1413");
    expect(filled.inks[filled.index[3]]).toBe("#ffffff");
    for (const i of [1, 2, 4, 5]) expect(filled.palette[filled.index[i]]).toBe(base.palette[base.index[i]]);
    expect([...base.index]).toEqual([0, 0, 1, 1, 1, 0, 0]); // the mode's coloring is not changed
    expect(filled.legend).toBe(base.legend);
  });
});

describe("ramp", () => {
  it("starts and ends on its stops", () => {
    expect(ramp(["#000000", "#ffffff"], 3)).toEqual(["#000000", "#808080", "#ffffff"]);
  });
});
