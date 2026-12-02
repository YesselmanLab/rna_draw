// The WASM engine must reproduce the native (pybind11) results in
// `web/spike/fixtures.json` (written by `add_guaranteed_fixtures.py`), and
// must never return a silent overlap.
import { readFileSync } from "node:fs";
import { beforeAll, describe, expect, it } from "vitest";
import { createEngine, UNBOUNDED, type Engine } from "./core";
import createRnaLayout from "./wasm/rna_layout.mjs";

interface Fixture {
  ss: string;
  guaranteed: {
    x: number[];
    y: number[];
    flagged: boolean;
    engine_name: string;
    exterior_used: string;
    num_overlaps: number;
    node_r: number;
    crossing_pairs: [number, number][];
    crossing_lines: [number, number, [number, number][]][];
  };
}

const fixtures: Record<string, Fixture> = JSON.parse(
  readFileSync(new URL("../../spike/fixtures.json", import.meta.url), "utf8"),
);
// 1e-6: libm (musl vs macOS) drift accumulating over long exterior chains.
const TOLERANCE = 1e-6;
const maxAbsDiff = (got: ArrayLike<number>, want: ArrayLike<number>) => {
  let worst = got.length === want.length ? 0 : Infinity;
  for (let i = 0; i < want.length; i++) worst = Math.max(worst, Math.abs(got[i] - want[i]));
  return worst;
};

let engine: Engine;
beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
});

describe("native parity", () => {
  for (const [name, fixture] of Object.entries(fixtures)) {
    it(name, () => {
      const want = fixture.guaranteed;
      const got = engine.layout(fixture.ss, { budgets: UNBOUNDED });
      expect(maxAbsDiff(got.x, want.x)).toBeLessThan(TOLERANCE);
      expect(maxAbsDiff(got.y, want.y)).toBeLessThan(TOLERANCE);
      expect(got.engine).toBe(want.engine_name);
      expect(got.exteriorUsed).toBe(want.exterior_used);
      expect(got.flagged).toBe(want.flagged);
      expect(got.numOverlaps).toBe(want.num_overlaps);
      expect(got.nodeR).toBeCloseTo(want.node_r, 3);
      expect(got.crossingPairs).toEqual(want.crossing_pairs);
      expect(got.routedLines.map((l) => [l.i, l.j])).toEqual(want.crossing_lines.map(([i, j]) => [i, j]));
      got.routedLines.forEach((line, k) => {
        expect(maxAbsDiff(line.points, want.crossing_lines[k][2].flat())).toBeLessThan(TOLERANCE);
      });
    });
  }
});

describe("never silent", () => {
  it("a layout reported clean has no overlap witnesses", () => {
    for (const fixture of Object.values(fixtures)) {
      const got = engine.layout(fixture.ss, { exterior: "line" });
      if (got.numOverlaps > 0) expect(got.flagged).toBe(true);
      if (got.flagged || got.crossingPairs.length || got.routedLines.length) continue;
      // `trna_midsize` is unbalanced: the engine drops the stray bracket, the editor's
      // parser rejects the text before it reaches the engine.
      let pairMap: Int32Array;
      try {
        pairMap = engine.pairMap(fixture.ss);
      } catch {
        continue;
      }
      const hits = engine.overlappingNucleotides(got.x, got.y, pairMap, got.nodeR);
      expect(hits).toEqual([]);
    }
  });

  it("reports the nucleotides of a forced overlap", () => {
    const ss = "((((....))))";
    const got = engine.layout(ss);
    const x = got.x.slice();
    const y = got.y.slice();
    x[5] = x[0];
    y[5] = y[0];
    const hits = engine.overlappingNucleotides(x, y, engine.pairMap(ss), got.nodeR);
    expect(hits).toContain(0);
    expect(hits).toContain(5);
  });
});
