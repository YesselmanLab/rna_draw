import { describe, expect, it } from "vitest";
import { readFileSync } from "node:fs";
import { createEngine, type ColumnSpec } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";

// The reader is the C++ engine's (`reactivity_io.hpp`); its own test covers each rule.
const engine = createEngine(await createRnaLayout());
const parseReactivity = engine.parseReactivity;

type PythonSpec = Omit<ColumnSpec, "hasHeader"> & { has_header?: boolean };
interface Case {
  text: string;
  columns: PythonSpec;
  error?: string;
  parsed?: {
    values: [number, number | null][];
    errors: [number, number][];
    letters: [number, string][];
    resolved: PythonSpec;
    implicit_index: boolean;
    warnings: string[];
  };
  aligned?: { length: number; sequence: string | null; error?: string; values?: (number | null)[]; warnings?: string[] }[];
}

/** What the Python loader returned for each text (frozen; the generator went with the Qt editor). */
const cases: Case[] = JSON.parse(readFileSync(new URL("./format_fixtures.json", import.meta.url), "utf8")).reactivity;

const spec = ({ has_header, ...rest }: PythonSpec): ColumnSpec => ({ ...rest, ...(has_header === undefined ? {} : { hasHeader: has_header }) });
/** Python's missing value is `None`; the engine's is `NaN`. */
const orNull = (value: number) => (Number.isNaN(value) ? null : value);
const messageOf = (run: () => unknown): string | undefined => {
  try {
    run();
  } catch (error) {
    return (error as Error).message;
  }
  return undefined;
};

describe("reactivity files read as Python read them", () => {
  it("parses every text to the same table, or refuses it with the same message", () => {
    for (const { text, columns, error, parsed } of cases) {
      if (!parsed) {
        expect(messageOf(() => parseReactivity(text, spec(columns))), JSON.stringify(text)).toBe(error);
        continue;
      }
      const data = parseReactivity(text, spec(columns));
      expect(
        {
          values: [...data.values].map(([index, value]) => [index, orNull(value)]),
          errors: [...data.errors],
          letters: [...data.letters],
          resolved: data.resolved,
          implicit_index: data.implicitIndex,
          warnings: data.warnings,
        },
        JSON.stringify(text),
      ).toEqual({ ...parsed, resolved: spec(parsed.resolved) });
    }
  });

  it("fits each table to each structure the same way, or refuses with the same message", () => {
    let fitted = 0;
    for (const { text, columns, aligned } of cases) {
      if (!aligned) continue;
      for (const target of aligned) {
        const label = `${JSON.stringify(text)} on ${target.length} ${target.sequence}`;
        if (target.error !== undefined) {
          expect(messageOf(() => engine.alignReactivity(text, target, spec(columns))), label).toBe(target.error);
          continue;
        }
        const alignment = engine.alignReactivity(text, target, spec(columns));
        expect([...alignment.values].map(orNull), label).toEqual(target.values);
        expect(alignment.warnings, label).toEqual(target.warnings);
        fitted++;
      }
    }
    expect(fitted).toBeGreaterThan(1000);
  });
});

describe("parseReactivity", () => {
  it("names the file in its messages", () => {
    expect(() => parseReactivity("", {}, "run.shape")).toThrow("run.shape: no data lines to parse");
  });
  it("refuses a column that is not in the file", () => {
    expect(() => parseReactivity("1\t0.1\n2\t0.2\n", { index: 0, value: 2 })).toThrow("column 2 given for the value role, but the file has columns 0 to 1");
    expect(() => parseReactivity("1\t0.1\n", { index: -1, value: 1 })).toThrow("column -1 given for the index role");
    expect(() => parseReactivity("1\t0.1\n", { index: 0, value: 0.5 })).toThrow("column 0.5 given for the value role");
  });
  it("keeps infinity as a value and reads no number out of other text", () => {
    expect([...parseReactivity("inf\n-Infinity\n").values.values()]).toEqual([Infinity, -Infinity]);
    for (const text of ["0x10", "1e", "1 000", "Infinit", "--1"]) {
      expect(() => parseReactivity(`0.1\n${text}\n`, { hasHeader: false, delimiter: "\t" })).toThrow("cannot parse");
    }
  });
});
