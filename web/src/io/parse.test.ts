import { describe, expect, it } from "vitest";
import { readFileSync } from "node:fs";
import { createEngine } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { parseValues, writeValues } from "./parse";

// The readers are the C++ engine's (`structure_io.hpp`); its own test covers each rule.
const engine = createEngine(await createRnaLayout());
const parseCt = (text: string) => engine.parseStructure(text, "a.ct");
const parseBpseq = (text: string) => engine.parseStructure(text, "a.bpseq");
const parseStructureFile = (text: string, filename: string) => engine.parseStructure(text, filename);
const parseStructureText = (text: string) => engine.parseStructure(text);
const pairMapFromStructure = (structure: string) => engine.pairMap(structure);

/** What the Python readers returned (frozen; the generator went with the Qt editor): `read` is `[structure, sequence, name]`. */
const python: {
  ct: { text: string; read: [string, string, string | null] }[];
  bpseq: { text: string; read: [string, string, string | null] }[];
  pairs: { n: number; pairs: [number, number][]; structure: string }[];
} = JSON.parse(readFileSync(new URL("./format_fixtures.json", import.meta.url), "utf8"));

describe("table formats read as Python read them", () => {
  // The port also uppercases the letters and writes T as U, as `parseStructureText` does.
  const expected = ([structure, sequence, name]: [string, string, string | null]) => ({
    structure,
    sequence: sequence.toUpperCase().replace(/T/g, "U"),
    ...(name ? { name } : {}),
    strandEnds: [],
  });
  it("connectivity tables", () => {
    for (const { text, read } of python.ct) expect(parseCt(text)).toEqual(expected(read));
  });
  it(".bpseq", () => {
    for (const { text, read } of python.bpseq) expect(parseBpseq(text)).toEqual(expected(read));
  });
  it("writes pseudoknots in further bracket families", () => {
    expect(python.ct.concat(python.bpseq).some(({ read }) => read[0].includes("["))).toBe(true);
  });
  it("picks the reader by extension, and by content when the extension is wrong", () => {
    const [ct, bpseq] = [python.ct[0].text, python.bpseq[0].text];
    expect(parseStructureFile(ct, "a.CT")).toEqual(parseCt(ct));
    expect(parseStructureFile(bpseq, "a.bpseq")).toEqual(parseBpseq(bpseq));
    expect(parseStructureFile(ct, "a.txt")).toEqual(parseCt(ct));
    expect(parseStructureFile(bpseq, "a.dbn")).toEqual(parseBpseq(bpseq));
    expect(parseStructureFile(">x\nGGAACC\n((..))", "a.fasta").structure).toBe("((..))");
    expect(() => parseStructureFile("nothing here", "a.txt")).toThrow("Cannot read line");
    expect(() => parseCt("no header")).toThrow("no length");
    expect(() => parseBpseq("# empty")).toThrow("no rows");
  });
});

describe("pairMapFromStructure", () => {
  it("pairs nested brackets", () => {
    expect([...pairMapFromStructure("((..))")]).toEqual([5, 4, -1, -1, 1, 0]);
  });
  it("pairs each bracket family within itself", () => {
    expect([...pairMapFromStructure("([)]")]).toEqual([2, 3, 0, 1]);
    expect([...pairMapFromStructure("(A)a")]).toEqual([2, 3, 0, 1]);
  });
  it("names the position of an unmatched bracket", () => {
    expect(() => pairMapFromStructure("(()")).toThrow("position 1");
    expect(() => pairMapFromStructure("())")).toThrow("position 3");
    expect(() => pairMapFromStructure("(*)")).toThrow("position 2");
  });
});

describe("parseStructureText", () => {
  it("reads name, sequence and structure", () => {
    expect(parseStructureText(">demo\nGGGAAATCC\n(((...)))\n")).toEqual({
      name: "demo",
      sequence: "GGGAAAUCC",
      structure: "(((...)))",
      strandEnds: [],
    });
  });
  it("reads a bare structure and drops an RNAfold energy", () => {
    expect(parseStructureText("(((...))) (-1.20)")).toEqual({ structure: "(((...)))", strandEnds: [] });
  });
  it("joins wrapped lines", () => {
    expect(parseStructureText("GGG\nAAACCC\n(((..\n.)))").structure).toBe("(((...)))");
  });
  it("splits strands at a + or &", () => {
    expect(parseStructureText("GGCC&GGCC\n((((+))))")).toEqual({ sequence: "GGCCGGCC", structure: "(((())))", strandEnds: [3] });
    expect(() => parseStructureText("((((+))))+")).toThrow("nucleotides on both sides");
  });
  it("rejects a length mismatch and missing structure", () => {
    expect(() => parseStructureText("GGGAAA\n(((...)))")).toThrow("6 letters");
    expect(() => parseStructureText("GGGAAACCC")).toThrow("No dot-bracket");
  });
});

describe("parseValues", () => {
  it("reads numbers with any separator and keeps missing values as NaN", () => {
    expect([...parseValues("0.1, 2\nNA;-\t3e-1", 5)]).toEqual([0.1, 2, NaN, NaN, 0.3]);
  });
  it("rejects a count that is not one per nucleotide", () => {
    expect(() => parseValues("1 2 3", 4)).toThrow("Expected 4 values");
    expect(() => parseValues("0 1 oops 3", 4)).toThrow('Value 3 ("oops") is not a number');
    expect(writeValues(parseValues("0 NA 0.25", 3))).toBe("0 NA 0.25");
  });
});
