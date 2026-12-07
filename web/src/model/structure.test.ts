import { beforeAll, describe, expect, it } from "vitest";
import { createEngine, type Engine } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { EditorModel } from "./model";
import { addPair, insertAfter, pairUp, readPiece, remove, retyped, unpair, withStrands, written, writtenPart, type Molecule } from "./structure";

let engine: Engine;
beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
});

/** A molecule from text as it is typed, `+` between strands. */
const molecule = (structure: string, sequence?: string): Molecule => {
  const input = engine.parseStructure([sequence, structure].filter(Boolean).join("\n"));
  return { ...input, pairMap: engine.pairMap(input.structure) };
};

describe("editing the structure", () => {
  it("pairs two unpaired nucleotides with round brackets when nothing is crossed", () => {
    expect(pairUp(molecule("((....))....."), 8, 12).structure).toBe("((....))(...)");
    expect(pairUp(molecule("............"), 11, 2).structure).toBe("..(........)");
    expect(pairUp(molecule("(..........)"), 2, 9).structure).toBe("(.(......).)");
  });

  it("takes the next bracket family for a pair that crosses", () => {
    expect(pairUp(molecule("((....))....."), 3, 10).structure).toBe("((.[..))..]..");
    expect(pairUp(molecule("((.[..))..]..."), 5, 12).structure).toBe("((.[.{))..].}.");
  });

  it("refuses a pair on a paired nucleotide or across too short a loop, saying why", () => {
    expect(() => pairUp(molecule("((....))...."), 0, 10)).toThrow("already paired with 8");
    expect(() => pairUp(molecule("............"), 4, 7)).toThrow("too close");
    expect(pairUp(molecule("............"), 4, 8).structure).toBe("....(...)...");
  });

  it("opens every pair that has an end in the selection", () => {
    expect(unpair(molecule("((.[..))..].."), [0, 10]).structure).toBe(".(....)......");
    expect(unpair(molecule("((....))"), [3]).structure).toBe("((....))");
  });

  it("inserts an unknown nucleotide and shifts what follows", () => {
    const { structure, sequence, map } = insertAfter(molecule("((...))", "GGAAACC"), 3);
    expect([structure, sequence, [...map]]).toEqual(["((....))", "GGAANACC", [0, 1, 2, 3, 5, 6, 7]]);
    expect(insertAfter(molecule("(...)"), -1)).toMatchObject({ structure: ".(...)", sequence: undefined });
  });

  it("inserts a typed piece: a run, a hairpin, or both lines", () => {
    expect(readPiece("gaaa")).toEqual({ structure: "....", sequence: "GAAA" });
    expect(readPiece("((...))")).toEqual({ structure: "((...))", sequence: undefined });
    expect(readPiece(" GGAAACC  ((...)) ")).toEqual({ structure: "((...))", sequence: "GGAAACC" });
    expect(() => readPiece("((...)")).toThrow(/do not pair up/);
    expect(() => readPiece("GG ((...))")).toThrow(/2 letters but 7/);
    expect(() => readPiece("")).toThrow(/letters, dot-bracket/);
    const { structure, sequence, map } = insertAfter(molecule("((...))", "GGAAACC"), 6, readPiece("((...))"));
    expect([structure, sequence, [...map]]).toEqual(["((...))((...))", "GGAAACCNNNNNNN", [0, 1, 2, 3, 4, 5, 6]]);
    expect(insertAfter(molecule("(...)", "GAAAC"), 2, readPiece("UU")).sequence).toBe("GAAUUAC");
  });

  it("stacks a new pair inside the selected one, from either end", () => {
    const { structure, sequence, map } = addPair(molecule("((...))", "GGAAACC"), 5);
    expect([structure, sequence, [...map]]).toEqual(["(((...)))", "GGNAAANCC", [0, 1, 3, 4, 5, 7, 8]]);
    expect(addPair(molecule(".[[...]]"), 1).structure).toBe(".[[[...]]]");
    expect(() => addPair(molecule("((...))"), 3)).toThrow(/not paired/);
    expect(written(addPair({ ...molecule("(((())))", "GGCCGGCC"), strandEnds: [3] }, 3))).toBe("GGCCN+NGGCC\n(((((+)))))");
  });

  it("deletes nucleotides, unpairing their partners, but never all of them", () => {
    const { structure, sequence, map } = remove(molecule("((...))", "GGAAACC"), [0, 3]);
    expect([structure, sequence, [...map]]).toEqual(["(..).", "GAACC", [-1, 0, 1, -1, 2, 3, 4]]);
    expect(() => remove(molecule("(...)"), [0, 1, 2, 3, 4])).toThrow("nothing to draw");
  });

  it("follows a retyped structure: same length keeps every place, otherwise the shared ends stay", () => {
    expect([...retyped(molecule("((...))"), molecule("(.....)")).map]).toEqual([0, 1, 2, 3, 4, 5, 6]);
    expect([...retyped(molecule("((...))"), molecule("((....))", "GGAAAACC")).map]).toEqual([0, 1, 2, 3, 4, 6, 7]);
    expect([...retyped(molecule("((....))"), molecule("((...))")).map]).toEqual([0, 1, 2, 3, 4, -1, 5, 6]);
    expect([...retyped(molecule("(...)"), molecule("(...)....")).map]).toEqual([0, 1, 2, 3, 4]);
    expect(retyped(molecule("(((())))"), molecule("((((+))))")).strandEnds).toEqual([3]);
  });

  it("keeps the strands through an edit, and writes them back with a +", () => {
    const duplex = molecule("((((+))))..", "GGCC+GGCCAA");
    expect(duplex).toMatchObject({ structure: "(((())))..", strandEnds: [3] });
    expect(written(duplex)).toBe("GGCC+GGCCAA\n((((+))))..");
    expect(withStrands("abcdef", [0, 3])).toBe("a+bcd+ef");
    expect(written(remove(duplex, [0, 3]))).toBe("GC+GGCCAA\n((+.))...");
    expect(written(insertAfter(duplex, 3))).toBe("GGCC+NGGCCAA\n((((+.))))..");
    // A strand deleted whole takes its break with it.
    expect(remove(duplex, [0, 1, 2, 3]).strandEnds).toEqual([]);
    expect(remove(molecule("..+..+.."), [2, 3]).strandEnds).toEqual([1]);
  });

  it("pairs neighbours across a strand break, where no hairpin loop is needed", () => {
    expect(() => pairUp(molecule("........"), 3, 4)).toThrow("too close");
    expect(written(pairUp(molecule("....+...."), 3, 4))).toBe("...(+)...");
  });
});

describe("copying part of a molecule", () => {
  const hairpin = () => molecule("((((....))))..", "GGACUUCGGUCCAA");

  it("writes a run with the pairs that reach outside it unpaired", () => {
    expect(writtenPart(hairpin(), new Set([2, 3, 4, 5, 6, 7, 8, 9]))).toBe("ACUUCGGU\n((....))");
    expect(writtenPart(hairpin(), new Set([0, 1, 2, 3, 4]))).toBe("GGACU\n.....");
  });

  it("puts a strand break between runs that are apart, and keeps the ones there", () => {
    expect(writtenPart(hairpin(), new Set([0, 1, 2, 3, 8, 9, 10, 11]))).toBe("GGAC+GUCC\n((((+))))");
    const duplex = { ...molecule("((((.))))", "GGCCAGGCC"), strandEnds: [4] };
    expect(writtenPart(duplex, new Set([2, 3, 4, 5, 6]))).toBe("CCA+GG\n((.+))");
  });

  it("writes everything when everything is kept, and no sequence when there is none", () => {
    expect(writtenPart(hairpin(), new Set(Array.from({ length: 14 }, (_, i) => i)))).toBe("GGACUUCGGUCCAA\n((((....))))..");
    expect(writtenPart(molecule("((((....))))"), new Set([3, 4, 5, 6, 7, 8]))).toBe("(....)");
  });
});

describe("an edited molecule on the model", () => {
  it("carries colors, highlights, pair symbols and data to where their nucleotides went, and undo brings the old molecule back", () => {
    const before = "((((....))))....";
    const model = EditorModel.fromStructure(engine, before);
    model.annotations.color([0, 5, 14], "#d55e00");
    model.annotations.highlight([4, 5, 6], "#56b4e9");
    model.annotations.setPairSymbol(model.pairMap, 1, 10, "ws_trans");
    model.reactivity = { source: "test", values: Float64Array.from({ length: 16 }, (_, i) => i) };
    const colors = [...model.annotations.colors];

    const edit = remove(molecule(before), [0, 5]);
    model.pushUndo();
    model.restructure(edit.structure, engine.layout(edit.structure), edit.map);
    expect(model.structure).toBe("(((...))).....");
    expect(model.x.length).toBe(14);
    expect([...model.annotations.colors]).toEqual([[12, "#d55e00"]]);
    expect(model.annotations.highlights).toEqual([{ indices: [3, 4], color: "#56b4e9" }]);
    expect([...model.annotations.pairSymbols]).toEqual([["0-8", "ws_trans"]]);
    expect([...model.reactivity!.values]).toEqual([1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15]);

    expect(model.undo()).toBe(true);
    expect([model.structure, model.x.length, model.reactivity!.values.length]).toEqual([before, 16, 16]);
    expect([...model.annotations.colors]).toEqual(colors);
    expect(model.redo()).toBe(true);
    expect([model.structure, model.x.length, model.reactivity!.values.length]).toEqual(["(((...))).....", 14, 14]);
  });
});
