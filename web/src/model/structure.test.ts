import { beforeAll, describe, expect, it } from "vitest";
import { createEngine, type Engine } from "../engine/core";
import createRnaLayout from "../engine/wasm/rna_layout.mjs";
import { EditorModel } from "./model";
import { insertAfter, pairUp, remove, retyped, unpair, type Molecule } from "./structure";

let engine: Engine;
beforeAll(async () => {
  engine = createEngine(await createRnaLayout());
});

const molecule = (structure: string, sequence?: string): Molecule => ({ structure, sequence, pairMap: engine.pairMap(structure) });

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

  it("deletes nucleotides, unpairing their partners, but never all of them", () => {
    const { structure, sequence, map } = remove(molecule("((...))", "GGAAACC"), [0, 3]);
    expect([structure, sequence, [...map]]).toEqual(["(..).", "GAACC", [-1, 0, 1, -1, 2, 3, 4]]);
    expect(() => remove(molecule("(...)"), [0, 1, 2, 3, 4])).toThrow("nothing to draw");
  });

  it("follows a retyped structure: same length keeps every place, otherwise the shared ends stay", () => {
    expect([...retyped(molecule("((...))"), "(.....)").map]).toEqual([0, 1, 2, 3, 4, 5, 6]);
    expect([...retyped(molecule("((...))"), "((....))", "GGAAAACC").map]).toEqual([0, 1, 2, 3, 4, 6, 7]);
    expect([...retyped(molecule("((....))"), "((...))").map]).toEqual([0, 1, 2, 3, 4, -1, 5, 6]);
    expect([...retyped(molecule("(...)"), "(...)....").map]).toEqual([0, 1, 2, 3, 4]);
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
