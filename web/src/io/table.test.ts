import { describe, expect, it } from "vitest";
import { filterTest, matches, NO_FILTER, readFrame, readTable, sharedEnds, trimmed, type Filter } from "./table";

describe("a table of structures", () => {
  it("reads name, sequence and structure by header, in any column order", () => {
    const entries = readTable('sequence,extra,name,structure\nGGGAAACCC,1,"hairpin, small",(((...)))\n,2,,((....))\nAAAA,3,skipped,\n');
    expect(entries).toEqual([
      { label: "hairpin, small", structure: "(((...)))", sequence: "GGGAAACCC", values: undefined, detail: "extra: 1" },
      { label: "row 2", structure: "((....))", sequence: undefined, values: undefined, detail: "extra: 2" },
    ]);
  });

  it("reads tab-separated text and other header spellings", () => {
    expect(readTable("ID\tSeq\tSS\r\nx1\tGAAAC\t(...)\r\n")).toEqual([{ label: "x1", structure: "(...)", sequence: "GAAAC", values: undefined, detail: undefined }]);
  });

  it("reads a data column as one value per nucleotide, bracketed or not, and trims it with the row", () => {
    const [bracketed, spaced] = readTable('name,structure,data\na,(...),"[0.1, 0.2, nan, 0.4, 0.5]"\nb,(...),1 2 3 4 5\n');
    expect(bracketed.values).toEqual(["0.1", "0.2", "nan", "0.4", "0.5"]);
    expect(trimmed(spaced, 1, 1)).toMatchObject({ structure: "...", values: ["2", "3", "4"] });
  });

  it("finds the ends every sequence shares and trims them, unpairing what loses its partner", () => {
    const entries = [
      { label: "a", sequence: "GGAACCCAAAGGGAAUU", structure: "((..(((...)))..))" },
      { label: "b", sequence: "GGAAGGCAAAGCCAAUU", structure: "((..(((...)))..))" },
    ];
    expect(sharedEnds(entries)).toEqual({ head: 4, tail: 4 });
    expect(trimmed(entries[0], 4, 4)).toMatchObject({ label: "a", sequence: "CCCAAAGGG", structure: "(((...)))", values: undefined });
    expect(trimmed(entries[0], 1, 4).structure).toBe("...(((...)))");
    // Hairpins of growing length start and end alike, but only the unpaired flanks stand apart from the rest.
    const hairpins = [{ label: "4", sequence: "AAGGGGAAAACCCCAA", structure: "..((((....)))).." }, { label: "5", sequence: "AAGGGGGAAAACCCCCAA", structure: "..(((((....))))).." }];
    expect(sharedEnds(hairpins)).toEqual({ head: 2, tail: 2 });
    expect(sharedEnds([entries[0], entries[0]])).toEqual({ head: 0, tail: 0 }); // all alike: nothing is a flank
    expect(sharedEnds([entries[0], { label: "c", structure: "(...)" }])).toEqual({ head: 0, tail: 0 });
  });

  it("searches by name, sequence, structure and other cells, every word at once", () => {
    const entry = { label: "Hairpin 7", sequence: "GGCGAAAGCC", structure: "(((....)))", detail: "source: lab" };
    for (const query of ["", "hairpin", "gaaa", "CGAAAG", "gcgaaagc ((....))", "(....) lab"]) expect(matches(entry, query), query).toBe(true);
    expect(matches({ ...entry, sequence: "GGCGTTAGCC" }, "guua")).toBe(true);
    for (const query of ["((((", "uuuu", "hairpin ((((", "[["]) expect(matches(entry, query), query).toBe(false);
  });

  it("filters by a sequence and structure motif and by length", () => {
    const hairpin = { label: "h", sequence: "GGCGAAAGCC", structure: "(((....)))" };
    const loop = { label: "i", sequence: "GGAGCGAAAGCACC", structure: "((.((....)).))" };
    const knot = { label: "k", sequence: "GGAACCAAGGUUCC", structure: "((..[[..))..]]" };
    const passes = (entry: typeof hairpin, fields: Partial<Filter>) => (filterTest({ ...NO_FILTER, ...fields }) as (entry: typeof hairpin) => boolean)(entry);
    expect(passes(hairpin, {})).toBe(true);
    // Letters and brackets are found at the same nucleotides; IUPAC letters stand for several, T reads as U.
    for (const fields of [{ sequence: "gnra" }, { sequence: "CGNRAG", structure: "(....)" }, { structure: "((....))" }, { sequence: "ggcg & agcc" }, { sequence: "GTTAGC" }])
      expect(passes({ ...hairpin, sequence: "sequence" in fields && fields.sequence === "GTTAGC" ? "GGCGTTAGCC" : hairpin.sequence }, fields), JSON.stringify(fields)).toBe(true);
    for (const fields of [{ sequence: "UUCG" }, { sequence: "GGCG", structure: "...." }, { structure: "(...)" }, { structure: "(.....)" }, { sequence: "GAAA&GAAA" }])
      expect(passes(hairpin, fields), JSON.stringify(fields)).toBe(false);
    // Brackets that pair in the motif must be partners in the molecule: a 1×1 internal loop.
    expect(passes(loop, { structure: "(.(&).)" })).toBe(true);
    expect(passes(loop, { sequence: "GAG&CAC", structure: "(.(&).)" })).toBe(true);
    expect(passes(loop, { sequence: "GAG&CAG", structure: "(.(&).)" })).toBe(false);
    expect(passes(loop, { structure: "(.(&)..)" })).toBe(false);
    expect(passes(loop, { sequence: "CAC&GAG" })).toBe(true); // strands without pairs: in either order
    expect(passes(hairpin, { structure: "(.(&).)" })).toBe(false);
    // Any bracket family counts as a pair; a scene without a sequence never passes a sequence motif.
    expect(passes(knot, { structure: "((..(" })).toBe(true);
    expect(passes({ ...hairpin, sequence: undefined as unknown as string }, { sequence: "GAAA" })).toBe(false);
    expect([passes(hairpin, { shortest: 10, longest: 10 }), passes(hairpin, { shortest: 11 }), passes(hairpin, { longest: 9 })]).toEqual([true, false, false]);
    for (const fields of [{ sequence: "GAXA" }, { structure: "(..]" }, { sequence: "GAAA", structure: "(...)" }]) expect(typeof filterTest({ ...NO_FILTER, ...fields })).toBe("string");
  });

  it("reads a JSON data frame in every layout pandas writes", () => {
    const want = [
      { label: "a", structure: "(...)", sequence: "GAAAC", values: ["0.1", "0.2", "null", "0.4", "0.5"], detail: undefined },
      { label: "b", structure: ".....", sequence: "AAAAA", values: ["1", "2", "3", "4", "5"], detail: undefined },
    ];
    const rows = [
      { name: "a", sequence: "GAAAC", structure: "(...)", data: [0.1, 0.2, null, 0.4, 0.5] },
      { name: "b", sequence: "AAAAA", structure: ".....", data: [1, 2, 3, 4, 5] },
    ];
    const names = Object.keys(rows[0]) as (keyof (typeof rows)[0])[];
    expect(readFrame(rows)).toEqual(want);
    expect(readFrame({ 0: rows[0], 1: rows[1] })).toEqual(want);
    expect(readFrame({ columns: names, index: [0, 1], data: rows.map((row) => names.map((name) => row[name])) })).toEqual(want);
    expect(readFrame(Object.fromEntries(names.map((name) => [name, { 0: rows[0][name], 1: rows[1][name] }])))).toEqual(want);
    expect(readFrame(Object.fromEntries(names.map((name) => [name, rows.map((row) => row[name])])))).toEqual(want);
    expect(() => readFrame({ a: 1 })).toThrow("not a table");
  });

  it("says which headers it found when none holds structures", () => {
    expect(() => readTable("name,seq\na,GGG\n")).toThrow('no "structure" column among: name, seq');
  });
});
