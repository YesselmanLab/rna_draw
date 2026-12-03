// Edits of the molecule itself: which nucleotides exist and which are paired.
// Each returns the new dot-bracket and sequence plus where every old
// nucleotide went, so the drawing's colors and marks can follow.

/** The molecule as the editor holds it; `pairMap` is the engine's reading of `structure`. */
export interface Molecule {
  structure: string;
  sequence?: string;
  /** Last nucleotide of every strand but the final one. */
  strandEnds: readonly number[];
  pairMap: Int32Array;
}

export interface Reshaped {
  structure: string;
  sequence?: string;
  strandEnds: readonly number[];
  /** New index of each old nucleotide, -1 for a deleted one. */
  map: Int32Array;
}

/** `text` (one symbol per nucleotide) with a `+` after every strand end. */
export function withStrands(text: string, strandEnds: readonly number[]): string {
  const pieces = [...strandEnds, text.length - 1].map((end, k) => text.slice(k ? strandEnds[k - 1] + 1 : 0, end + 1));
  return pieces.join("+");
}

/** A molecule as it is typed: the sequence line, if any, then the structure line. */
export function written({ structure, sequence, strandEnds }: Pick<Molecule, "structure" | "sequence" | "strandEnds">): string {
  return [sequence && withStrands(sequence, strandEnds), withStrands(structure, strandEnds)].filter(Boolean).join("\n");
}

/** The strand ends after an edit: each stays on its nucleotide, or on the last one kept before it. */
function movedEnds(strandEnds: readonly number[], map: Int32Array, length: number): number[] {
  const moved = new Set<number>();
  for (let end of strandEnds) {
    while (end >= 0 && map[end] < 0) end--;
    if (end >= 0 && map[end] < length - 1) moved.add(map[end]);
  }
  return [...moved].sort((a, b) => a - b);
}

/** Bracket families, tried in order: a new pair takes the first one it crosses no pair of. */
const FAMILIES = ["()", "[]", "{}", "<>"];
/** Fewest unpaired nucleotides a hairpin loop can close around. */
const MIN_HAIRPIN = 3;
/** The letter given to an inserted nucleotide. */
const UNKNOWN_BASE = "N";

const unchanged = (length: number) => Int32Array.from({ length }, (_, i) => i);

/** Pair nucleotides `a` and `b`; throws, saying why, when they cannot pair. */
export function pairUp({ structure, sequence, strandEnds, pairMap }: Molecule, a: number, b: number): Reshaped {
  const [i, j] = a < b ? [a, b] : [b, a];
  if (pairMap[i] >= 0 || pairMap[j] >= 0) {
    const taken = pairMap[i] >= 0 ? i : j;
    throw new Error(`Nucleotide ${taken + 1} is already paired with ${pairMap[taken] + 1}; unpair it first.`);
  }
  const sameStrand = !strandEnds.some((end) => i <= end && end < j);
  if (sameStrand && j - i <= MIN_HAIRPIN) throw new Error(`Nucleotides ${i + 1} and ${j + 1} are too close: a hairpin loop needs ${MIN_HAIRPIN} nucleotides.`);
  const crosses = (open: string) =>
    [...structure].some((symbol, k) => symbol === open && k < pairMap[k] && (k < i ? i < pairMap[k] && pairMap[k] < j : k < j && j < pairMap[k]));
  const family = FAMILIES.find(([open]) => !crosses(open));
  if (!family) throw new Error(`A pair between ${i + 1} and ${j + 1} would cross every kind of bracket already in use.`);
  const symbols = [...structure];
  [symbols[i], symbols[j]] = [...family];
  return { structure: symbols.join(""), sequence, strandEnds, map: unchanged(structure.length) };
}

/** Open every pair that has an end among `indices`. */
export function unpair({ structure, sequence, strandEnds, pairMap }: Molecule, indices: Iterable<number>): Reshaped {
  const symbols = [...structure];
  for (const i of indices) {
    if (pairMap[i] >= 0) symbols[i] = symbols[pairMap[i]] = ".";
  }
  return { structure: symbols.join(""), sequence, strandEnds, map: unchanged(structure.length) };
}

/** Add one unpaired nucleotide after `index` (-1: before the first), on the strand of the nucleotide it comes before. */
export function insertAfter({ structure, sequence, strandEnds }: Molecule, index: number): Reshaped {
  const at = index + 1;
  const splice = (text: string, piece: string) => text.slice(0, at) + piece + text.slice(at);
  const map = Int32Array.from({ length: structure.length }, (_, i) => (i < at ? i : i + 1));
  return {
    structure: splice(structure, "."),
    sequence: sequence === undefined ? undefined : splice(sequence, UNKNOWN_BASE),
    strandEnds: movedEnds(strandEnds, map, structure.length + 1),
    map,
  };
}

/** Delete `indices`; a nucleotide that was paired with a deleted one is left unpaired. Throws rather than delete everything. */
export function remove(molecule: Molecule, indices: Iterable<number>): Reshaped {
  const gone = new Set(indices);
  const { structure, sequence } = unpair(molecule, gone);
  if (gone.size >= structure.length) throw new Error("Deleting every nucleotide would leave nothing to draw.");
  const keep = (text: string) => [...text].filter((_, i) => !gone.has(i)).join("");
  let next = 0;
  const map = Int32Array.from({ length: structure.length }, (_, i) => (gone.has(i) ? -1 : next++));
  return {
    structure: keep(structure),
    sequence: sequence === undefined ? undefined : keep(sequence),
    strandEnds: movedEnds(molecule.strandEnds, map, next),
    map,
  };
}

/**
 * The molecule typed over as `structure`. At the same length every nucleotide
 * keeps its place; otherwise what the two structures share at the start and
 * at the end are the same nucleotides, and those between are new or deleted.
 * The strands are the typed ones.
 */
export function retyped({ structure: old }: Molecule, { structure, sequence, strandEnds }: Pick<Molecule, "structure" | "sequence" | "strandEnds">): Reshaped {
  const shorter = Math.min(old.length, structure.length), grown = structure.length - old.length;
  let head = 0, tail = 0;
  while (head < shorter && old[head] === structure[head]) head++;
  while (tail < shorter - head && old.at(-1 - tail) === structure.at(-1 - tail)) tail++;
  const map = grown === 0 ? unchanged(old.length) : Int32Array.from(old, (_, i) => (i < head ? i : i >= old.length - tail ? i + grown : -1));
  return { structure, sequence, strandEnds, map };
}
