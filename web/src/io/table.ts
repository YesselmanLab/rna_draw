/** A table of structures (CSV or TSV, one per row), read into entries to page through. */

export interface Entry {
  label: string;
  structure: string;
  sequence?: string;
  /** One value per nucleotide, as written in the table. */
  values?: string[];
  /** The row's other short cells, as `column: value` joined by ` · `, to search by and to show. */
  detail?: string;
}

/** Header names each column goes by, lowercased, in order of preference. */
const COLUMNS = {
  structure: ["structure", "dot_bracket", "dotbracket", "secondary_structure", "ss"],
  sequence: ["sequence", "seq"],
  label: ["name", "id", "construct", "title"],
  values: ["data", "reactivity", "reactivities", "values", "dms", "shape"],
};

/** Split delimited text into rows of cells; a quoted cell may hold the delimiter, line breaks and doubled quotes. */
function cells(text: string, delimiter: string): string[][] {
  const rows: string[][] = [[""]];
  let quoted = false;
  for (let k = 0; k < text.length; k++) {
    const char = text[k], row = rows[rows.length - 1];
    if (quoted) {
      if (char !== '"') row[row.length - 1] += char;
      else if (text[k + 1] === '"') row[row.length - 1] += text[++k];
      else quoted = false;
    } else if (char === '"') quoted = true;
    else if (char === delimiter) row.push("");
    else if (char === "\n") rows.push([""]);
    else if (char !== "\r") row[row.length - 1] += char;
  }
  return rows.filter((row) => row.some((cell) => cell.trim()));
}

/**
 * Whether `entry` holds every word of `query` in its name, sequence (any case, T read as U), structure (a
 * stretch of dot-bracket, as written) or other cells.
 */
export function matches(entry: Entry, query: string): boolean {
  const rna = (text: string) => text.toLowerCase().replaceAll("t", "u");
  return query.split(/\s+/).filter(Boolean).every((word) => {
    const lower = word.toLowerCase();
    return entry.structure.includes(word) || entry.label.toLowerCase().includes(lower) || !!entry.detail?.toLowerCase().includes(lower) || !!entry.sequence && rna(entry.sequence).includes(rna(word));
  });
}

/** Each nucleotide's partner in a dot-bracket string, -1 where unpaired; every bracket family pairs within itself. */
export function partners(structure: string): Int32Array {
  const map = new Int32Array(structure.length).fill(-1);
  const open: number[][] = [[], [], [], []];
  for (let i = 0; i < structure.length; i++) {
    const opens = "([{<".indexOf(structure[i]), closes = ")]}>".indexOf(structure[i]);
    if (opens >= 0) open[opens].push(i);
    else if (closes >= 0 && open[closes].length) map[(map[i] = open[closes].pop()!)] = i;
  }
  return map;
}

/** The letters each sequence-motif letter stands for (IUPAC). */
const LETTERS: Record<string, string> = { A: "A", C: "C", G: "G", U: "U", R: "AG", Y: "CU", S: "CG", W: "AU", K: "GU", M: "AC", B: "CGU", D: "AGU", H: "ACU", V: "ACG", N: "ACGU" };

/** What the Filter menu narrows the scenes by; an empty field narrows nothing. */
export interface Filter {
  /** Letters to find, any case, T read as U; R, Y, N and the other IUPAC letters stand for several. `&` separates strands. */
  sequence: string;
  /** Dot-bracket found at the same nucleotides as `sequence`; its pairs must be pairs with each other. `&` separates strands. */
  structure: string;
  /** The fewest and the most nucleotides. */
  shortest: number | null;
  longest: number | null;
}
export const NO_FILTER: Filter = { sequence: "", structure: "", shortest: null, longest: null };

/**
 * The test `filter` puts a scene to, or a sentence saying why its motif cannot be read.
 *
 * A motif is one or more strands, found anywhere in the molecule without sharing a nucleotide, in any
 * order. A `(` matches a nucleotide paired downstream, a `)` one paired upstream and a `.` an unpaired
 * one, whatever bracket the molecule writes; two brackets that pair in the motif must be partners in
 * the molecule, so `(....)` is a hairpin of exactly four and `(.(&).)` a 1×1 internal loop; a bracket
 * without its partner in the motif only says which way the nucleotide pairs.
 */
export function filterTest({ sequence, structure, shortest, longest }: Filter): ((entry: Entry) => boolean) | string {
  const strands = (text: string) => text.replace(/\s/g, "").split(/[&+]/).filter(Boolean);
  const letters = strands(sequence.toUpperCase().replaceAll("T", "U")), shapes = strands(structure);
  const bad = letters.join("").replace(/[ACGURYSWKMBDHVN]/g, "")[0] ?? shapes.join("").replace(/[.()]/g, "")[0];
  if (bad) return `"${bad}" is not read: a sequence motif takes A C G U and IUPAC letters such as N R Y, a structure motif . ( and )`;
  if (letters.length && shapes.length && letters.map((strand) => strand.length).join() !== shapes.map((strand) => strand.length).join())
    return "The sequence and structure motifs differ in length: they are matched at the same nucleotides";
  const lengths = (shapes.length ? shapes : letters).map((strand) => strand.length);
  /** For each nucleotide of the whole motif: its strand, and where it sits in that strand. */
  const within = lengths.flatMap((size, k) => Array.from({ length: size }, (_, i) => [k, i] as const));
  const wanted = partners(shapes.join(""));
  return (entry) => {
    const length = entry.structure.replace(/[&+]/g, "").length;
    if (length < (shortest ?? 0) || length > (longest ?? Infinity)) return false;
    if (!lengths.length) return true;
    if (letters.length && !entry.sequence) return false;
    const bases = entry.sequence?.toUpperCase().replaceAll("T", "U") ?? "", paired = shapes.length ? partners(entry.structure) : null;
    const fits = (k: number, start: number) => {
      for (let i = 0; i < lengths[k]; i++) {
        const at = start + i, partner = paired?.[at] ?? -1;
        if (letters.length && !LETTERS[letters[k][i]].includes(bases[at])) return false;
        if (paired && shapes[k][i] !== (partner < 0 ? "." : partner > at ? "(" : ")")) return false;
      }
      return true;
    };
    const starts = lengths.map((size, k) => Array.from({ length: Math.max(0, entry.structure.length - size + 1) }, (_, start) => start).filter((start) => fits(k, start)));
    const placed: number[] = [];
    /** Where nucleotide `i` of the whole motif sits in the molecule. */
    const spot = (i: number) => placed[within[i][0]] + within[i][1];
    /** Whether strands `k` onward can be placed clear of those before, with every motif pair a pair of the molecule. */
    const place = (k: number): boolean => {
      if (k === lengths.length) return !paired || [...wanted].every((mate, i) => mate < 0 || paired[spot(i)] === spot(mate));
      return starts[k].some((start) => {
        if (placed.some((other, j) => start < other + lengths[j] && other < start + lengths[k])) return false;
        placed[k] = start;
        const found = place(k + 1);
        placed.length = k;
        return found;
      });
    };
    return place(0);
  };
}

/** The longest cell that is part of a row's `detail`, in characters. */
const DETAIL_CELL = 40;

/** A table row as read: cells by column name. */
type Row = Record<string, unknown>;

/**
 * The structures in `rows`. They need a structure column; sequence, name and
 * data columns are used when present (a data cell lists one value per
 * nucleotide: an array, or text with or without brackets), and a row without
 * a structure is skipped. Throws, naming the columns it found, when none
 * holds structures.
 */
export function tableEntries(rows: Row[]): Entry[] {
  const names = Object.keys(rows[0] ?? {});
  const column = (aliases: string[]) => aliases.map((alias) => names.find((name) => name.trim().toLowerCase() === alias)).find((name) => name !== undefined) ?? "";
  const [structure, sequence, label, values] = [column(COLUMNS.structure), column(COLUMNS.sequence), column(COLUMNS.label), column(COLUMNS.values)];
  if (!structure) throw new Error(`no "structure" column among: ${names.join(", ") || "(empty table)"}. A table needs one named ${COLUMNS.structure.join(", ")}`);
  const text = (cell: unknown) => (cell === null || cell === undefined ? "" : String(cell).trim());
  const others = names.filter((name) => ![structure, sequence, label, values].includes(name));
  return rows.flatMap((row, k) => {
    const dots = text(row[structure]);
    if (!dots) return [];
    const cell = row[values];
    const listed = Array.isArray(cell) || ArrayBuffer.isView(cell) ? Array.from(cell as ArrayLike<unknown>, String) : text(cell).split(/[\s,;[\]]+/).filter(Boolean);
    const detail = others.flatMap((name) => (typeof row[name] !== "object" && text(row[name]) && text(row[name]).length <= DETAIL_CELL ? [`${name}: ${text(row[name])}`] : []));
    return [{ label: text(row[label]) || `row ${k + 1}`, structure: dots, sequence: text(row[sequence]) || undefined, values: listed.length ? listed : undefined, detail: detail.join(" · ") || undefined }];
  });
}

/** The structures in CSV or TSV text with a header row. */
export function readTable(text: string): Entry[] {
  const firstLine = text.slice(0, text.indexOf("\n") >>> 0);
  const [header = [], ...rows] = cells(text, firstLine.includes("\t") ? "\t" : ",");
  return tableEntries(rows.map((row) => Object.fromEntries(header.map((name, at) => [name, row[at]]))));
}

/**
 * The structures in a data frame saved as JSON, in any layout pandas writes:
 * a list of rows, `{columns, data}`, column by column, or row by row.
 */
export function readFrame(parsed: unknown): Entry[] {
  if (Array.isArray(parsed)) return tableEntries(parsed);
  if (!parsed || typeof parsed !== "object") throw new Error("not a table: expected rows or columns");
  const frame = parsed as Record<string, any>;
  const names = Object.keys(frame);
  if (Array.isArray(frame.columns) && Array.isArray(frame.data)) {
    return tableEntries(frame.data.map((row: unknown[]) => Object.fromEntries(frame.columns.map((name: string, at: number) => [name, row[at]]))));
  }
  if (!names.every((name) => frame[name] && typeof frame[name] === "object")) throw new Error("not a table: expected rows or columns");
  const byColumn = names.some((name) => COLUMNS.structure.includes(name.trim().toLowerCase()));
  if (!byColumn) return tableEntries(Object.values(frame));
  return tableEntries(Object.keys(frame[names[0]]).map((id) => Object.fromEntries(names.map((name) => [name, frame[name][id]]))));
}

/** How many letters every sequence in the table shares at its 5′ end and at its 3′ end (never the whole of one), cut so that no pair loses a side and no helix is cut through. */
export function sharedEnds(entries: Entry[]): { head: number; tail: number } {
  const sequences = entries.flatMap((entry) => (entry.sequence ? [entry.sequence] : []));
  if (sequences.length < 2 || sequences.length < entries.length) return { head: 0, tail: 0 };
  const [first, ...rest] = sequences;
  const shortest = Math.min(...sequences.map((sequence) => sequence.length));
  let head = 0, tail = 0;
  while (head < shortest - 1 && rest.every((sequence) => sequence[head] === first[head])) head++;
  while (tail < shortest - 1 - head && rest.every((sequence) => sequence.at(-1 - tail) === first.at(-1 - tail))) tail++;
  // Ends are only shared flanks if the cut is clean in every molecule: no pair loses one side, and no helix is cut through.
  const paired = entries.map((entry) => partners(entry.structure));
  const clean = () => paired.every((partner) => {
    const cut = (i: number) => i < head || i >= partner.length - tail;
    return partner.every((j, i) => j < i || (cut(i) === cut(j) && !(cut(i) && partner[i + 1] === j - 1 && !cut(i + 1))));
  });
  while (head + tail > 0 && !clean()) [head, tail] = [Math.max(head - 1, 0), Math.max(tail - 1, 0)];
  return { head, tail };
}

/** `entry` without its first `head` and last `tail` nucleotides; a pair that loses one side is left unpaired. */
export function trimmed(entry: Entry, head: number, tail: number): Entry {
  const end = entry.structure.length - tail;
  const symbols = [...entry.structure];
  partners(entry.structure).forEach((partner, i) => {
    if (partner > i && (i < head || partner >= end)) symbols[i] = symbols[partner] = ".";
  });
  return { ...entry, structure: symbols.slice(head, end).join(""), sequence: entry.sequence?.slice(head, end), values: entry.values?.slice(head, end) };
}
