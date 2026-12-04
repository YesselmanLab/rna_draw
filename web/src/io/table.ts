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

/** How many letters every sequence in the table shares at its 5′ end and at its 3′ end (never the whole of one). */
export function sharedEnds(entries: Entry[]): { head: number; tail: number } {
  const sequences = entries.flatMap((entry) => (entry.sequence ? [entry.sequence] : []));
  if (sequences.length < 2 || sequences.length < entries.length) return { head: 0, tail: 0 };
  const [first, ...rest] = sequences;
  const shortest = Math.min(...sequences.map((sequence) => sequence.length));
  let head = 0, tail = 0;
  while (head < shortest - 1 && rest.every((sequence) => sequence[head] === first[head])) head++;
  while (tail < shortest - 1 - head && rest.every((sequence) => sequence.at(-1 - tail) === first.at(-1 - tail))) tail++;
  return { head, tail };
}

/** `entry` without its first `head` and last `tail` nucleotides; a pair that loses one side is left unpaired. */
export function trimmed(entry: Entry, head: number, tail: number): Entry {
  const end = entry.structure.length - tail;
  const symbols = [...entry.structure];
  const open: Record<string, number[]> = {};
  symbols.forEach((symbol, i) => {
    const family = "([{<".indexOf(symbol) >= 0 ? symbol : "([{<"[")]}>".indexOf(symbol)];
    if (!family) return;
    if (family === symbol) (open[family] ??= []).push(i);
    else {
      const partner = open[family]?.pop() ?? -1;
      if (partner < head || i >= end) symbols[i] = symbols[partner] = ".";
    }
  });
  return { ...entry, structure: symbols.slice(head, end).join(""), sequence: entry.sequence?.slice(head, end), values: entry.values?.slice(head, end) };
}
