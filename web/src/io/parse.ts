/**
 * One value per nucleotide from pasted text (whitespace, comma or semicolon
 * separated). `NA`, `nan`, `null`, `none` and `-` are a missing value, kept as `NaN`.
 *
 * @throws Error if the count is not `length`, or an entry is neither a number nor a missing value.
 */
export function parseValues(text: string, length: number): Float64Array {
  const tokens = text.split(/[\s,;]+/).filter(Boolean);
  if (tokens.length !== length) {
    throw new Error(`Expected ${length.toLocaleString()} values, one per nucleotide, but got ${tokens.length.toLocaleString()}.`);
  }
  return Float64Array.from(tokens, (token, at) => {
    if (MISSING.test(token)) return NaN;
    const value = Number(token);
    if (!Number.isFinite(value)) throw new Error(`Value ${(at + 1).toLocaleString()} ("${token}") is not a number. Write NA for a missing value.`);
    return value;
  });
}

/** How a missing value is written. */
const MISSING = /^(na|nan|null|none|-)$/i;

/** Values as the list `parseValues` reads back. */
export const writeValues = (values: Iterable<number>): string => Array.from(values, (value) => (Number.isNaN(value) ? "NA" : value)).join(" ");
