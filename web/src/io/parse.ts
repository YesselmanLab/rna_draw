/**
 * One value per nucleotide from pasted text (whitespace, comma or semicolon
 * separated). Anything that is not a number (`NA`, `nan`, `-`) is a missing
 * value, kept as `NaN`.
 *
 * @throws Error if the count is not `length`.
 */
export function parseValues(text: string, length: number): Float64Array {
  const tokens = text.split(/[\s,;]+/).filter(Boolean);
  if (tokens.length !== length) {
    throw new Error(`Expected ${length.toLocaleString()} values, one per nucleotide, but got ${tokens.length.toLocaleString()}.`);
  }
  return Float64Array.from(tokens, Number);
}
