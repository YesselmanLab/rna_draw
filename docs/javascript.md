# JavaScript library

`rna-draw` on npm is the editor's layout engine and renderer as a library: a structure in, an SVG
out. It runs in browsers and in Node, with no server, and suits a site that wants drawings in its own
pages, styled its own way. To show a ready-made interactive figure instead, see
[On your own web page](embed.md).

```shell
npm install rna-draw
```

```js
import { draw } from "rna-draw";

const { svg, flagged } = await draw("((((....))))", { sequence: "GGCAGAAAUGCC" });
document.querySelector("#figure").innerHTML = svg;
```

The package is one ES module with the engine (a 475 kB WebAssembly file) beside it; the engine is
loaded on the first call. Bundlers that follow `new URL(..., import.meta.url)` (Vite, webpack 5,
Rollup, esbuild) pick it up without configuration. Type declarations are included.

## `draw(structure, options)`

`structure` is dot-bracket. Pseudoknots use `[]`, `{}` and `<>`; a `+` or `&` separates strands. As
in the editor, the text may carry the sequence on a line above the structure. Returns a promise of:

| Key | Value |
|---|---|
| `svg` | A standalone SVG document, as a string. |
| `width`, `height` | Its size in pixels. |
| `flagged` | `true` when nucleotides overlap. They are drawn with a red ring; a drawing is never silently wrong. |
| `x`, `y` | Where the SVG draws each nucleotide's center, in its pixels: for adding your own marks or making nucleotides clickable. |

| Option | Purpose |
|---|---|
| `sequence` | One letter per nucleotide. |
| `color` | `base`, `paired`, `element`, `position`, `strand`, `data` or `plain`. Default: `data` with data, else `base` with a sequence, else `paired`. |
| `style` | `disks` (default), `rings`, `letters` or `trace`. |
| `data` | One value per nucleotide, for example reactivity. `null` or `NaN` marks a missing value, drawn grey. |
| `numbers` | `false` for no position numbers, or the interval between them. |
| `dark` | `true` for colors that suit a dark page. |
| `background` | A fill behind the drawing. Left out, the image is transparent. |
| `theme` | Colors of the letters, lines and labels, over the theme's: any of `ink`, `faint`, `red`, `accent`, `canvas`. The two built-in themes are exported as `THEMES`. |
| `exterior`, `diagram`, `orientation` | Layout options: `auto`, `line`, `arc` or `circle`; `standard`, `circle_plot` or `arc_plot`; `auto`, `wide` or `tall`. |
| `dockPseudoknots` | `true` draws each pseudoknot stem as a helix where it can. |
| `helixWidth` | Distance across a pair as a multiple of the default, for example `1.5`. |

```js
const drawn = await draw(structure, { sequence, data: reactivity, style: "rings", background: "#ffffff" });
if (drawn.flagged) console.warn("nucleotides overlap");
```

## `layout(structure, options)`

Lays a structure out without drawing it, for a renderer of your own. Takes the layout options above
and returns the engine's result: `x` and `y` (one per nucleotide, y pointing up), `nodeR` (the
nucleotide radius in the same units), `pairMap`, `flagged`, and the pseudoknot pairs as
`crossingPairs` and `routedLines`.

```js
import { layout } from "rna-draw";

const { x, y, nodeR, flagged } = await layout("((((....))))..((((....))))");
```
