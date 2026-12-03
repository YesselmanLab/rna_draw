# rna-draw

Draw nucleic acid secondary structures as SVG, in a browser or in Node. The layout engine is C++
compiled to WebAssembly, the same one behind the [rna_draw editor](https://yesselmanlab.github.io/rna_draw/)
and Python library. Every drawing is checked for overlapping nucleotides and is either clean or
`flagged`.

```shell
npm install rna-draw
```

```js
import { draw } from "rna-draw";

const { svg, flagged } = await draw("((((....))))", { sequence: "GGCAGAAAUGCC" });
document.querySelector("#figure").innerHTML = svg;
```

MIT licence. Options (coloring, styles, per-nucleotide data, themes, several strands, pseudoknots) and the rest of
the API are in the [documentation](https://yesselmanlab.github.io/rna_draw/docs/javascript/).
