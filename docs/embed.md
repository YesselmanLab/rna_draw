# On your own web page

The editor is a static page, so a drawing can be shown on any site without a server of your own.
There are three ways, from least to most work.

## A link

A link can carry a drawing after its `#`, a part of an address that browsers do not send to the
server. It opens in the editor.

```text
https://yesselmanlab.github.io/rna_draw/#structure=((((....))))&sequence=GGCAGAAAUGCC&name=hairpin
```

| Key | Value |
|---|---|
| `structure` | Dot-bracket structure. A `+` or `&` separates strands. |
| `sequence` | Its sequence (optional). |
| `name` | A name for the drawing (optional). |
| `theme` | `light` or `dark` (optional; the reader's system setting otherwise). |
| `view` | `figure` shows the drawing alone: no toolbar, panels or editing, only pan, zoom and an *Edit* button that opens it in the editor. |

## The `<rna-draw>` element

Load one small module and write the drawing as a tag. It can be panned and zoomed, and follows its
attributes when a script changes them.

```html
<script type="module" src="https://yesselmanlab.github.io/rna_draw/embed.js"></script>

<rna-draw structure="((((....))))" sequence="GGCAGAAAUGCC" theme="light"></rna-draw>
```

| Attribute | Value |
|---|---|
| `structure`, `sequence`, `name`, `theme` | As in a link. |
| `editor` | Present: show the whole editor instead of the figure alone. |

The element is a block 420 pixels tall; size it with CSS (`rna-draw { height: 300px }`). It draws in
a frame served from the same place as `embed.js`, so nothing is added to your page's own scripts or
styles, and a copy of the editor on your own server (the `web/dist` folder after `npm run build`)
works the same way: load `embed.js` from there.

## A picture

For a page that should not load anything, export an SVG from the editor or write one from Python
(`rd.figure(...).save("figure.svg")`, see [Python library](python.md)) and use it as an image.

## In a notebook

`rd.editor(...)` shows the editor in a Jupyter or Colab cell; see [Python library](python.md).
