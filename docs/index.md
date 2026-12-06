---
hide:
  - navigation
---

<div class="rd-hero" markdown>

# Draw, edit and compare RNA secondary structures

One C++ layout engine is behind an interactive editor, a Python library for notebooks and a command
line, so all of them draw the same picture.

[Open the editor](https://rnadraw.app/){ .md-button .md-button--primary }
[See examples](examples.md){ .md-button }

</div>

![The rna_draw editor showing tRNA-Phe colored by base](images/editor.png){ .themed }

## Which way to use it

![rna_draw in a browser, as a desktop app, on a phone, in Python, on the command line, in JavaScript and on a web page](images/everywhere.png){ .themed }

| You want to | Use | Needs |
|---|---|---|
| Draw or edit a structure now | [The editor](https://rnadraw.app/) in a browser | Nothing installed |
| See what a sequence folds into | **MFE** in [the editor](editor.md) | Nothing installed |
| Make figures in a script or notebook | [`rd.figure` and `rd.grid`](python.md) | `pip install` |
| Look through hundreds of designs | A CSV or Parquet [table in the editor](editor.md) | Nothing installed |
| Draw structures from your own JavaScript | The [`rna-draw` npm package](javascript.md) | `npm install` |
| Show a structure on your web page | The [`<rna-draw>` element or a link](embed.md) | One `<script>` line |
| Work offline, or on files on your disk | The desktop app ([installers](https://github.com/YesselmanLab/rna_draw/releases/latest)), or the editor run locally ([Run it](editor.md)) | An installer, or Node.js |
| Have a coding agent set it up or change it | [AGENTS.md](https://github.com/YesselmanLab/rna_draw/blob/main/AGENTS.md) in the repository | The agent |

## Quick start

=== "Browser"

    Nothing to install. Open [the editor](https://rnadraw.app/) and paste a sequence and a structure:

    ```text
    GGGACUUCGGUCCC
    (((((....)))))
    ```

=== "Python"

    ```shell
    python -m pip install rna_draw
    ```

    ```python
    import rna_draw as rd

    rd.figure("(((((....)))))", "GGGACUUCGGUCCC")
    ```

    A notebook cell that ends in a figure shows it.

=== "Command line"

    ```shell
    python -m pip install rna_draw
    rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -out hairpin
    ```

    This writes `hairpin.png`.

=== "JavaScript"

    ```shell
    npm install rna-draw
    ```

    ```js
    import { draw } from "rna-draw";

    const { svg } = await draw("(((((....)))))", { sequence: "GGGACUUCGGUCCC" });
    ```

=== "Web page"

    ```html
    <script type="module" src="https://rnadraw.app/embed.js"></script>

    <rna-draw structure="(((((....)))))" sequence="GGGACUUCGGUCCC"></rna-draw>
    ```

## What do you want to do?

<div class="grid cards" markdown>

-   **[Color by DMS or SHAPE data](examples.md#reactivity-and-other-data)**

    From a file or a list of values.

-   **[Draw every row of a table](examples.md#many-structures)**

    CSV, TSV, JSON or Parquet, on several cores.

-   **[Draw a pseudoknot or a complex](examples.md#strands-and-pseudoknots)**

    Crossing pairs with `[ ]`, strands with `+`.

-   **[Make an arc or circle plot](examples.md#layout)**

    Other diagrams of the same structure.

-   **[Change the style](examples.md#style)**

    Rings, letters, a trace, a dark slide.

-   **[Look up an option or a file format](reference.md)**

    Every one, each with an example.

</div>

Use the search box at the top to find an option, a format or an error message.

## Why rna_draw

- **Independent overlap validation.** Each layout is evaluated by an independent overlap checker,
  and any detected overlaps are explicitly flagged. This validation applies across structures ranging
  from 13-nucleotide hairpins to 4,000-nucleotide rRNAs, including structures containing pseudoknots.
- **Consistent rendering across interfaces.** A shared C++17 layout engine is compiled natively for
  Python and to WebAssembly for the browser-based editor, ensuring consistent layouts across the
  editor, library, and command-line interface.
- **Computational efficiency.** Typical structures are laid out in milliseconds. The editor operates
  entirely within the browser, without requiring a server.
- **Data-driven visualization.** Nucleotides can be colored by base identity, pairing status,
  structural element, sequence position, strand, or per-nucleotide measurements, including DMS and
  SHAPE reactivities.
- **Notebook integration.** Individual figures, grids of multiple structures, and an embedded
  interactive editor are each accessible through a single function call.

## How the layout works

Structures pass through up to four engines, most compact first, and the first result that passes the
overlap checker is used:

1. an RNApuzzler-style layout with loop-inflation repair,
2. a constructive layout that is free of overlaps by construction,
3. a pseudoknot layout that draws crossing pairs over a nested drawing (a stack of them as one mark:
   a line beside each run of residues and one dashed line joining the two),
4. a circle, which always succeeds and is always flagged.

[docs/layout_algorithm.md](layout_algorithm.md) describes each stage and the measurements behind
it.

## Citing and licence

[Citing and references](citing.md) says how to cite rna_draw and lists the published methods it
builds on. rna_draw is released under the MIT licence;
[release notes](https://github.com/YesselmanLab/rna_draw/blob/main/CHANGELOG.md) list what each version changed.

## Links

| | |
|---|---|
| Editor | <https://rnadraw.app/> |
| Source code and issues | <https://github.com/YesselmanLab/rna_draw> |
| Python package | <https://pypi.org/project/rna_draw/> |
| JavaScript package | <https://www.npmjs.com/package/rna-draw> |
| Desktop installers | <https://github.com/YesselmanLab/rna_draw/releases/latest> |
| Yesselman Lab | <https://yesselmanlab.com/> |
