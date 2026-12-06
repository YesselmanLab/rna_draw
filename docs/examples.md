---
hide:
  - navigation
---

# Examples

Each example is a figure and the lines that make it. The figures on this page are drawn by running
the Python shown, so what you copy is what made the picture. For every option see
[Commands and file formats](reference.md).

The examples share this setup: tRNA-Phe, and stand-in reactivity values that are high on unpaired A
and C, with one value missing.

```python
import rna_draw as rd

sequence = "GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA"
structure = "(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."
reactivity = [0.9 if mark == "." and base in "AC" else 0.05 for base, mark in zip(sequence, structure)]
reactivity[16] = None
```

On the command line the same two strings are `$SEQUENCE` and `$STRUCTURE`:

```shell
SEQUENCE=GCGGAUUUAGCUCAGUUGGGAGAGCGCCAGACUGAAGAUCUGGAGGUCCUGUGUUCGAUCCACAGAAUUCGCACCA
STRUCTURE="(((((((..((((........)))).(((((.......))))).....(((((.......))))))))))))...."
```

The command line writes PNG files with the original renderer; `rd.figure` writes SVG and has more
styles, so some examples are Python only.

## Color

<div class="grid cards" markdown>

-   ![tRNA-Phe colored by base](images/examples/by-base.svg){ .themed }

    **Color by base**

    The default with a sequence: A, C, G and U each get a color.

    === "Python"

        ```python
        rd.figure(structure, sequence)
        ```

    === "Command line"

        ```shell
        rna_draw -ss "$STRUCTURE" -seq $SEQUENCE -out trna
        ```

-   ![tRNA-Phe colored by pairing](images/examples/by-pairing.svg){ .themed }

    **Color by pairing**

    Paired and unpaired nucleotides in two colors.

    === "Python"

        ```python
        rd.figure(structure, sequence, color="paired")
        ```

    === "Command line"

        ```shell
        rna_draw -ss "$STRUCTURE" -seq $SEQUENCE -render_type paired -out trna
        ```

-   ![tRNA-Phe colored by structural element](images/examples/by-element.svg){ .themed }

    **Color by structural element**

    Helices, hairpins, junctions and single strands each get a color.

    ```python
    rd.figure(structure, sequence, color="element")
    ```

-   ![tRNA-Phe colored from the 5′ end to the 3′ end](images/examples/by-position.svg){ .themed }

    **Color by position**

    A gradient from the 5′ end to the 3′ end.

    ```python
    rd.figure(structure, sequence, color="position")
    ```

</div>

On the command line, `-color_str` colors ranges of positions, counted from 1:

```shell
rna_draw -ss "(((((....)))))" -seq GGGACUUCGGUCCC -color_str "1-5:r;6-9:b;10-14:r" -out hairpin
```

## Reactivity and other data

<div class="grid cards" markdown>

-   ![tRNA-Phe colored by reactivity](images/examples/by-data.svg){ .themed }

    **Color by DMS or SHAPE reactivity**

    One value per nucleotide. A missing value is drawn grey, never as zero.

    === "Python"

        ```python
        rd.figure(structure, sequence, data=reactivity)
        ```

    === "Command line"

        ```shell
        rna_draw -ss "$STRUCTURE" -seq $SEQUENCE \
          -data_file trna.shape -data_vmin 0 -data_vmax 1 -out trna
        ```

-   ![tRNA-Phe drawn as rings colored by reactivity](images/examples/data-rings.svg){ .themed }

    **Rings, so the letters stay readable**

    The color goes on the ring and the letter stays dark.

    ```python
    rd.figure(structure, sequence, data=reactivity, style="rings")
    ```

</div>

For DMS, where only A and C report, add `-data_ignore_restype GU` on the command line. The
[reactivity files](reference.md#reactivity-files) section lists the formats `-data_file` reads.

## Style

<div class="grid cards" markdown>

-   ![tRNA-Phe drawn as letters without disks](images/examples/letters.svg){ .themed }

    **Letters only**

    ```python
    rd.figure(structure, sequence, style="letters")
    ```

-   ![tRNA-Phe drawn as a backbone trace](images/examples/trace.svg){ .themed }

    **A trace for large RNAs**

    No letters: the fold alone, here colored 5′ to 3′.

    ```python
    rd.figure(structure, sequence, style="trace", color="position")
    ```

-   ![tRNA-Phe without position numbers](images/examples/no-numbers.svg){ .themed }

    **No position numbers**

    `numbers=5` would label every fifth nucleotide instead.

    ```python
    rd.figure(structure, sequence, numbers=False)
    ```

-   ![tRNA-Phe on a dark background](images/examples/dark.svg){ .themed }

    **For a dark slide**

    ```python
    rd.figure(structure, sequence, dark=True, background="#10201d")
    ```

</div>

## Layout

<div class="grid cards" markdown>

-   ![tRNA-Phe as an arc plot](images/examples/arc-plot.svg){ .themed }

    **Arc plot**

    The sequence on a line, each pair an arc.

    === "Python"

        ```python
        rd.figure(structure, sequence, diagram="arc_plot", color="element")
        ```

    === "Command line"

        ```shell
        rna_draw -ss "$STRUCTURE" -seq $SEQUENCE -diagram arc_plot -out trna_arcs
        ```

-   ![tRNA-Phe as a circle plot](images/examples/circle-plot.svg){ .themed }

    **Circle plot**

    The sequence around a circle, each pair a chord.

    === "Python"

        ```python
        rd.figure(structure, sequence, diagram="circle_plot", color="element")
        ```

    === "Command line"

        ```shell
        rna_draw -ss "$STRUCTURE" -seq $SEQUENCE -diagram circle_plot -out trna_circle
        ```

-   ![Two hairpins on a straight exterior loop](images/examples/exterior-line.svg){ .themed }

    **Hairpins along a line**

    `exterior` shapes the strand outside every helix: `auto`, `line`, `arc` or `circle`.

    === "Python"

        ```python
        rd.figure("((((....))))....((((....))))", exterior="line")
        ```

    === "Command line"

        ```shell
        rna_draw -ss "((((....))))....((((....))))" -exterior line -out two
        ```

</div>

## Strands and pseudoknots

<div class="grid cards" markdown>

-   ![A duplex of two strands](images/examples/two-strands.svg){ .themed }

    **Two strands**

    A `+` or `&` marks the break, at the same place in the structure and the sequence.

    === "Python"

        ```python
        rd.figure("((((((....+....))))))", "GGCAGCAAAA+AAAAGCUGCC", color="strand")
        ```

    === "Command line"

        ```shell
        rna_draw -ss "((((((....+....))))))" -seq "GGCAGCAAAA+AAAAGCUGCC" -out duplex
        ```

-   ![A pseudoknot with its crossing pairs joined by a dashed line](images/examples/pseudoknot.svg){ .themed }

    **Pseudoknot**

    Crossing pairs are written with `[ ]` and joined by a dashed line.

    === "Python"

        ```python
        rd.figure(".(((((..[[[.))))).........]]].....",
                  "GGGCUGAACCUCAGCCAAAAAAAAAAGGUAAAAA")
        ```

    === "Command line"

        ```shell
        rna_draw -ss ".(((((..[[[.))))).........]]]....." -out knot
        ```

-   ![The same pseudoknot with its second stem drawn as a helix](images/examples/pseudoknot-helix.svg){ .themed }

    **Pseudoknot stems as helices**

    One strand of the crossing stem moves beside its partner.

    ```python
    rd.figure(".(((((..[[[.))))).........]]].....",
              "GGGCUGAACCUCAGCCAAAAAAAAAAGGUAAAAA", dock_pseudoknots=True)
    ```

</div>

## Many structures

<div class="grid cards" markdown>

-   ![Three structures drawn in one grid](images/examples/grid.svg){ .themed }

    **A grid at one scale**

    Every tile is at the same scale, so sizes compare.

    ```python
    rd.grid(
        ["(((((....)))))", "((((....))))..((((....))))", "((((((&))))))"],
        names=["hairpin", "two hairpins", "duplex"],
        columns=3,
    )
    ```

-   ![The structures of a table drawn in one grid](images/examples/table.svg){ .themed }

    **Every row of a table**

    A CSV, TSV, JSON or Parquet [table](reference.md#tables-of-structures) with a `structure` column. [Example files](reference.md#example-files) are there to download.

    === "Python"

        ```python
        rows = rd.read_table("designs.csv")
        rd.grid(
            [row.structure for row in rows],
            [row.sequence for row in rows],
            names=[row.name for row in rows],
        )
        ```

    === "Command line"

        ```shell
        rna_draw -table designs.csv -out figures -jobs 4
        ```

</div>

To save any figure, keep it and call `save`:

```python
figure = rd.figure(structure, sequence)
figure.save("trna.svg")
figure.flagged    # True when nucleotides overlap or a fallback layout was used
```
