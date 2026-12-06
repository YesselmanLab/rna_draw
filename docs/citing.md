# Citing and references

## Citing rna_draw

rna_draw is developed by the [Yesselman Lab](https://yesselmanlab.com/) at the University of
Nebraska–Lincoln. There is no paper on it yet. Until there is, cite the software and the version you used:

> Yesselman, J. rna_draw: drawing, editing and comparing nucleic acid secondary structures
> (version 0.2.0). Yesselman Lab, University of Nebraska–Lincoln, 2026.
> <https://github.com/YesselmanLab/rna_draw>

GitHub's *Cite this repository* button gives the same entry in BibTeX and APA form.

## Methods and data rna_draw builds on

If a figure or result depends on one of these, cite it as well.

| Used for | Reference |
|---|---|
| The compact primary layout | Wiegreffe D, Alexander D, Stadler PF, Zeckzer D. RNApuzzler: efficient outerplanar drawing of RNA-secondary structures. *Bioinformatics* 2019;35(8):1342–1349. [doi:10.1093/bioinformatics/bty817](https://doi.org/10.1093/bioinformatics/bty817) |
| The predicted fold (**MFE**) in the editor | Lorenz R, Bernhart SH, Höner zu Siederdissen C, Tafer H, Flamm C, Stadler PF, Hofacker IL. ViennaRNA Package 2.0. *Algorithms for Molecular Biology* 2011;6:26. [doi:10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26) |
| The structures the layout is measured on | Danaee P, Rouches M, Wiley M, Deng D, Huang L, Hendrix D. bpRNA: large-scale automated annotation and analysis of RNA secondary structure. *Nucleic Acids Research* 2018;46(11):5381–5394. [doi:10.1093/nar/gky285](https://doi.org/10.1093/nar/gky285) |
| The base-pair symbols | Leontis NB, Westhof E. Geometric nomenclature and classification of RNA base pairs. *RNA* 2001;7(4):499–512. [doi:10.1017/S1355838201002515](https://doi.org/10.1017/S1355838201002515) |

The RNApuzzler algorithm is reimplemented here in C++. ViennaRNA is compiled to WebAssembly for the
editor only, under
[its own licence](https://github.com/YesselmanLab/rna_draw/blob/main/web/src/engine/fold/VIENNARNA_LICENSE.txt);
the layout engine and the Python library contain none of it.

## Licence

rna_draw is released under the [MIT licence](https://github.com/YesselmanLab/rna_draw/blob/main/LICENSE).
