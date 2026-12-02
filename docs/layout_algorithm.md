# How rna_draw lays out a structure

The layout engine is C++17 (`include/rna_layout/`, `src/layout_core/`). The same code is built as
the Python extension `rna_draw._layout_core` and as WebAssembly for the editor. Its single entry
point is `rna_layout::layout_guaranteed(structure, LayoutOptions)` in `pipeline.cpp`; Python calls it
as `rna_draw.layout_guaranteed`.

## The contract: no silent overlap

Every layout the engine returns is either clean under the overlap checker or explicitly `flagged`.
The checker (`overlap_check.cpp`, `overlap_geometry.cpp`, `spatial_hash.cpp`) is independent of every
layout engine:

- It builds the shapes a renderer draws: a disk per nucleotide and a capsule per backbone segment
  and per base pair.
- It ignores the contacts that are meant to touch (backbone neighbors, pair partners, a disk at the
  end of its own capsule) and reports every other intersection. Overlap is judged by geometry
  alone.
- A spatial hash keeps the sweep close to linear in length. Its results match brute force exactly.

Each stage below is gated by this checker at the radius that is drawn, so a clean verdict describes
the actual picture. A Python reference implementation (`rna_draw/overlap.py`) is kept and the test
suite requires the two to agree.

## The pipeline

Stages run in order and the first clean result is returned.

| Stage | Source | Result |
|---|---|---|
| 1. Compact primary | `puzzler.cpp`, `resolve*.cpp`, `postpass.cpp` | clean, not flagged |
| 2. Constructive | `constructive_*.cpp` | clean, flagged as a fallback |
| 3. Pseudoknot | `pseudoknot_*.cpp` | flagged unless every crossing pair is drawn cleanly |
| 4. Circle | `fallback.cpp` | always succeeds, always flagged |

Stages 1 and 2 accept only nested structures. Input with `[]`, `{}` or `<>` goes to stage 3.

### 1. Compact primary

An owned C++ implementation of the RNApuzzler algorithm (Wiegreffe et al., 2019), followed by two
steps of our own.

1. **Clearance escalation.** RNApuzzler resolves every intersection it detects, but its clearance
   model is more lenient than our checker. The layout is run at intersection-clearance factors of
   1.0, 1.25 and 1.5, and the first clean result is kept.
2. **Loop inflation.** What remains is crowding of unpaired bases in small loops, not collisions
   between branches. The crowded loop is widened and each child branch is moved rigidly, so helices
   stay straight. A move is kept only if the checker reports strictly fewer overlaps, so the pass
   never makes a layout worse and its run time is bounded.

The exterior loop can be a line, an arc or a circle (`exterior_shape.cpp`). `auto` picks the most
compact shape that is clean.

### 2. Constructive

Lays the structure out free of overlaps by construction, not by repair.

- **Bounding disks.** Each subtree is enclosed in a disk centered on its attachment point. Children
  are packed around a loop at angular half-widths of `asin(r / d)`, so sibling disks, and therefore
  sibling subtrees, cannot intersect.
- **Straight continuation.** A bulge or interior loop continues along its parent's axis, and a
  two-way multiloop keeps its dominant child collinear. Reach then grows linearly with depth
  instead of roughly threefold per level.
- **Area minimization.** A branch may be rotated about its own attachment point. The rotation maps
  its bounding disk onto itself, so every disjointness relation is preserved. A rotation is kept
  only if it shrinks the bounding box and stays clean.

The result is conventional in style but less compact than stage 1, which is why it is a fallback.

### 3. Pseudoknot

No nucleotide is placed twice. The structure is drawn as a nested layout and each crossing pair is
added as a connector between two nucleotides that already have positions.

1. Parse the multi-bracket string into stems (`pseudoknot_parsing.cpp`).
2. Choose the largest nested subset of stems: an exact maximum-weight independent set on the
   stem-crossing graph, with a greedy fallback for large cases (`pseudoknot_extraction.cpp`).
3. Lay out the nested subset with stages 1 and 2.
4. Draw each crossing pair (`pseudoknot_placement.cpp`, `pseudoknot_routing.cpp`): a straight
   connector if the checker accepts it, otherwise an axis-aligned three- or five-segment route,
   otherwise the pair is left undrawn and the layout is flagged.

### 4. Circle

All nucleotides on one circle. It always terminates and is always flagged.

## Measurements

Quality is measured on a fixed set of the 450 hardest large structures in bpRNA
(`benchmarks/hard_set.json`, 300 to 4,000 nt). This set is adversarial. On a size-stratified sample
of the general corpus the compact primary alone is clean for 98% of structures under 300 nt, 100%
at 300 to 600 nt and 96% at 600 to 1,200 nt.

Clean rate of the compact primary on the hard set as each step was added:

| Step | Clean | Overlaps in total |
|---|---|---|
| RNApuzzler as published | 30.4% (137/450) | 2,943 |
| + intersection clearance 1.5× | 42.9% (193/450) | 2,008 |
| + escalating clearance | 52.2% (235/450) | 1,896 |
| + loop inflation | 72.9% (328/450) | 1,739 |
| + tuned move budget | 87.3% (393/450) | 945 |

Over the whole pipeline the hard set resolves as 86% compact primary, 11% constructive and 2%
circle, with no silent overlap.

Reproduce with `python -m benchmarks.hard_gate run --engine native_pipeline:line` and
`python -m benchmarks.pseudoknot_gate run --engine native`.

## What was tried and did not help

| Idea | Outcome |
|---|---|
| Best of several layout algorithms (puzzler, naview, turtle) | The others never rescued a structure puzzler left dirty. |
| RNApuzzler's branch flipping | More dirty structures, not fewer. |
| A larger resolver iteration budget | Identical output; the resolver converges and is not limited by budget. |
| Inflating every loop radius | Invalid coordinates past 1.5× and a severe slowdown. |
| Folding the exterior loop into rows | Sound, but rejected by its own safety check on every structure tested. |

## Known limits

- **Deep rRNA.** About 13% of the hard set cannot be drawn compactly and uses the constructive
  layout, which can look sprawling because its proof relies on conservative disk radii. The largest
  2% (over 2,900 nt) fall to the circle.
- **Buried pseudoknot pairs.** Only about 38% of crossing pairs can be drawn after the nested layout
  is fixed. The rest have no free path out of a tightly packed region. Raising this needs space
  reserved for crossings during the nested layout.
