# P1 — rna_draw persistence core (GUI-agnostic)

Branch: `cpp-layout-core`. Python: `/Users/jyesselman2/micromamba/envs/py3/bin/python`.
Source of truth: the vetted "REVISION v2 (post-skeptic)" strategy. This plan is scoped to
**P1 only** — persistence + never-silent hardening. NO SVG renderer, NO RNA-2D-JSON interop,
NO style-cascade consolidation, NO return-type change. Matplotlib stays the renderer.

**Do NOT modify the frozen checker**: `rna_draw/overlap.py`, `rna_draw/geometry.py`,
`rna_draw/spatial_hash.py`. Layer on top only. Do NOT touch the C++ engine. Do NOT commit.
Do NOT touch the unrelated pre-existing working-tree changes. Stdlib `json` only — no new deps.

---

## PLAN-CRITIC REVISIONS — MUST APPLY (VERDICT was REVISE; these two blocking fixes close it)

**RC1 (BLOCKING) — the reload/never-silent gate MUST use the pipeline's SCALED half-widths, not the default.**
The plan's `never_silent_gate` re-checking at `OverlapParams(node_r=node_r)` is WRONG. `draw.py:116`'s
`OverlapParams(node_r=params.NODE_R)` is only the search CEILING; the pipeline actually validates the layout at
`params_at_node_r(params, result.node_r)` — see `pipeline.py:233` (`_largest_clean_node_r` → `iter_adaptive_params`
→ `params_at_node_r`) and `pseudoknot/engine.py:60` (`gate_params = params_at_node_r(params, nested_result.node_r)`).
`params_at_node_r` (`base.py:185-212`) SCALES the half-widths with node_r (ratio 0.75). So when the adaptive search
shrank `node_r` below target (e.g. 8.0 → pair_half_width 6.0), a layout the pipeline blessed clean and stored with
`verdict:"passed"` would FALSELY RAISE on reload if re-checked at the default 7.5 (14.0→15.5 clearance) — breaking
round-trip on EXACTLY the near-touching layouts the adaptive search shrinks for. FIX: gate with
`params_at_node_r(OverlapParams(node_r=<target>), stored_node_r)` (default ratios reproduce the pipeline's half-widths
exactly). Apply the SAME scaled params to the B2 batch-path routed-line check in `__render` (else every shrunk PK draw
warns spuriously). ADD tests that would catch this: a `draw_document` round-trip on (a) a real routed-line PK doc and
(b) a node_r-SHRINKING structure, asserting NO raise (the current save→load→save-only tests miss it).

**RC2 (BLOCKING) — REUSE the existing routed-line validator; do NOT hand-roll a weaker one.**
`rna_draw/layout/pseudoknot/validate.py` ALREADY provides `polyline_capsules`, `polyline_is_clean`,
`capsule_is_clean` (used by `engine.py:240-241`, `routing.py:270-271`, `placement.py:177`). `polyline_is_clean` tests
each routed segment as a capsule against ALL base primitives (disks + backbone + pair capsules), against every other
committed line, AND against its own non-adjacent segments (self-crossing), excluding the crossing pair's own
endpoints/joints via the frozen `is_excluded`. The plan's hand-rolled `check_routed_lines` does ONLY line-vs-disk —
leaving line-vs-pair-capsule, line-vs-backbone, line-vs-line, and self-crossing overlaps UNDETECTED (and
`check_overlaps` is blind to `crossing_lines` entirely) → a REAL silent-overlap path in the exact tampered/edited-coords
scenario B1 defends. FIX: build `base_primitives = overlap.build_primitives(x, y, pair_map, params)` (with the RC1
scaled params) and call the EXISTING `polyline_is_clean(segments, base_primitives, committed_lines, pair_map, tol)` per
stored routed line, accumulating committed lines as the engine does. Leaner (reuse-before-add) AND closes the full
blind spot. Delete the hand-rolled `check_routed_lines` design.

**Concerns to fold in:** (a) add an explicit assertion that an UNMODIFIED pipeline-produced PK doc loads WITHOUT
raising (guards the RC1 gate-consistency regression directly); (b) extract `__get_render_type`/`__get_data_from_args`
(`draw.py:242,256`) to module-level `_get_render_type`/`_get_data` and repoint `__rna_draw_from_args` — one copy, no
duplication; (c) after the RC1 fix, confirm the B2 routed-line warning fires ONLY on genuine pre-existing blind-spot
cases (cleanly-routed PK layouts were already `polyline_is_clean` at those scaled params → stay silent).

---

## Goal
Save/load a drawing (structure + coloring intent + resolved layout coords) to JSON, reload it
EXACTLY, re-validate coords through the frozen checker PLUS the existing `polyline_is_clean` routed-line
test on load (never silently draw an overlap), and surface `LayoutResult.flagged` in the draw layer —
all while every existing CLI flag / test / `rna_draw(**kwargs)` call keeps working.

---

## Grounding (verified against the code, read before you start)

- **`LayoutResult`** (`rna_draw/layout/base.py:80-130`) is the exact provenance to persist:
  `x`, `y` (`list[float]`), `engine_name` (str), `report` (`OverlapReport`), `flagged` (bool),
  `node_r` (float), `pair_map` (`list[int] | None`), `crossing_pairs` (`list[tuple[int,int]]`),
  `crossing_lines` (`list[RoutedLine]`). `RoutedLine` (`base.py:58-77`) = `i:int, j:int,
  points:list[tuple[float,float]]`, `points[0]` at nt `i`, `points[-1]` at nt `j`.
- **Coords must be stored UNSHIFTED.** `RNADrawer.__render` (`draw.py:113-140`) computes
  `min_x = min(result.x) - result.node_r` / `min_y` (draw.py:123-124), then
  `r.set_coords(...)` (`render_rna.py:272-310`) **mutates `result.x`/`result.y` in place**,
  subtracting that shift. `crossing_lines` stay in the ORIGINAL space and are re-shifted by
  `_shift_routed_lines` (draw.py:174-196). => **snapshot `list(result.x)`/`list(result.y)`
  and the raw `crossing_lines` BEFORE calling `set_coords`.**
- **`check_overlaps` is translation-invariant** (VERIFIED): every predicate in `geometry.py`
  (`disks_overlap` :231, `point_segment_distance` :117, `segment_segment_distance` :191) uses
  only coordinate *differences*. So validating at the stored UNSHIFTED coords yields the same
  verdict the batch pipeline got at shifted coords. State this in a code comment.
- **B1 confirmed:** `check_overlaps` -> `build_primitives` (`overlap.py:194-216`) builds ONLY
  disks + backbone capsules + pair capsules. It NEVER receives `crossing_lines`. PK-B in-plane
  `crossing_pairs` ARE covered (they live in `pair_map` -> get pair capsules), but PK-A routed
  polylines are a genuine blind spot.
- **B2 confirmed:** `RNADrawer.__render` (`draw.py:113-140`) never reads `result.flagged` or
  `result.report`; a flagged (PK/fallback) layout is written to PNG with zero warning.
- **Routed lines stroke at `linewidth=15`** (`render_rna.py:390`), identical to pair connectors
  => the routed-line capsule half-width = `params.pair_half_width` (same stand-in the checker
  already uses for pairs; `OverlapParams.pair_half_width` default `7.5`, `overlap.py:107-117`).
- **Colorer order (do NOT fork):** `Colorer.get_rgb_colors` (`colorer.py:36-80`) applies
  `render_type` first, then `data` (override=True), then `color_str` (override=True). Effective
  precedence = `color_str > data > render_type > base default`. `render_type` and `data` are
  mutually exclusive (raises, colorer.py:54-55). Reuse this method verbatim.
- **Default geometry to reproduce:** `DrawParameters` (`parameters.py:1-10`) — `NODE_R=10`,
  `PRIMARY_SPACE=20`, `PAIR_SPACE=23`, `CELL_PADDING=40`, `TEXT_SIZE=50`,
  `RENDER_IN_LETTERS=False`, `output_width=1280`, `output_height=960`. PK connector colors
  `PK_CONNECTOR_COLOR = COLORS["o"]`, `PK_LINE_COLOR = COLORS["r"]` (`draw.py:23-24`). Palette
  `COLORS` (`colorer.py:15-25`).
- **kwargs shim is string-only:** `rna_draw(**kwargs)` (`draw.py:290-297`) stringifies every
  value into `-k v` and runs `parser.parse_args`. Objects can't pass through it.
- **`Data.palette`** (`data.py:1-26`): stored at runtime as a matplotlib cmap *callable*;
  `color_by_data` (`colorer.py:188-194`) calls `data.palette(norm(d))`. The CLI `-data_palette`
  passes a raw STRING and is currently BROKEN (never resolved to a cmap). See Risk R4.

---

## Module layout (all new; keep each < 300 lines)

| File | Action | Lines | Scope |
|------|--------|-------|-------|
| `rna_draw/style.py` | create | ~180 | `StylePreset` + `LayoutDefaults` dataclasses, palette/connector-colors, `rules` passthrough, `to_dict`/`from_dict`, `save`/`load`, `to_draw_parameters()`, `default_preset()` |
| `rna_draw/document.py` | create | ~240 | `Document` + `SourceBand`/`ColoringIntent`/`DataIntent`/`DerivedBand`/`LayoutBand` dataclasses, versioned `to_dict`/`from_dict` with unknown-field passthrough, `save`/`load` |
| `rna_draw/validate.py` | create | ~120 | `check_routed_lines`, `never_silent_gate`, `LayoutOverlapError` — the layered B1 test |
| `rna_draw/document_render.py` | create | ~150 | bridge Document <-> existing matplotlib render: `document_from_layout(...)`, `draw_document(doc, preset)`, `relayout(doc, preset)` |
| `rna_draw/draw.py` | edit | +~40 | B2 surfacing in `__render`; `-doc`/`-style`/`-save_doc` flags; kwargs-shim rework |
| `tests/test_persistence.py` | create | ~220 | round-trip, never-silent-on-load, B2, back-compat, B1 corpus measurement |

If `document.py` crowds 300, split the pure (de)serialization helpers into
`rna_draw/document_schema.py` (`_layout_to_dict`/`_layout_from_dict` etc.). Prefer the split
over long functions.

---

## JSON schema (exact field names)

### Style preset — `.rnastyle.json`
```json
{
  "schema": "rna_draw/style",
  "version": 1,
  "name": "default",
  "layout_defaults": {
    "node_r": 10, "primary_space": 20, "pair_space": 23,
    "cell_padding": 40, "text_size": 50, "render_in_letters": false,
    "output_width": 1280, "output_height": 960
  },
  "palette": {"r": [1.0,0.4,0.4], "g": [...], "b": [...], "y": [...],
              "c": [...], "m": [...], "w": [...], "e": [0.588,0.588,0.588], "o": [...]},
  "connector_colors": {"nested_pair": "e", "pk_connector": "o", "pk_line": "r"},
  "default_color": "e",
  "rules": []
}
```
- `layout_defaults` is the **B3 name for geometry**: it is layout INPUT ONLY (used to lay out a
  new structure or on an explicit `relayout`). It NEVER rescales stored coords. Comment this.
- `palette` reproduces `COLORS` byte-for-byte. `default_preset()` must build a `StylePreset`
  whose `to_draw_parameters()` returns a `DrawParameters` equal field-for-field to
  `parameters.DrawParameters()`.
- `rules` is a forward-compat placeholder for the P2b CSS-cascade. **P1 does not apply arbitrary
  rules** (matplotlib path can't consume them cleanly); parse + round-trip them, but only
  `layout_defaults` + `palette` + `connector_colors` + `default_color` drive P1 rendering.
  Document this limitation in the module docstring so it isn't mistaken for a bug.

### Document — `.rnadoc.json`
```json
{
  "schema": "rna_draw/document",
  "version": 1,
  "source": {
    "structure": {"ss": "((((....))))", "seq": "GGGGAAAACCCC"},
    "coloring": {
      "render_type": "res_type",            // or null; string form ("res_type"/"paired")
      "color_str": null,                     // or the raw color_str
      "default_color": "e",                  // or null
      "data": null                           // or the DataIntent below
    },
    "style_preset": "default",               // name ref; or an inline preset dict
    "style_overrides": {},                   // doc-level overrides (P1: parsed, minimally applied)
    "engine": "auto"
  },
  "derived": {
    "layout": {
      "node_r": 10.0,
      "coords": [[x0,y0],[x1,y1], ...],       // UNSHIFTED, one per nt, sequence order
      "pair_map": [-1, 5, ...],               // effective drawn map (result.pair_map or ()-only)
      "crossing_pairs": [[i,j], ...],
      "crossing_lines": [{"i":3,"j":20,"points":[[x,y], ...]}],
      "engine_name": "pseudoknot",
      "flagged": false,
      "checker": {"verdict": "passed", "node_r": 10.0}   // ADVISORY cache; re-validated on load
    }
  }
}
```
`DataIntent` (mirrors the `Data` ctor args, `data.py:5-13` — stored as INTENT, resolved lazily):
```json
{"values": [0,1,2, ...], "palette": "Reds",
 "vmin": null, "vmax": null, "ignore_restype": "GU"}
```

**Unknown-field passthrough:** every dataclass carries an `extra: dict = field(default_factory=dict)`.
`from_dict` pops the recognized keys and stashes the remainder in `extra`; `to_dict` merges
`extra` back in last. This makes `save -> load -> save` byte-idempotent even across schema
versions and preserves fields P1 doesn't understand (e.g. a future `edited_indices`). Do NOT
populate `edited_indices` in P1 (no GUI editing yet) — leave it to passthrough.

**Versioning:** `from_dict` reads `version`; on an unknown future version, keep the fields it
recognizes and passthrough the rest (no hard failure). Guard a wrong `schema` string with a
clear `ValueError`.

---

## B1 — layered routed-line validator (`rna_draw/validate.py`)

Reuse the frozen predicates; add nothing to `overlap.py`/`geometry.py`.

```
class LayoutOverlapError(Exception): ...    # raised when loaded coords overlap

def check_routed_lines(x, y, crossing_lines, params) -> list[Witness]:
    """Test each RoutedLine segment (as a capsule) vs every non-endpoint disk."""
    disks = overlap.build_disks(x, y, params.node_r)          # reuse overlap.py
    witnesses = []
    for line in crossing_lines:
        endpoints = {line.i, line.j}                          # its own ends legitimately touch
        for (x0,y0),(x1,y1) in consecutive_pairs(line.points):
            seg = Capsule(pid=..., x0,y0,x1,y1,
                          half_width=params.pair_half_width,   # linewidth=15, == pair capsule
                          ends=frozenset(endpoints))
            for disk in disks:
                if next(iter(disk.ends)) in endpoints:
                    continue
                depth = geometry.disk_capsule_overlap(disk, seg, params.tol)
                if depth is not None: witnesses.append(Witness(DISK_CAPSULE, ...))
    return witnesses

def never_silent_gate(x, y, pair_map, crossing_lines, node_r) -> tuple[bool, report, list]:
    """The load/draw arbiter = frozen check_overlaps AND the routed-line test."""
    params = OverlapParams(node_r=node_r)                     # match draw.py:116 (default half-widths)
    report = check_overlaps(x, y, pair_map, params)           # FROZEN checker, unchanged
    routed = check_routed_lines(x, y, crossing_lines, params)
    return (report.passed and not routed), report, routed
```
Notes:
- `params = OverlapParams(node_r=node_r)` matches `draw.py:116` exactly (default half-widths,
  NOT `params_at_node_r`). Consistency verified.
- Coords passed UNSHIFTED; translation-invariance (verified above) makes the verdict identical.
- `consecutive_pairs`, `Witness` construction: keep helper funcs <=30 lines, complexity <=10.
  The double loop in `check_routed_lines` risks the 3-indent / complexity limits — extract the
  inner "segment vs all disks" loop into a helper `_segment_disk_witnesses(seg, disks, endpoints,
  tol)` so each function stays <=3 levels and <=10 complexity. FLAG.

---

## B2 — surface `flagged` in `draw.py.__render`

Edit `RNADrawer.__render` (`draw.py:113-140`), after `result = layout_guaranteed(...)` (line 117):
1. If `result.flagged`: `warnings.warn(f"layout for this structure is flagged (engine="
   f"{result.engine_name}); it may contain overlaps", stacklevel=2)`.
2. Also run `check_routed_lines(result.x, result.y, result.crossing_lines,
   OverlapParams(node_r=result.node_r))` (BEFORE `set_coords` mutates coords) and, if non-empty,
   warn that PK-A routed lines cross a nucleotide disk. This makes the pre-existing PK blind spot
   visible in the batch path too. Do NOT change routing behavior.
3. Do NOT raise here — `flagged` is a legitimate contract (PK/fallback MAY be non-clean,
   `base.py:88-106`). Only the document-load path raises (see below). Optional on-image
   indicator is out of scope for P1 (warning is the P1 requirement); note it as a P2 nicety.
Keep the edit small; if it pushes `__render` over 30 lines, extract `_warn_if_flagged(result)`.

---

## Load / draw flow with the never-silent gate (`document_render.py`)

`draw_document(doc, preset=None, filename="secstruct")`:
1. Resolve `preset` (from `doc.source.style_preset`: a name -> `default_preset()`/registry, or an
   inline dict, or an explicit arg override).
2. If `doc.derived.layout` is present (has stored coords) => **render stored coords, do not
   re-lay-out**:
   a. `x = [c[0] for c in coords]`, `y = [c[1] for c in coords]`, `pair_map`, `crossing_lines`
      rebuilt from the layout band. `node_r = layout.node_r` (B3: the layout band's node_r is
      AUTHORITATIVE; a preset geometry change is ignored for stored coords).
   b. `clean, report, routed = never_silent_gate(x, y, pair_map, crossing_lines, node_r)`.
      The file's `checker.verdict` is advisory ONLY — override it with this live call (a tampered
      `"passed"` is caught).
   c. If not `clean`: **raise `LayoutOverlapError`** with the witnesses — NEVER silently draw.
      (Distinct from the batch pipeline's `flagged` warning: a loaded doc asserts its coords are
      drawable, so an overlap is an error, not a contract.)
   d. If clean: build colors via the coloring bridge (below), build `DrawParameters` from
      `preset.to_draw_parameters()`, then drive the EXISTING matplotlib path — feed COPIES of
      `x`/`y` into `RNARenderer.set_coords` (it mutates), shift `crossing_lines` with
      `draw._shift_routed_lines`, and reuse `draw._drawn_pairs`-style pair building + `r.draw` +
      `r.draw_routed_lines`. Reuse the existing `_set_bounds_and_size`/`_shift_routed_lines`
      helpers from `draw.py` (import them; do not copy — leanness).
3. If `doc.derived.layout` is absent => it's a source-only doc: call `relayout` (below).

`document_from_layout(source_inputs, result_presnapshot)`:
- Build a `Document` from the source intent + a snapshot of `result` taken BEFORE `set_coords`.
- `coords = list(zip(list(result.x), list(result.y)))` (unshifted), `pair_map = result.pair_map
  or render_rna.get_pairmap_from_secstruct(ss)`, copy `crossing_pairs`/`crossing_lines`,
  `node_r=result.node_r`, `flagged=result.flagged`,
  `checker={"verdict": "passed" if result.report.passed else "overlap", "node_r": result.node_r}`.

`relayout(doc, preset)`:
- **B3 explicit-relayout semantics:** DROP `doc.derived.layout` entirely, run
  `layout_guaranteed(ss, engine=resolve_engine(doc.source.engine),
  params=OverlapParams(node_r=preset.layout_defaults.node_r))`, then rebuild the layout band via
  `document_from_layout`. This is the ONLY path a geometry change takes effect. A preset swap by
  itself never rescales existing coords.

### Coloring bridge (reuse `Colorer`, don't fork)
`resolve_colors(doc, preset) -> list[rgb]`:
- Map `coloring.render_type` string -> `colorer.RenderType` (reuse the mapping logic in
  `draw.__get_render_type`, draw.py:256-267 — extract it to a shared module-level helper so both
  the flag path and the doc path call it; do not duplicate).
- If `coloring.data` present, build a `Data` object; **resolve `palette` name -> cmap via
  `matplotlib.cm.get_cmap(name)` before constructing `Data`** (fixes the CLI's broken
  string-palette path for the doc route without touching `data.py`; see Risk R4).
- `default_color` string -> `colorer.parse_color_code`.
- Call `Colorer().get_rgb_colors(seq, ss, color_str, data, render_type, default_color)` — this
  preserves the existing `color_str > data > render_type > base` order.

---

## Precedence / merge rule (encode as one documented function)
`resolve_style(preset, doc)` composes low -> high:
`preset defaults < preset.rules < doc.source.style_overrides < coloring intent < per-residue`.
In P1's matplotlib path this collapses to: geometry+base color from
`preset.layout_defaults`/`default_color` (+ `style_overrides` for the non-geometry knobs P1
understands: `default_color`, `render_in_letters`), then coloring resolved by `Colorer` (which
already encodes `color_str > data > render_type > base`), and per-residue expressed through
`color_str` positions. Full arbitrary-rule application is deferred to P2b — state that in the
docstring so the partial coverage is honest, not silent.

---

## kwargs-shim rework + CLI flags (`draw.py`)
1. `get_parser` (draw.py:27-72): add `-doc` (path to `.rnadoc.json`), `-style` (path or preset
   name), `-save_doc` (optional path to WRITE a `.rnadoc.json` of what was just drawn). All
   additive; every existing flag unchanged.
2. `__rna_draw_from_args` (draw.py:270-287): if `args.doc` is set, load the document + resolve
   the preset (`args.style`) and call `draw_document(...)` instead of the flag path; else the
   existing flag path runs unchanged. If `args.save_doc` is set on the flag path, snapshot the
   layout (pre-`set_coords`) and write a document via `document_from_layout`.
3. **kwargs shim** (draw.py:290-297): pop object-typed kwargs BEFORE stringifying so objects can
   bypass argparse:
   ```
   def rna_draw(**kwargs):
       doc = kwargs.pop("doc", None)        # Document | path str | dict
       style = kwargs.pop("style", None)    # StylePreset | path str | name
       if doc is not None:
           return _rna_draw_from_document(doc, style, kwargs)   # object path, no argparse
       # unchanged legacy string shim for every existing call:
       ... build args list, parse_args, __rna_draw_from_args ...
   ```
   `_rna_draw_from_document` normalizes `doc`/`style` (object vs path vs name) and calls
   `draw_document`. Existing string-only calls hit the identical old code path => back-compat.
4. **Do NOT change the return type** — `rna_draw`/`RNADrawer.draw` keep returning the matplotlib
   `Figure` (draw.py:140). The SVG return-type break is P2, not P1.

---

## Test plan (`tests/test_persistence.py`, pytest)

1. **Round-trip fidelity** — build a `Document` (via `document_from_layout` on a real
   `layout_guaranteed` of `"((((....))))"`), `save` -> `load` -> `save`; assert the two JSON
   blobs are byte-identical (idempotent) and `coords` compare exactly (`==`, they are stored
   floats round-tripped through `json` — no rounding). Repeat for a pseudoknot
   (`"((((....[[[[....))))....]]]]"`) and assert `crossing_pairs`/`crossing_lines` survive
   exactly.
2. **Unknown-field passthrough** — inject an extra key (`"edited_indices": [1,2]`) into a saved
   doc, `load` then `save`, assert the key survives.
3. **Never-silent on load (hand-edited overlap)** — take a valid doc, overwrite two `coords`
   to sit on top of each other, `draw_document` => asserts `LayoutOverlapError` (via
   `check_overlaps`), never writes a PNG.
4. **Never-silent on load (B1 routed-line)** — take a PK doc with `crossing_lines`, move a
   nucleotide's coord onto a routed-line segment, `draw_document` => `LayoutOverlapError` from
   `check_routed_lines` (NOT from `check_overlaps` — assert the frozen checker alone would pass,
   proving the layered test caught it). Also a direct unit test of `check_routed_lines` /
   `never_silent_gate` with a hand-built `RoutedLine` and a disk placed on/off the segment.
5. **Advisory-cache override** — a doc whose `checker.verdict` is hand-set to `"passed"` but
   whose coords overlap => still raises (live gate wins over the file's claim).
6. **B2 flagged warning** — draw a structure that flags (a pseudoknot or a fallback case, e.g.
   `".((A))."` degrades to flagged fallback per `test_pseudoknot_pipeline.py:60-63`) via the
   normal `RNADrawer.draw` path and assert a warning is emitted (`pytest.warns(UserWarning)`).
7. **Default-preset parity** — assert `default_preset().to_draw_parameters()` equals
   `parameters.DrawParameters()` field-for-field (`NODE_R`, `PRIMARY_SPACE`, `PAIR_SPACE`,
   `CELL_PADDING`, `TEXT_SIZE`, `RENDER_IN_LETTERS`, `output_width`, `output_height`).
8. **Back-compat** — a smoke test that `rna_draw(ss="(....)", seq="CUUCGG", out=...)` and a
   `color_str`/`data_str` variant still run and return a Figure (mirror `tests/test_draw.py`).
   The existing suite (`test_draw.py`, `test_pseudoknot_pipeline.py`, etc.) must stay green
   unmodified — run it.
9. **B1 corpus measurement (report, do not gate behavior)** — collect the PK dot-brackets
   embedded in the pseudoknot tests (`test_pseudoknot_pipeline.py`, `test_pseudoknot_*.py`:
   e.g. `"((((....[[[[....))))....]]]]"`, `"((([[[)))]]]"`,
   `".<<<<..[[(>>>>]]....{{{{).....}}}}"`, `"((([[[[.....<<{]]]]))).>>}"`,
   `"(((<<<)))>>>"`, `"((((..[[..))))((((..]]..))))"`, `"..<<<...[..(..>>>.]...{...).........}"`,
   `"((((...((((....))))...[[[[....))))....]]]]"`). For each, `layout_guaranteed(ss)`, then count
   how many have `result.report.passed is True` (frozen checker clean) yet
   `check_routed_lines(...)` returns >=1 witness. `print` the count (captured with `-s`) — this
   is a measurement, asserted only to be well-defined (>=0). No routing change. Put the number in
   the PR/hand-back summary.

No pixel tests (none exist — verified). Do not add golden-PNG comparisons.

---

## Style-standard call-outs (per `~/.claude/standards/python-style.md`)
- Full type hints + docstrings on every public function/dataclass. Frozen dataclasses where
  they model immutable schema records; `Document`/bands mutable (edited before save).
- Watch the 30-line / 3-indent / complexity-10 limits at: `check_routed_lines` (extract
  `_segment_disk_witnesses`), `Document.from_dict`/`to_dict` (per-band helpers; split into
  `document_schema.py` if needed), `draw_document` (extract `_render_stored_layout`), and
  `__render` (extract `_warn_if_flagged`). FLAGGED above.
- Keep every new module 200-300 lines; split `document.py` if it crowds 300.
- ruff + mypy clean; pytest coverage >=90% on the four new modules.

---

## Risks / things in the vetted plan that don't survive contact with the code
- **R1 (data-palette, real):** `data.py` never resolves a string palette name to a cmap;
  `color_by_data` needs a *callable*. The doc path must `matplotlib.cm.get_cmap(name)` before
  building `Data` (does not touch frozen/`data.py` semantics). Storing the NAME keeps round-trip
  idempotent regardless. This incidentally makes data-colored DOCS render even though the legacy
  CLI `-data_palette` stays broken — call the divergence out in the hand-back.
- **R2 (`edited_indices` dropped):** the vetted `layout` schema lists `edited_indices`; P1 has no
  GUI editing, so it is NOT populated — only carried via `extra` passthrough. Note so a reviewer
  doesn't flag it as missing.
- **R3 (B4 out of scope):** `stroke_width`->checker wiring is tied to the cascade/renderer (P2b).
  P1's routed-line test uses the SAME fixed `pair_half_width` stand-in the frozen checker uses,
  so it introduces no new stroke-width honesty gap. Explicitly excluded from P1.
- **R4 (`rules` not applied in P1):** the preset carries a `rules` cascade for forward-compat but
  the matplotlib path can't consume arbitrary CSS-like rules; P1 applies only
  `layout_defaults`/`palette`/`connector_colors`/`default_color`. Documented, not silent — full
  application is P2b.
- **R5 (float exactness):** round-trip coord equality relies on `json` preserving Python float
  repr (it does, via `repr`-based float encoding). If any coord is produced as a numpy float
  (some engines), cast to `float` in `document_from_layout` so `json` serializes it and `==`
  holds. Verify with the pseudoknot round-trip test.
- **R6 (preset registry):** "style_preset by name" needs a name->preset lookup. P1 registry =
  just `{"default": default_preset()}`; a path or inline dict covers everything else. Don't
  build a plugin system.

---

## Effort estimate
~3-4 days (matches the vetted P1 sizing): style.py + document.py schema ~1d; validate.py (B1) +
document_render bridge ~1d; draw.py B2 + kwargs/flags rework ~0.5d; tests + B1 corpus
measurement + coverage ~1-1.5d.
