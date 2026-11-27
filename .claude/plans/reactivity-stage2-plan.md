# Stage 2 — Reactivity data loader (DMS / SHAPE) + Stylize "Data / SHAPE overlay"

> # REV 2 — AUTHORITATIVE. Overrides anything below that conflicts.
> plan-critic returned REVISE with 5 blocking issues; the user answered the 2 judgment calls.
> **The whole point of this feature is that reactivity data can NEVER land on the wrong
> residue. A silent one-residue shift is a SCIENTIFIC bug — a published figure that is wrong
> and looks fine. Every rule below exists to make that impossible.**
>
> ## USER DECISIONS
> - **U1. Ambiguous index base + no sequence column → REFUSE.** Do not guess, do not
>   "assume 1-based and warn". Raise with a message telling the user to re-load stating the
>   base explicitly (`base=0` / `base=1`; a dropdown in the GUI, a flag in the CLI).
> - **U2. ShapeMapper2 reactivity column = `Reactivity_profile` (RAW).** NOT `Norm_profile`.
>   This is a deliberate departure from the common default — do NOT "helpfully" prefer the
>   normalized column. Priority order must put `Reactivity_profile` first.
>
> ## BLOCKING FIXES (plan-critic)
> **B1. Base inference by FEASIBILITY EXCLUSION against the structure length N — not by
> `min == 0 or 1`.** The old rule silently shifts a 0-based file whose first datum is at index 1
> (residue 0 unprobed): `min == 1` → read as 1-based → every value off by one, no warning, and
> `align_to_structure` still "passes". Replace with:
> - 1-based is feasible iff `min >= 1 and max <= N`; 0-based is feasible iff `min >= 0 and max <= N-1`.
> - `max == N` PROVES 1-based (0-based impossible). `min == 0` PROVES 0-based.
> - Exactly one feasible base → use it, no warning.
> - Both feasible + a letter column + a known structure sequence → the sequence cross-check
>   picks the unique matching base; **refuse if both bases match or neither does**.
> - Both feasible + NO letter column → **REFUSE** (U1).
>
> **B2. Invalidate reactivity in the MODEL, not in GUI handlers.** `MainWindow._open_document`
> calls `model._adopt_document(doc)`, which mutates the EXISTING model in place with a new
> `ss`/`seq`/**length** — a `clear_reactivity()` hung off `_on_layout_done` never runs there, so
> stale values ride onto a different structure. Undo/redo across an adopt does the same. So:
> clear reactivity inside `_adopt_document` (and any path that reassigns `self._ss`), **AND**
> make the overlay accessor return `None` whenever `len(reactivity) != len(self._x)`. A
> GUI-handler-only invalidation is one forgotten call away from the bug this feature prevents.
>
> **B3. TAKE the length check in `Colorer.get_rgb_colors` — the plan was wrong to skip it.**
> It currently never checks `len(data.vals) == len(seq)`, so a SHORT `data.vals` silently colors
> only the first k residues (a live bug today, affecting the CLI's `-data_str` and saved
> `DataIntent` documents). plan-critic verified every existing test that feeds a `Data` into it
> is full-length, so a one-line `if len(data.vals) != len(seq): raise ValueError(...)` is safe
> and closes this bug class for EVERY caller, not just the two that route through
> `align_to_structure`.
>
> **B4. `-data_str` is an unguarded third path** (a 12-value string on a 13-nt structure silently
> colors 1..12). B3 fixes it automatically — verify it does.
>
> **B5. Pin the sniffer rules that decide alignment:**
> - Header matching: write the alias table against the REAL ShapeMapper headers
>   (`Reactivity_profile`, `Norm_profile`, `Std_err`, `HQ_profile`, `Norm_stderr`, `Nucleotide`,
>   `Sequence`). State exact-after-normalization vs substring explicitly (substring makes `err`
>   hit three columns — so don't use naive substring). Reactivity priority = U2.
> - "Counter column" := all-integer, no missing, **strictly increasing**. That alone excludes a
>   `(value, stderr)` column and keeps sparse/offset index subsets (27, 31, 35, …) legal. Drop
>   the contradictory "min is 0 or 1" clause.
> - 3+ columns where a column is neither letter-like nor numeric → REFUSE.
> - A 1-column file with a header row must still run header detection (else `float("reactivity")`
>   explodes). A 1-column file that is really a bare strictly-increasing index list → warn.
>
> ## HONESTY REQUIREMENTS
> - Plain `.shape`, bare CSV, and any structure loaded with no sequence have **no cross-check at
>   all**. Say so out loud: module docstring, GUI status line, CLI stderr. Do NOT claim "the CLI
>   gets the same validation as the GUI" — `-seq` is optional in `draw.py`, so the seq is often
>   `None`.
> - The cross-check can pass under BOTH bases on low-complexity sequences (poly-A). Confirm over
>   the full covered span and report WHICH base was confirmed.
> - `matplotlib.colormaps[name]` raises `KeyError` on a bad name — wrap it so `-data_palette Redz`
>   gives a `ValueError` naming the valid palettes. `Data.palette` must still accept a callable
>   (`document_render` passes one) before deleting its workaround.
> - Drop `scene()["reactivity"]` unless you can name its consumer (leanness).
>
> Handoff file for `py-coder`. Self-contained: everything you need is here.
> Read `~/.claude/standards/python-style.md` before starting.
> **Do NOT build dual markers (●SHAPE + ◆DMS).** The user explicitly rejected them.
> **The LOADER is the feature.** One dataset at a time. No named tracks.

## Goal

One liberal, sniffing reactivity loader (`rna_draw/reactivity/`) shared by the CLI and the
desktop editor, plus a "Data / SHAPE overlay" section in the Stylize panel — with hard,
tested guarantees that a value is **never** attached to the wrong nucleotide.

---

## Non-negotiable scientific contract (state these in the module docstring, test them hard)

Misaligning reactivity onto the wrong residue is a correctness bug, not a UX papercut.
The loader makes four guarantees:

- **G1 — explicit index or exact length.** A value reaches residue *i* only via an explicit
  index column, or (for legacy 1-column files) by line order **with an exact length check
  against the structure**. There is no third path.
- **G2 — no silent re-basing.** 0- vs 1-based is inferred conservatively and recorded. If it
  is ambiguous, we warn. If the chosen base does not fit the structure, we **raise** and say
  "these indices fit a 0-based reading; re-load with `base=0`" — we never shift to make it fit.
- **G3 — refuse, don't guess.** Out-of-range indices, duplicate indices, all-missing data,
  length mismatch on implicit-index files, or a sequence-column disagreement all **raise**.
  Nothing is truncated, padded, dropped, or reordered to force a fit.
- **G4 — missing is `None`.** Never `-999`, never `NaN` leaking into a colormap. A missing
  residue gets the default fill, never a color derived from a sentinel.

---

## Design

### New package `rna_draw/reactivity/` (pure stdlib; no matplotlib, no Qt)

| Module | ~Lines | Scope |
|---|---|---|
| `__init__.py` | ~25 | Public API re-export only |
| `model.py` | ~120 | `ReactivityData`, `ColumnSpec`, `Alignment`, error types, missing-token table |
| `sniff.py` | ~230 | Delimiter / header / column-role / base detection. No file I/O. |
| `loader.py` | ~200 | `load_reactivity`, `parse_reactivity`, `align_to_structure` |

#### `model.py`

```python
class ReactivityError(ValueError):        # base; ValueError keeps CLI/back-compat behavior
class ReactivityParseError(ReactivityError):      # the file cannot be understood
class ReactivityAlignmentError(ReactivityError):  # the file does not fit THIS structure

@dataclass(frozen=True)
class ColumnSpec:
    """User override for genuinely ambiguous files. Columns are 0-based ints OR header names."""
    index: int | str | None = None
    value: int | str | None = None
    error: int | str | None = None
    seq:   int | str | None = None
    delimiter: str | None = None      # None = sniff; else "\t" "," ";" or "whitespace"
    has_header: bool | None = None    # None = sniff
    base: int | None = None           # 0 or 1; None = infer

@dataclass(frozen=True)
class ReactivityData:
    """Sparse, structure-agnostic reactivity. Indices are ALWAYS 0-based here."""
    values: dict[int, float | None]   # 0-based residue -> value, or None (missing)
    errors: dict[int, float]          # 0-based -> stderr; empty when the file has none
    resolved: ColumnSpec              # what the sniffer decided (provenance for the UI)
    source: str                       # path or "<string>"
    implicit_index: bool              # True only for 1-column legacy files (line order)
    warnings: list[str]
    # helpers: defined_count() -> int ; span() -> tuple[int, int] ; value_range() -> (min,max)

@dataclass(frozen=True)
class Alignment:
    values: list[float | None]        # dense, len == structure length; None = no data
    warnings: list[str]
```

`MISSING_TOKENS` (case-insensitive, after `.strip()`):
`"" "na" "n/a" "nan" "none" "null" "." "-" "?" "-999" "-999.0"`.
Plus the numeric rule: a parsed float that is NaN, or **exactly** `-999.0` / `-1e6`, is missing.
**Do not treat "very negative" as missing** — real background-subtracted reactivities go
negative and must be kept. Write that as a why-comment.

#### `sniff.py` — the algorithm, step by step

1. **Read & clean.** Decode UTF-8 (`errors="replace"`), split lines, drop trailing blanks.
   Drop comment lines starting with `#`, `//`, or `@` (remember how many, for error line numbers).
   A blank *line* is skipped; only an empty *field* means missing.
2. **Delimiter.** Over the first ≤20 data lines, try `"\t"`, `","`, `";"`, then whitespace
   (`re.split(r"\s+")`), in that priority order. Accept the first candidate that yields the
   **same field count ≥2 on ≥90% of the sample lines**. If no candidate yields ≥2 fields →
   **1-column file** (see 6a).
3. **Header.** The first row is a header iff it contains a field that is (a) non-numeric,
   (b) not a missing token, and (c) not a single nucleotide letter (`ACGUTN`, so a `.map`'s
   base column doesn't fake a header). Also unconditionally a header if any field
   normalizes to a known role name. `ColumnSpec.has_header` overrides.
4. **Roles from header names** (normalize: lowercase, strip non-alphanumerics):
   - `index`: `i n index position pos resnum res residue seqpos site ntnum basenum number`
   - `seq`  : `nucleotide base seq sequence nt residuetype` (note: "nucleotide" is the LETTER
     in ShapeMapper — it is a **seq** name, not an index name. Guard: if the column under a
     `seq` name parses as integers, re-classify it as `index`; ShapeMapper's `Nucleotide`
     column really is the residue NUMBER. Decide by content, not by name alone.)
   - `value`: priority-ordered — `reactivity` > `normprofile` (`norm_profile`) > `hqprofile` >
     `shape` / `dms` > `normalized` / `normreactivity` > `value` / `norm` / `data` / `profile` >
     `mutrate` / `mutationrate` / `subrate` / `ratio`
   - `error`: `stderr stderror std stdev error err normstderr hqstderr sem uncertainty`
     (must never win the `value` role)
   If **two columns tie at the same value-priority** → `ReactivityParseError` naming both and
   telling the user to pass `ColumnSpec(value=...)`.
5. **Column content classification** (headerless, and to confirm named columns):
   - *counter column*: every field parses as an integer, none missing, strictly increasing,
     and `min` is `0` or `1` **or** the column is strictly increasing by 1 (an offset counter,
     e.g. a file that starts at residue 27).
   - *letter column*: every field is one of `ACGUTN` (case-insensitive).
   - *numeric column*: every field is a float or a missing token.
6. **Headerless role inference by shape** — refuse, don't guess:
   - **6a. 1 column** → legacy bare-value file: `implicit_index=True`, values in line order.
     This is byte-for-byte the current `Data(data_file=...)` behavior; back-compat lives here.
   - **6b. 2 columns** → `(index, value)` **iff** col0 is a counter column. Otherwise (e.g. a
     bare `(value, stderr)` table) → `ReactivityParseError`: *"cannot tell which column is the
     residue index; pass ColumnSpec(index=..., value=...)"*. **Do not fall back to
     (value, error) — that is the classic misalignment trap.** This is the answer to the
     "lone 2-column file" question: a counter-shaped first column decides it; anything else refuses.
   - **6c. 3+ columns** → col0 must be a counter (else refuse). Any letter column → `seq`.
     Of the remaining numeric columns: first → `value`, second → `error`. If **more than two**
     unnamed numeric columns remain → refuse, echo the first 3 lines of the file, ask for
     `ColumnSpec(value=...)`. (`.map` = index, reactivity, stderr, nt → covered.)
7. **Base (0 vs 1).** `ColumnSpec.base` overrides. Else, from the index column:
   `min == 0` → 0-based; `min == 1` → 1-based; `min > 1` → **1-based** (the universal RNA
   convention: `.shape`, `.map`, ShapeMapper, DREEM are all 1-based) **plus a recorded warning**
   ("index starts at 27; assuming 1-based — pass base=0 if that is wrong"). The final confirm
   happens in `align_to_structure`, which raises rather than re-bases (G2).
   Internally, `ReactivityData.values` is **always 0-based** after conversion.
8. **Value parsing.** Missing token → `None`. Otherwise `float()`; a field that is neither →
   `ReactivityParseError` with the **original file line number** and the offending text.
9. **Duplicate indices** → `ReactivityParseError` listing the first 5. Always. No dedupe.
10. **Sparse / non-contiguous indices are legal** (a partial probe). Gaps become `None` at
    alignment; a warning records the coverage.

#### `loader.py` — public API

```python
def load_reactivity(path: str | Path, *, columns: ColumnSpec | None = None) -> ReactivityData
def parse_reactivity(text: str, *, columns: ColumnSpec | None = None,
                     source: str = "<string>") -> ReactivityData
def align_to_structure(data: ReactivityData, length: int, *,
                       seq: str | None = None) -> Alignment
```

**Deviation from the task spec, deliberately:** the spec sketched
`load_reactivity(path, *, index_col=None, value_col=None, ...)`. That is 7+ parameters, over
the ≤4 budget in the style standard, so the overrides are grouped into the `ColumnSpec`
dataclass (the standard's own prescribed remedy). `ColumnSpec` *is* the column-mapping override.

`align_to_structure` — the validation gate. **Raises `ReactivityAlignmentError`** on:
- any 0-based index `< 0` or `>= length` → *"reactivity index 78 (file line 79) is past the
  last residue; structure length is 71"*. If the indices **would** fit under the other base,
  the message says so explicitly (*"these indices fit a 0-based reading; re-load with base=0"*).
- `implicit_index` data whose value count `!= length` → *"file has 68 values, structure has 71
  residues"*. **This is an error, not a warning** — positional alignment at the wrong length is
  exactly the misalignment bug.
- every value missing → *"all reactivity values are missing (-999/NA); nothing to color"*.
- **sequence cross-check** (the strongest off-by-one detector): when the file has a `seq`
  column **and** a structure `seq` is supplied, compare letters at every aligned index
  (T≡U, skip `N` and blanks). Any mismatch → raise, naming the first 3
  (*"file says A at residue 12, structure has G"*), and if the letters match perfectly under
  the other base, say that in the message.

Non-fatal, returned in `Alignment.warnings` (surfaced, never swallowed):
- partial coverage (*"reactivity covers 60/71 residues; the rest are uncoloured"*)
- the base-ambiguity warning from step 7
- ≥50% of covered residues missing

### Bridge into the existing colorer (small, additive, back-compat)

`rna_draw/data.py` (41 lines today → ~110):
- `Data.__init__` keeps its **positional signature unchanged**
  (`data_str, data_file, palette, vmin, vmax, ignore_restype`) — `draw.py` and
  `document_render.py` call it positionally. Do not reorder.
- new `@classmethod Data.from_values(vals: list[float | None], *, palette=None, vmin=None,
  vmax=None, ignore_restype=None) -> Data` — the reactivity entry point.
- `min`/`max` computed over **non-missing** values only; raise `ValueError` if none.
- **In-scope bugfix:** `palette` accepts a colormap *name* (resolve via
  `matplotlib.colormaps[name]`, not the deprecated `cm.get_cmap`) as well as a callable, and
  `vmin`/`vmax` are coerced with `float()`. The CLI's `-data_palette`/`-data_vmin` currently
  pass argparse **strings** straight into `Normalize`/`palette(...)` and crash;
  `document_render._data_from_intent` has a comment admitting the workaround. Fix it here and
  simplify that workaround away (leanness: delete the comment + redundant `get_cmap` call).
- `data_file`/`data_str` paths reuse the reactivity missing-token parser so `NA` in a bare
  file no longer explodes.

`rna_draw/colorer.py`:
- `color_by_data(data, missing_color=None)` — a `None` value yields `missing_color`
  (default `COLORS["e"]`). Additive; existing `color_by_data(data)` calls unchanged.
- `Colorer.get_rgb_colors` passes `self.default_color` as `missing_color`.
- **Do not** add a length check inside `Colorer` (risk to the 1503 existing tests); length is
  enforced in `align_to_structure`, which both frontends go through.

### CLI wiring (`rna_draw/draw.py`)

Only `_get_data_from_args` and the parser change:
- `-data_file` → `load_reactivity(path, columns=<from new flags>)` →
  `align_to_structure(len(args.ss), seq=args.seq)` → `Data.from_values(...)`.
  `args.ss` is always present on this path, so **the CLI gets the same validation as the GUI**.
- New optional flags (additive, all default `None`): `-data_index_col`, `-data_value_col`,
  `-data_error_col`, `-data_delimiter`, `-data_base`. They build the `ColumnSpec`.
- `-data_str`, `-data_palette`, `-data_vmin`, `-data_vmax`, `-data_ignore_restype`: **semantics
  unchanged** (`-data_str` stays `;`-separated, now also accepting `NA`/`-999` as missing).
- Back-compat: a bare-float-per-line file is loader case 6a → identical values to today, plus a
  length check it previously lacked.
- `Alignment.warnings` → `warnings.warn(...)`. `ReactivityError` is a `ValueError`; let it
  propagate (loud and clear). Extract a `_columns_from_args(args) -> ColumnSpec | None` helper
  to keep `_get_data_from_args` under 30 lines.

### GUI wiring

**Model — new mixin `rna_draw/gui/model/reactivity.py` (~120 lines)** (the package is already
mixin-shaped; `style.py` is 327 lines, do not grow it):
```python
class ReactivityMixin:
    def load_reactivity_file(self, path: str, columns: ColumnSpec | None = None) -> str
        # parse -> align to len(self._x) with self._seq -> store dense values.
        # Raises ReactivityError; on raise NOTHING is mutated (all-or-nothing).
        # Returns a note string (joined warnings, "" when clean).
    def clear_reactivity(self) -> None
    @property reactivity_summary(self) -> dict | None   # {source, covered, total, vmin, vmax}
    def _overlay_data(self) -> Data | None              # built from view keys; None when off
```
New `EditorModel.__init__` state (in `core.py`): `_reactivity: list[float | None] | None = None`,
`_reactivity_source: str = ""`. Add both to the `ModelState` Protocol in `_typing.py` (mypy
mixin pattern) and to `HistoryMixin._capture_state`/restore **only if** the existing capture
enumerates fields explicitly — reactivity is data, not geometry; simplest correct choice is to
leave it OUT of undo/redo (an undo must not silently drop the user's loaded data). State that.

`style.py::_recompute_colors` gains **one branch**, delegated so the function stays ≤30 lines
and complexity ≤10:
```python
data = self._overlay_data()          # from ReactivityMixin
render_type = None if data is not None else RENDER_TYPES.get(view["render_type"])
# colorer raises if BOTH render_type and data are set -> overlay WINS; say so in the panel.
```
`DEFAULT_VIEW` (in `style.py`) gains: `"data_overlay": False`, `"data_vmin": None`,
`"data_vmax": None` (None = auto from the data), `"data_ignore_restype": ""` (e.g. `"GU"`).
These round-trip through `preset.extra["view"]` → `.rnastyle.json` for free. The **values
themselves are not style** — they live on the model and are *not* persisted this stage
(see Non-goals).

`core.py::scene()` gains an optional block (absent when no data → Jupyter payload unchanged):
```python
data["reactivity"] = {"values": [...], "overlay": bool, "vmin":…, "vmax":…,
                      "palette":…, "covered": n, "total": N, "source": str}
```

**Panel — new module `rna_draw/gui/desktop/data_overlay.py` (~190 lines)**.
`style_panel.py` is already 557 lines and `main_window.py` 1033 — do **not** grow them. Follow
the existing injection pattern used by "Selection styling" and "Numbering": build a
`CollapsibleSection` and inject with `StylePanel.add_section_bottom(...)`.

`DataOverlaySection(QtWidgets.QWidget)`, matching the mockup's `stylize` "Data / SHAPE overlay"
group (`.claude/mockups/modes_interactive.html`, line 182: Overlay toggle + gradient + "vmin
0.0  vmax 1.0 · legend"):
- `Load…` button → `QFileDialog` (`"Reactivity data (*.shape *.map *.txt *.csv *.tsv *.dat);;All files (*)"`) → emits `loadRequested(str path)`
- a status line: filename + `"60/71 residues covered"`, or `"no data loaded"`
- `Overlay` checkbox — **disabled until data loads**
- `Palette` combo — reuse the existing `_DATA_PALETTES` list from `style_panel.py` (import it; do not copy)
- `vmin` / `vmax` double spin boxes + an `Auto` checkbox (auto → `None` → data min/max)
- `Ignore G/U (DMS)` checkbox → writes `"GU"` / `""` into `data_ignore_restype`
- `GradientBar(QtWidgets.QWidget)`: paints the chosen colormap sampled at 64 stops into a
  `QLinearGradient`, with vmin/vmax end labels — the legend.
- Signals: `loadRequested(str)`, `viewChanged(dict)` (the data-view band).

`StylePanel` gets exactly one new public method (~6 lines, reuses `_set_view`):
```python
def set_view_values(self, band: dict) -> None:
    """Bulk-update view extras from an injected section, then emit visualChanged."""
```
`MainWindow._build_data_overlay_section()` (~35 lines, called from `_build_stylize_page`) wires:
- `viewChanged` → `panel.set_view_values(band)` (existing `visualChanged` → `set_style` →
  `_recompute_colors` path repaints; **no new signal plumbing**)
- `loadRequested` → `_on_load_reactivity(path)`:
  ```
  try: note = self._model.load_reactivity_file(path)
  except ReactivityError as exc:
      QMessageBox.warning(self, "Could not load reactivity data", str(exc)); return   # nothing loaded
  enable overlay toggle; set data_overlay=True; refresh section status + legend;
  self._model.set_style(panel.preset()); self._view.restyle();
  statusBar().showMessage(note or f"Loaded {n}/{N} residues", 8000)
  ```
- **Mismatch with the current structure = a dialog and no state change.** Never a partial load.
- **Structure change invalidates the data:** in `_on_layout_done` (and the Build-page redraw
  path), call `model.clear_reactivity()`, reset the section to "no data loaded", and status-bar
  *"reactivity overlay cleared (structure changed)"*. Overlaying stale data on a new structure
  is the same misalignment bug by another door.

---

## Style notes

- `sniff.py` is the complexity hot spot. Keep every detector its own named predicate
  (`_is_counter_column`, `_is_letter_column`, `_looks_like_header`, `_role_for_name`,
  `_infer_roles_headerless`, `_infer_base`) — none should exceed ~25 lines or complexity 10.
  `_infer_roles_headerless` is the one most likely to bump the limit: dispatch on field count
  (1 / 2 / 3+) into three small helpers rather than one branching function.
- Public API params stay ≤4 by grouping overrides in `ColumnSpec` (see the deviation note).
- Error messages are part of the contract — they must name the file line, the residue, and the
  fix. Assert on their content in tests, not just on the exception type.
- Full type hints + Args/Returns/Raises docstrings everywhere. No module over 300 lines.

## Files

| File | Action | Lines Est. | What |
|---|---|---|---|
| `rna_draw/reactivity/__init__.py` | create | ~25 | public API |
| `rna_draw/reactivity/model.py` | create | ~120 | dataclasses, errors, missing tokens |
| `rna_draw/reactivity/sniff.py` | create | ~230 | delimiter/header/role/base detection |
| `rna_draw/reactivity/loader.py` | create | ~200 | load/parse/align + validation |
| `rna_draw/data.py` | edit | 41 → ~110 | `from_values`, None-safe min/max, palette-name fix |
| `rna_draw/colorer.py` | edit | +8 | `color_by_data(..., missing_color)` |
| `rna_draw/document_render.py` | edit | −8 | drop the now-redundant `get_cmap` workaround |
| `rna_draw/draw.py` | edit | +35 | `-data_file` via loader, column-override flags |
| `rna_draw/gui/model/reactivity.py` | create | ~120 | `ReactivityMixin` |
| `rna_draw/gui/model/core.py` | edit | +14 | state, mixin, scene `reactivity` block |
| `rna_draw/gui/model/style.py` | edit | +10 | `DEFAULT_VIEW` keys, overlay branch |
| `rna_draw/gui/model/_typing.py` | edit | +3 | new `ModelState` attrs |
| `rna_draw/gui/desktop/data_overlay.py` | create | ~190 | `DataOverlaySection` + `GradientBar` |
| `rna_draw/gui/desktop/style_panel.py` | edit | +8 | `set_view_values` |
| `rna_draw/gui/desktop/main_window.py` | edit | +45 | section injection, load handler, invalidate-on-redraw |
| `tests/resources/reactivity/*` | create | ~13 files | the fixture corpus (below) |
| `tests/test_reactivity_loader.py` | create | ~250 | sniffing + parse + refusal |
| `tests/test_reactivity_align.py` | create | ~200 | validation, `Data`/colorer bridge, CLI |
| `tests/test_reactivity_gui.py` | create | ~140 | offscreen panel + model overlay |

## Fixture corpus (`tests/resources/reactivity/`) — small, ~20 residues each

| File | Shape | Must |
|---|---|---|
| `example.shape` | 2-col tab, 1-based, `-999` holes | parse; holes → `None` |
| `example.map` | 4-col: idx, reactivity, stderr, nt | parse; errors kept; seq cross-check passes |
| `shapemapper_profile.txt` | header (`Nucleotide Sequence … Norm_profile Norm_stderr`), tab, `nan`/blank | roles from names; `Nucleotide` → index (integer content) |
| `dreem.csv` | header, comma (`position,base,mut_rate`) | role priority picks `mut_rate` |
| `headerless_ws.txt` | whitespace, 3 cols | idx/value/error by shape |
| `holes_na.tsv` | `NA`, `N/A`, blank, `nan` | all → `None` |
| `zero_based.csv` | idx `0…N-1` | base=0 inferred |
| `one_based.csv` | idx `1…N` | base=1 inferred |
| `offset_start.shape` | idx starts at 27 | 1-based assumed **+ warning recorded** |
| `too_long.shape` | idx past structure length | `ReactivityAlignmentError`, message names the residue |
| `dupes.shape` | duplicate index | `ReactivityParseError`, lists the dupes |
| `all_missing.shape` | every value `-999` | `ReactivityAlignmentError` |
| `seq_mismatch.map` | nt column off by one vs structure seq | **raises**, names the first mismatches, suggests the other base |
| `ambiguous_2col.txt` | 2 cols, col0 not a counter | **raises**; loads fine **with** `ColumnSpec(index=…, value=…)` |
| *(reuse)* `tests/resources/test_data_file.dat` | bare floats | legacy path identical; wrong length now raises |

## Steps

1. [ ] `reactivity/model.py` — dataclasses, error hierarchy, `MISSING_TOKENS`, `parse_value`.
   - Test: `test_reactivity_loader.py::test_missing_tokens` (incl. negative values are **kept**).
   - Verify: `mypy` clean.
2. [ ] `reactivity/sniff.py` — each detector as its own function.
   - Test: unit-test every detector on inline strings (delimiter, header, counter/letter column,
     role priority, base inference, tie → raise).
   - Verify: `ruff` complexity ≤10 on every function.
3. [ ] `reactivity/loader.py` — `parse_reactivity` / `load_reactivity`, wired to the sniffers.
   - Test: the whole corpus parses; the refusal fixtures raise with the right message text.
4. [ ] `align_to_structure` + the G1–G4 guarantees.
   - Test: out-of-range, dupes, all-missing, implicit-length mismatch, seq cross-check;
     assert the "would fit under the other base" hint fires.
5. [ ] `data.py` (`from_values`, None-safe min/max, palette-name/vmin coercion) + `colorer.py`
   `missing_color`; drop the `document_render` workaround.
   - Test: `tests/test_data.py` and `tests/test_colorer.py` stay green unchanged; new test —
     a `None` value gets the default fill, not a colormap color.
6. [ ] CLI: `_get_data_from_args` via the loader + `_columns_from_args`; new flags.
   - Test: bare-float file → same values as before; `.shape` file colors correctly;
     wrong-length file exits with a clear error; `-data_palette Reds` now works.
7. [ ] Model: `ReactivityMixin`, `core` state + scene block, `style` overlay branch, `_typing`.
   - Test: headless — load → fills change; overlay off → fills revert; overlay beats
     `render_type`; bad file raises and mutates nothing; `clear_reactivity` on structure change.
8. [ ] Desktop: `data_overlay.py` + `StylePanel.set_view_values` + `MainWindow` injection.
   - Test: offscreen — section exists in Stylize; toggle disabled until load; legend reflects
     vmin/vmax/palette; mismatched file → warning dialog, model untouched.
9. [ ] Full run: `ruff check --fix . && ruff format . && mypy rna_draw --ignore-missing-imports
   && pytest` — **all 1503 existing tests still green**, new modules ≥90% coverage.

## Constraints (re-stated for the coder)

- **Display-only.** Coloring never touches geometry. No coordinate is read or written by any
  of this. Do not import from `rna_draw.overlap*`, `rna_draw.layout`, or the frozen checker.
- No dual markers. One dataset. No track names.
- Every new module ≤300 lines; do not grow `style_panel.py` / `main_window.py` / `style.py`
  beyond a handful of lines each.
- `Data.__init__`'s positional argument order is load-bearing — do not reorder it.

## Non-goals (say no, cheaply)

- Persisting the loaded values into `.rnadoc.json` (`DataIntent` exists in
  `document_schema.py`, and `doc.extra` is free-form — a later stage can round-trip it).
  The overlay **settings** (palette/vmin/vmax/ignore) do persist, via `preset.extra["view"]`.
- Reactivity in undo/redo (an undo must not silently drop the user's loaded data).
- Multi-track / dual-marker rendering, SVG legend export, per-residue tooltips.

## Risks

- **Sniffer over-reach.** The temptation is to guess on ambiguous files. The plan's answer is
  to raise with an actionable message. If a real file the user cares about starts raising,
  the fix is a *named role* or a `ColumnSpec`, never a silent heuristic.
- **ShapeMapper's `Nucleotide` column** is the residue NUMBER while everywhere else
  "nucleotide" means a letter. Classify by content, not by name — this is the one place a
  name-only rule would silently mis-map.
- **The 1503-test wall.** The `colorer`/`Data` changes are additive; the only real exposure is
  the `data_file` length check. If an existing test feeds a bare file whose length ≠ structure,
  keep the check in `align_to_structure` (loader path) only and report it — do not weaken it.
- `matplotlib.cm.get_cmap` still exists at 3.10.7 but is deprecated; use
  `matplotlib.colormaps[name]` in new code.
- The mockup's legend is a static gradient; a real colormap gradient needs 64 sampled stops in
  `GradientBar.paintEvent` — keep that method small and pure.
