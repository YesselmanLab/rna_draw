# Stylize redesign — APPROVED SPEC (user signed off on the mockup, 2026-07-14)

Mockup (authoritative, interactive): `.claude/mockups/stylize_redesign.html`
Artifact: https://claude.ai/code/artifact/fd9391e9-4aa6-4119-86d3-67902ebaed33

The user's words: *"the menus have gotten kind of insane"*, *"I don't like the different toggling
selection mode — that doesn't make sense and it's not intuitive"*, *"we want one unified selection
and then do different things based on what's selected"*, and on the highlight: *"a teal highlight
around it ... so you can still see what's inside the circle ... this will allow you to see when you
make a change."* Then, on the mockup: **"yea this is better."**

This spec covers STYLIZE ONLY. Arrange and Build keep their own interaction models.

---

## 1. Ring highlight (replaces the fill tint)

**Problem:** selection currently FILLS the disk teal, which hides the fill color and the letter —
i.e. it hides the exact thing you are editing. You cannot see the color you just applied.

- **Spheres:** selection = a teal **ring** stroked just outside the disk. The fill is untouched.
- **Letters:** there is no disk to ring, so ring the letter's **circular footprint** (same geometry,
  no fill) — the letter keeps its own color and stays readable.
- **Overlap becomes an OUTER RED HALO**, not a fill tint. This is not cosmetic: today selection and
  overlap both write the fill, so one hides the other. As a ring + a halo they **compose**, and a
  residue that is both selected and overlapping shows both. The never-silent-overlap signal gets
  MORE visible, not less.
- Selected PAIR: ring both partners AND draw the rung teal + thicker (this already exists as
  `_rung_color`).

## 2. Unified selection — DELETE the scope combo

**Delete** the "Click selects: Residue | Helix | Motif" combo from Stylize. It is modal: it makes
the user pre-declare intent before pointing at anything, and the same click means different things
depending on hidden state set minutes ago.

**Replace with click-then-adjust:**
- **Click a base** → selects that RESIDUE.
- **Click the same thing again** → WIDENS the scope: residue → its helix (or its loop) → all.
- **Click a pair rung** → selects that PAIR (both partners highlight).
- **Click empty space** → deselect.
- **Shift-click** → ADD to the selection (multi-select).
- **Drag on empty** → box select.

**The scope BREADCRUMB replaces the combo.** After a click, the contextual card shows e.g.
`Residue 20 › Junction › All` — the current scope emphasized; click a chip to jump scope directly.
The breadcrumb is BUILT FROM WHAT WAS ACTUALLY CLICKED: a `Pair` chip appears only if that residue
is paired; a `Helix` chip only if it is in a helix. It can never offer a scope that does not exist
at that point.

**MULTI-SELECT IS REQUIRED** (user: *"make sure you can click multiple times and add the
selection"*). Shift-click ADDS; shift-clicking an already-selected base REMOVES it. A multi
selection has kind `"multi"` and no breadcrumb (a hand-picked set has no single scope path); its
contextual card offers ONLY the verbs that apply to every member (fill, highlight).

**Plain click REPLACES (does not add).** Two concrete reasons, not just convention:
1. Additive-by-default means a stray click SILENTLY GROWS the selection instead of moving it, so
   the most common correction ("no, I meant *that* one") always costs a detour to empty space.
2. It leaves **widening nowhere to live**: if a second click on the same base must mean REMOVE (so
   a mis-add is undoable), it cannot also mean WIDEN — so residue → helix → all escalation dies and
   we would need another scope control, i.e. the dropdown we just deleted.
Both modes are demoable in the mockup (the "Multi-select" toggle). If the user ultimately prefers
every-click-adds, then scope-widening must move ENTIRELY onto the breadcrumb chips.

## 3. Contextual actions — driven by WHAT is selected

"Selection styling" **stops being a panel section**; it becomes the contextual card at the top of
the panel, whose contents change with the selection:

| Selected | Controls offered |
|---|---|
| Residue(s) | Fill, letter color / show-letter, size, highlight halo, number it |
| **Pair** | **The symbol picker** (`Large` · `−/=` · `○` · `LW…`), rung color, rung width |
| Helix | Color all its residues, symbol for ALL its pairs at once, highlight, (label later) |
| Loop / junction | Color all, highlight, (label later) |
| Multi / mixed | The common verbs only (fill, highlight) |
| Nothing | Card shows an empty state; the panel's global defaults are what you edit |

**A selected pair gets a SYMBOL, never a re-pairing.** Making or breaking a pair changes the
MOLECULE → that is Build. Changing its symbol is presentation → that is Stylize. The user raised
this doubt themselves and this is the resolution. This is also the natural home for the LW picker.

**Where the card lives:** pinned at the TOP OF THE LEFT PANEL — always in the same place, never
occludes the drawing, room to grow. The existing floating popover SHRINKS to 3 quick chips
(color · highlight · clear) at the selection. Full controls in the panel; fast ones under the cursor.

## 4. Menu — 10 flat accordions → 3 pinned + 4 folded + Advanced

**Pinned (always visible, no accordion):**
1. **Selection** — the contextual card above (only when something is selected)
2. **Render** — a big `Spheres | Letters` segmented control ("the beautiful buttons going back and
   forth") + Show spheres / Show letters toggles
3. **Color by** — `None | Base | Paired | Data` segmented. Choosing **Data** unfolds the SHAPE/DMS
   loader inline (Load…, palette, clamp) instead of it being a permanent section.

**Folded (collapsed by default):** Nucleotides · Base pairs · Backbone & numbering · Canvas

**▸ Advanced:** export DPI/scale, data clamp, ignore G/U, presets (Reset / Load / Save)

Sections deleted or absorbed: "Selection styling" (→ contextual card), "Letters" (→ Render),
"Color scheme" (→ Color by), "Data / SHAPE overlay" (→ under Color by = Data), "Numbering"
(→ Backbone & numbering).

---

## Constraints
- STYLIZE ONLY. Do not change Arrange's or Build's interaction model or panels.
- Display-only: none of this moves geometry. Do NOT touch the frozen overlap checker.
- The LW/base-pair work (`gui/model/basepair.py`, `pairs.py`, `desktop/pair_symbols.py`,
  `select_pair`, `allow_pair_select`, the rung hit-test) is the FOUNDATION this builds on — reuse
  it, do not duplicate it.
- Mode-gating lesson still applies: any new gate needs a REAL mouse-event test that fails if the
  gate is deleted. Proxy tests (asserting a flag was copied onto EditorOptions) are worthless —
  a review mutation-proved that.
- The ring/halo change is a RENDER change with wide test blast radius (many tests assert the teal
  FILL on a selected nt). Expect to update them, and assert on the new invariant: **a selected
  residue's FILL is unchanged from its unselected fill** (that is the whole point).
