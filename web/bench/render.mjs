// Rendering tests of the built app in headless Chromium, on real pixels:
// every structure × coloring × style × theme, fitted and zoomed in, must show
// each nucleotide in its color, inside the canvas, with a matching legend;
// then zoom, pan, hover, resize, file loading and bad input.
// Usage: npm run build && npm run test:render [-- <screenshot dir>]
import { mkdir, readFile, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { click, colorBy, draw, examples, frames, openApp, openSheet, setTool, withTool } from "./harness.mjs";

/** `node bench/render.mjs edit` runs only the interaction and editing checks; `tour` only the help's tour. */
const ONLY_EDITING = process.argv[2] === "edit", ONLY_TOUR = process.argv[2] === "tour";
const SHOTS = (!ONLY_EDITING && !ONLY_TOUR && process.argv[2]) || join(tmpdir(), "rna-draw-render");
const MODES = ["Base", "Pairing", "Element", "Position", "Data", "Plain"];
const STYLES = ["Disks", "Rings", "Letters", "Trace"];
const STRUCTURES = [
  ...examples.map((e) => ({ label: e.label, text: [e.sequence, e.structure].filter(Boolean).join("\n") })),
  { label: "Hairpin, no sequence", text: "((((((....))))))" },
  { label: "Three-way junction", text: "GGAACGAAACGAACGAAACGAACC\n((..((...))..((...))..))" },
  { label: "Kissing hairpins", text: "((((.[[[.))))....((((.]]].))))" },
  { label: "Unpaired strand", text: ".".repeat(30) },
  { label: "Two nucleotides", text: "AU\n.." },
];

let checks = 0;
let sampled = 0; // nucleotides whose on-screen color was compared
const failures = [];
const expect = (ok, what) => {
  checks++;
  if (!ok) failures.push(what);
};

/** Runs in the page: compares the canvas pixels with what the app says is on screen. */
function inspect() {
  const { drawing: d, view: v, coloring, style: chosen, lod, width, height, dark } = window.rnaDraw;
  const canvas = document.querySelector("canvas");
  const ratio = canvas.width / width;
  const image = canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data;
  const pixel = (sx, sy) => {
    const x = Math.floor(sx * ratio), y = Math.floor(sy * ratio);
    if (x < 0 || y < 0 || x >= canvas.width || y >= canvas.height) return null;
    const o = (y * canvas.width + x) * 4;
    return [image[o], image[o + 1], image[o + 2], image[o + 3]];
  };
  const rgb = (hex) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));
  const near = (p, hex, tolerance = 8) => p !== null && p[3] > 245 && rgb(hex).every((channel, k) => Math.abs(channel - p[k]) <= tolerance);
  const problems = [];
  const n = d.x.length, s = v.scale, R = d.nodeR * s;
  const X = (i) => d.x[i] * s + v.ox, Y = (i) => d.y[i] * s + v.oy;

  // Painted area: something is drawn, and nothing is cut off by the canvas edge.
  let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity, painted = 0;
  for (let y = 0; y < canvas.height; y += 2) {
    for (let x = 0; x < canvas.width; x += 2) {
      if (image[(y * canvas.width + x) * 4 + 3] > 40) {
        painted++;
        minX = Math.min(minX, x); maxX = Math.max(maxX, x); minY = Math.min(minY, y); maxY = Math.max(maxY, y);
      }
    }
  }
  if (!painted) problems.push("canvas is blank");

  // Each sampled nucleotide shows its palette color where nothing else can cover it.
  const lettered = d.sequence !== undefined && lod === 2 && R > 4.5;
  const style = chosen === "letters" && !lettered ? "disks" : chosen;
  const trace = lod === 0 || style === "trace";
  const ring = Math.max(1, 0.24 * R);
  const texts = lod === 2; // numbers and end labels may sit on a neighbor; such samples are skipped
  let sampled = 0, wrong = 0;
  const stride = Math.max(1, Math.floor(n / 400));
  for (let i = 0; i < n; i += stride) {
    const given = coloring.palette[coloring.index[i]];
    const color = style === "disks" && !trace ? given : window.rnaDraw.legible(given);
    let point;
    if (trace) {
      if (R * (lod === 0 ? 2.2 / d.nodeR : 0.9) < 3) continue; // a hairline: antialiased, no solid pixel
      point = [X(i), Y(i)];
    } else if (style === "disks") point = lod === 2 ? [X(i) - 0.78 * R, Y(i)] : [X(i), Y(i)];
    else if (style === "rings" && ring >= 2) point = [X(i) - (R - ring / 2), Y(i)];
    else continue;
    if (point[0] < 2 || point[1] < 2 || point[0] > width - 2 || point[1] > height - 2) continue;
    // Skip samples another nucleotide's shape (or its label, when labels show) could cover.
    let clear = true;
    const reach = (texts ? 3.6 : 1.15) * R;
    for (let j = 0; j < n && clear; j++) {
      if (j !== i && Math.hypot(X(j) - point[0], Y(j) - point[1]) < (trace ? 0.6 * R + 2 : reach)) clear = false;
    }
    if (!clear) continue;
    sampled++;
    if (!near(pixel(point[0], point[1]), color)) wrong++;
  }
  if (wrong) problems.push(`${wrong} of ${sampled} sampled nucleotides are not in their color`);

  // Rings and letters leave the canvas color inside the shape.
  const legend = [...document.querySelectorAll(".legend i")].map((i) => getComputedStyle(i).backgroundColor + getComputedStyle(i).backgroundImage);
  const hex = (color) => `rgb(${rgb(color).join(", ")})`;
  const want = coloring.legend.kind === "swatches"
    ? coloring.legend.items.map((item) => hex(item.color))
    : [hex(coloring.legend.colors[0]), ...(coloring.legend.missing ? [hex(coloring.legend.missing)] : [])];
  want.forEach((color, k) => {
    if (!legend[k]?.includes(color)) problems.push(`legend entry ${k} is not ${color}`);
  });
  if (legend.length !== want.length) problems.push(`legend has ${legend.length} entries, expected ${want.length}`);

  return {
    problems, sampled, lod, n, dark, painted,
    box: painted ? { minX: minX / ratio, minY: minY / ratio, maxX: maxX / ratio, maxY: maxY / ratio } : null,
    width, height, ratio, scale: s, pixelWidth: canvas.width, cssWidth: canvas.clientWidth,
  };
}

const state = (page) => page.evaluate(() => {
  const { view, lod, width, height, drawing } = window.rnaDraw;
  return { view, lod, width, height, n: drawing.x.length, x: [...drawing.x.slice(0, 50)], y: [...drawing.y.slice(0, 50)], nodeR: drawing.nodeR };
});

const choose = (page, setting, value) => withTool(page, "Move", () => page.locator(`#layout-${setting}`).selectOption(value));

/** Everything the editing checks read: screen positions of all nucleotides plus the selection and verdict. */
const editState = (page) => page.evaluate(() => {
  const { view, drawing, selected, kind, flagged, overlaps, canUndo } = window.rnaDraw;
  const sx = Array.from(drawing.x, (x) => x * view.scale + view.ox), sy = Array.from(drawing.y, (y) => y * view.scale + view.oy);
  const pivot = drawing.pivot ? [drawing.pivot[0] * view.scale + view.ox, drawing.pivot[1] * view.scale + view.oy] : null;
  return { view, sx, sy, pivot, pairMap: [...drawing.pairMap], reach: Math.max(drawing.nodeR * view.scale, 6), selected, kind, flagged, overlaps, canUndo };
});

/** A page point on bare canvas: well clear of every nucleotide and under no floating control. */
async function emptyPoint(page, st, box) {
  const clear = [];
  for (let y = 30; y < box.height - 30; y += 20) {
    for (let x = 30; x < box.width - 30; x += 20) {
      if (st.sx.every((px, i) => Math.hypot(px - x, st.sy[i] - y) > st.reach + 100)) clear.push([box.x + x, box.y + y]);
    }
  }
  const point = await page.evaluate((points) => points.find(([x, y]) => document.elementFromPoint(x, y)?.tagName === "CANVAS"), clear);
  if (!point) throw new Error("no empty point on the canvas");
  return point;
}

/** Selecting, rotating, moving, nudging and undoing in the real app, on the tRNA. */
async function editing(page) {
  await draw(page, STRUCTURES[0].text);
  await page.keyboard.press("f");
  await frames(page);
  const box = await page.locator("canvas").boundingBox();
  const at = (st, i) => [box.x + st.sx[i], box.y + st.sy[i]];
  const clickNt = async (i, options) => {
    await page.mouse.click(...at(await editState(page), i), options);
    await frames(page);
    return editState(page);
  };
  const press = async (key) => {
    await page.keyboard.press(key);
    await frames(page);
    return editState(page);
  };
  const dragTo = async (from, to) => {
    await page.mouse.move(...from);
    await page.mouse.down();
    await page.mouse.move(...to, { steps: 8 });
    await page.mouse.up();
    await frames(page);
    return editState(page);
  };
  const same = (a, b, tolerance = 1e-6) => a.sx.every((x, i) => Math.abs(x - b.sx[i]) < tolerance && Math.abs(a.sy[i] - b.sy[i]) < tolerance);
  const start = await editState(page);
  const paired = 29, partner = start.pairMap[paired];
  const loose = start.pairMap.findIndex((j, i) => j < 0 && i > 30 && i < 40);
  expect(partner >= 0 && loose >= 0, "the tRNA has the paired and unpaired nucleotides the checks use");

  // The structure sheet says what its text reads as.
  await openSheet(page);
  expect((await page.locator(".sheet .okline").textContent()).includes("76 nt · with sequence"), "the structure box says what it reads as");
  await press("Escape");
  expect((await page.locator(".sheet").count()) === 0, "Escape closes the structure sheet");

  // Select, the click ladder: nucleotide, its helix, everything, nothing.
  let st = await clickNt(paired);
  expect(st.kind === "residue" && st.selected.join() === String(paired), `first click selects the nucleotide (${st.kind}: ${st.selected})`);
  st = await clickNt(paired);
  expect(st.kind === "helix" && st.selected.includes(partner) && st.selected.length >= 4, `second click widens to the helix (${st.kind}: ${st.selected})`);
  const helix = st.selected;
  expect((await page.locator(".selbar .selection").textContent()).startsWith("Helix"), "the selection bar names the selection");
  st = await clickNt(paired);
  expect(st.kind === "all" && st.selected.length === start.sx.length, "third click selects everything");
  st = await clickNt(paired);
  expect(st.selected.length === 0, "fourth click clears the selection");
  st = await clickNt(loose);
  st = await clickNt(loose);
  expect(st.kind === "loop" && st.selected.includes(loose), `an unpaired nucleotide widens to its loop (${st.kind})`);
  await page.mouse.click(...(await emptyPoint(page, st, box)));
  await frames(page);
  expect((await editState(page)).selected.length === 0, "a click on empty canvas clears the selection");
  st = await clickNt(paired);
  await page.keyboard.down("Shift");
  st = await clickNt(loose);
  await page.keyboard.up("Shift");
  expect(st.selected.join() === [paired, loose].sort((a, b) => a - b).join(), `shift-click adds to the selection (${st.selected})`);
  st = await press("Escape");
  expect(st.selected.length === 0 && same(st, start), "Escape clears the selection and no click moved anything");
  expect(!st.canUndo, "selecting leaves nothing to undo");

  // The breadcrumb jumps between scopes.
  await clickNt(paired);
  await page.getByRole("group", { name: "Selection scope" }).getByRole("button", { name: "Helix" }).click();
  await frames(page);
  st = await editState(page);
  expect(st.kind === "helix" && st.selected.join() === helix.join(), "the Helix breadcrumb selects the helix");
  // Paint the selection: a color, a highlight and a pair symbol, each one undo step.
  const marks = () => page.evaluate(() => {
    const { drawing, coloring } = window.rnaDraw;
    return {
      fills: Array.from(coloring.index, (slot) => coloring.palette[slot]),
      highlights: drawing.highlights.map((group) => ({ color: group.color, indices: [...group.indices] })),
      symbols: drawing.pairs.filter((pair) => pair.symbol !== "line").map((pair) => `${pair.i}-${pair.j}:${pair.symbol}`),
    };
  });
  const plain = await marks();
  expect(plain.highlights.length === 0 && plain.symbols.length === 0, "a fresh drawing has no highlights or pair symbols");
  await click(page, "Color");
  await page.getByRole("button", { name: "Color #d55e00" }).click();
  await frames(page);
  let marked = await marks();
  expect(marked.fills.every((color, i) => (helix.includes(i) ? color === "#d55e00" : color === plain.fills[i])), "a color swatch fills exactly the selection");
  // The disk of a filled nucleotide, sampled off-center (clear of its letter and of its rim), shows the color.
  const diskColor = (i) => page.evaluate((i) => {
    const { drawing, view } = window.rnaDraw;
    const canvas = document.querySelector("canvas"), ratio = canvas.width / canvas.clientWidth;
    const reach = 0.6 * drawing.nodeR * view.scale;
    const x = Math.round((drawing.x[i] * view.scale + view.ox - reach) * ratio), y = Math.round((drawing.y[i] * view.scale + view.oy - reach) * ratio);
    return [...canvas.getContext("2d").getImageData(x, y, 1, 1).data.slice(0, 3)];
  }, i);
  const isColor = (rgb, hex) => rgb.every((channel, k) => Math.abs(channel - parseInt(hex.slice(1 + 2 * k, 3 + 2 * k), 16)) < 12);
  expect(isColor(await diskColor(paired), "#d55e00") && !isColor(await diskColor(loose), "#d55e00"), `the custom color is what is painted (${await diskColor(paired)})`);
  let shown = await page.evaluate(inspect);
  expect(shown.problems.length === 0, `the colored drawing paints cleanly: ${shown.problems.join("; ")}`);
  await click(page, "Highlight");
  await page.getByRole("button", { name: "Highlight #56b4e9" }).click();
  await frames(page);
  marked = await marks();
  expect(marked.highlights.length === 1 && marked.highlights[0].color === "#56b4e9" && marked.highlights[0].indices.join() === helix.join(), "a highlight swatch bands the selection");
  shown = await page.evaluate(inspect);
  expect(shown.problems.length === 0, `the highlighted drawing paints cleanly: ${shown.problems.join("; ")}`);
  expect(await page.getByLabel(/Pair symbol · 4 pairs/).count() === 1, "the pair-symbol picker counts the pairs in the selection");
  await page.locator("#pair-symbol").selectOption("ws_trans");
  await frames(page);
  marked = await marks();
  expect(marked.symbols.length === 4 && marked.symbols.every((symbol) => symbol.endsWith(":ws_trans")) && marked.symbols.includes(`${Math.min(paired, partner)}-${Math.max(paired, partner)}:ws_trans`), `the symbol goes on the selection's pairs (${marked.symbols})`);
  await page.waitForFunction(() => !document.querySelector(".busy"));
  await frames(page);
  const widened = await editState(page);
  expect(!same(widened, start) && (await marks()).symbols.length === 4, "adding a symbol widens the helices to make room for it");
  expect(widened.kind === "helix" && widened.selected.join() === helix.join(), "the helix stays selected through the widening");
  await press("Control+z");
  expect(same(await editState(page), start) && (await marks()).symbols.length === 0 && (await marks()).highlights.length === 1, "one undo takes back the symbol and the widening it brought, and nothing else");
  await page.getByRole("group", { name: "Highlight" }).getByRole("button", { name: "Clear" }).click();
  await click(page, "Color");
  await page.getByRole("group", { name: "Color", exact: true }).getByRole("button", { name: "Clear" }).click();
  await frames(page);
  marked = await marks();
  expect(marked.highlights.length === 0 && marked.fills.join() === plain.fills.join(), "Clear removes the highlight and the color");
  for (let k = 0; k < 4; k++) await press("Control+z");
  expect(!(await editState(page)).canUndo && (await marks()).fills.join() === plain.fills.join(), "undo steps back through every paint");
  await clickNt(paired);
  await clickNt(paired);
  st = await editState(page);
  // Layers: a setting changes what is painted, and a whole slider drag is one undo step.
  const inked = async () => (await page.evaluate(inspect)).painted;
  const layer = (name) => page.locator(".layers details").filter({ has: page.locator("summary", { hasText: name }) });
  await press("Escape");
  await page.mouse.move(5, 5); // off the canvas: no hover ring in the counts
  await frames(page);
  const full = await inked();
  await layer("Circles").locator("summary").click();
  const size = layer("Circles").locator('input[type="range"]');
  await size.evaluate((input) => {
    for (const value of [90, 80, 70]) { // a drag: several input events, then one change
      input.value = String(value);
      input.dispatchEvent(new Event("input", { bubbles: true }));
    }
    input.dispatchEvent(new Event("change", { bubbles: true }));
  });
  await frames(page);
  const small = await inked();
  expect((await layer("Circles").locator("output").textContent()) === "70%" && small < full, "dragging the size slider to 70% shrinks the circles");
  expect((await page.evaluate(inspect)).problems.length === 0, "the restyled drawing paints cleanly");
  await layer("Backbone").locator("summary").click();
  await page.getByLabel("Show backbone").uncheck();
  await frames(page);
  expect((await inked()) < small, "hiding the backbone paints less");
  await press("Control+z");
  expect((await inked()) === small && (await page.getByLabel("Show backbone").isChecked()), "undo brings the backbone back");
  await press("Control+z");
  expect((await layer("Circles").locator("output").textContent()) === "100%" && (await inked()) === full, "one more undo takes back the whole slider drag");
  await layer("Numbers").locator("summary").click();
  await page.getByLabel("Show numbers").uncheck();
  await frames(page);
  expect((await inked()) < full, "turning numbers off paints less");
  await press("Control+z");
  expect((await inked()) === full && !(await editState(page)).canUndo && (await page.getByLabel("Show numbers").isChecked()), "undo turns the numbers back on and restores the picture");
  await clickNt(paired);
  await clickNt(paired);
  st = await editState(page);
  const still = await dragTo(at(st, paired), at(st, paired).map((v) => v + 25));
  expect(same(still, start) && !still.canUndo, "the Select tool never moves anything");
  st = await press("ArrowRight");
  expect(same(st, start), "arrow keys do not nudge with the Select tool");
  await press("Escape");

  // Move and Rotate: a press on a loop nucleotide takes that nucleotide; a press on a helix selects it and the drag moves or rotates it.
  await setTool(page, "Move");
  st = await clickNt(loose);
  expect(st.kind === "residue" && st.selected.join() === String(loose), `Move on a loop nucleotide takes that nucleotide (${st.kind})`);
  await setTool(page, "Rotate");
  st = await clickNt(paired);
  const arm = st.selected;
  expect(st.kind === "helix" && st.pivot && arm[0] === Math.min(paired, partner) && arm.at(-1) === Math.max(paired, partner) && arm.length === Math.abs(partner - paired) + 1, `one click selects the helix arm from that pair inward (${arm})`);
  // Rotate: the grabbed nucleotide follows the pointer around the junction, rigidly.
  const grab = at(st, paired);
  const pivot = [box.x + st.pivot[0], box.y + st.pivot[1]];
  const turn = 0.3, radius = Math.hypot(grab[0] - pivot[0], grab[1] - pivot[1]), angle0 = Math.atan2(grab[1] - pivot[1], grab[0] - pivot[0]);
  const target = [pivot[0] + radius * Math.cos(angle0 + turn), pivot[1] + radius * Math.sin(angle0 + turn)];
  const rotated = await dragTo(grab, target);
  const [gx, gy] = at(rotated, paired);
  expect(Math.hypot(gx - target[0], gy - target[1]) < 1.5, `the dragged helix follows the pointer (off by ${Math.hypot(gx - target[0], gy - target[1]).toFixed(2)} px)`);
  const stretch = Math.max(...arm.map((i) => Math.abs(Math.hypot(rotated.sx[i] - rotated.sx[paired], rotated.sy[i] - rotated.sy[paired]) - Math.hypot(st.sx[i] - st.sx[paired], st.sy[i] - st.sy[paired]))));
  expect(stretch < 1e-6, `rotation keeps the arm rigid (stretched ${stretch})`);
  expect(rotated.kind === "helix" && rotated.canUndo, "the helix stays selected and the rotation can be undone");
  const outside = start.sx.findIndex((_, i) => !helix.includes(i) && (i < Math.min(...helix) - 8 || i > Math.max(...helix) + 8));
  expect(Math.abs(rotated.sx[outside] - st.sx[outside]) < 1e-9, "nucleotides far from the helix stay put");
  let undone = await press("Control+z");
  expect(same(undone, start) && !undone.canUndo, "one undo takes back the whole drag");
  expect(same(await press("Control+Shift+z"), rotated), "redo brings the rotation back");
  expect((await editState(page)).selected.length === rotated.selected.length, "undo and redo keep the helix selected");
  await clickNt(paired);
  await page.getByRole("button", { name: "Reset", exact: true }).click();
  await frames(page);
  expect(same(await editState(page), start), "Reset puts the helix back where the layout drew it");
  expect(await page.getByRole("button", { name: "Flip", exact: true }).isDisabled(), "Flip is off for an interior helix");
  await press("Control+z");
  await press("Control+z");
  await press("Escape");

  // The Move tool drags the helix with everything beyond it; the rest of the drawing stays.
  await setTool(page, "Move");
  st = await clickNt(paired);
  const carried = await dragTo(at(st, paired), at(st, paired).map((v) => v + 30));
  const travel = Math.hypot(carried.sx[paired] - st.sx[paired], carried.sy[paired] - st.sy[paired]);
  expect(travel > 20 && travel < 60, `a Move drag carries the helix with the pointer (${travel.toFixed(1)} px)`);
  const bent = Math.max(...arm.map((i) => Math.abs(Math.hypot(carried.sx[i] - carried.sx[paired], carried.sy[i] - carried.sy[paired]) - Math.hypot(st.sx[i] - st.sx[paired], st.sy[i] - st.sy[paired]))));
  expect(bent < 1e-6, `a moved helix stays rigid (bent ${bent})`);
  expect(Math.abs(carried.sx[outside] - st.sx[outside]) < 1e-9, "a move leaves far nucleotides alone");
  expect(same(await press("Control+z"), st), "one undo takes back the whole move");
  await press("Escape");

  // Move one nucleotide: it ends under the pointer; arrow keys nudge it.
  st = await clickNt(loose);
  const from = at(st, loose), to = [from[0] + 14, from[1] - 22];
  let moved = await dragTo(from, to);
  expect(Math.hypot(...at(moved, loose).map((v, k) => v - to[k])) < 0.5, "a dragged nucleotide ends under the pointer");
  expect(moved.sx.every((x, i) => i === loose || Math.abs(x - st.sx[i]) < 1e-9), "only the dragged nucleotide moves");
  expect(same(await press("Control+z"), start), "undo takes back the move");
  st = await clickNt(loose);
  const right = await press("ArrowRight");
  expect(right.sx[loose] > st.sx[loose] && Math.abs(right.sy[loose] - st.sy[loose]) < 1e-9, "→ nudges the selection right");
  const up = await press("ArrowUp");
  expect(up.sy[loose] < right.sy[loose] && Math.abs(up.sx[loose] - right.sx[loose]) < 1e-9, "↑ nudges the selection up the screen");
  await press("Control+z");
  expect(same(await press("Control+z"), start), "each nudge is one undo step");

  // Never silent: dropping a nucleotide on another one is flagged at once, and undo clears it.
  expect((await page.locator(".verdict").count()) === 0, "a clean drawing shows no warning");
  st = await editState(page);
  const crash = await dragTo(at(st, loose), at(st, paired));
  expect(crash.flagged && crash.overlaps.includes(loose), "a nucleotide dropped on another is flagged");
  expect((await page.locator(".verdict").getAttribute("class")).includes("bad"), "the verdict chip reports the overlap");
  const halo = await page.evaluate(inspect);
  expect(halo.painted > 0, "the flagged drawing still paints");
  const card = page.locator(".warncard");
  expect((await card.textContent()).includes(`${Math.min(...crash.overlaps) + 1}`), "a card on the canvas names the nucleotides that touch");
  await card.getByRole("button", { name: "Show me" }).click();
  await frames(page);
  const closeUp = await editState(page);
  const middle = (values) => closeUp.overlaps.reduce((sum, i) => sum + values[i], 0) / closeUp.overlaps.length;
  expect(closeUp.view.scale > crash.view.scale && Math.abs(middle(closeUp.sx) - box.width / 2) < closeUp.reach && Math.abs(middle(closeUp.sy) - box.height / 2) < closeUp.reach, "Show me zooms in on the overlap");
  await card.getByRole("button", { name: "Undo" }).click();
  await frames(page);
  undone = await editState(page);
  expect(!undone.flagged && (await card.count()) === 0 && (await page.locator(".verdict").count()) === 0, "the card's Undo clears the flag and the card");

  // Z zooms to the selection; F fits the whole drawing again.
  await page.keyboard.press("f");
  await frames(page);
  const fittedView = (await editState(page)).view;
  await clickNt(loose);
  const zoomed = await press("z");
  expect(zoomed.view.scale > fittedView.scale && Math.abs(zoomed.sx[loose] - box.width / 2) < 1 && Math.abs(zoomed.sy[loose] - box.height / 2) < 1, "Z centers the view on the selection");
  expect(Math.abs((await press("f")).view.scale - fittedView.scale) < 1e-9, "F fits the drawing again");

  // Shift-drag on empty canvas selects what the box covers.
  await press("Escape");
  st = await editState(page);
  const corner = (await emptyPoint(page, st, box));
  const far = at(st, paired).map((v) => v + 4);
  const boxed = await dragTo(corner, far);
  expect(boxed.selected.length === 0 && !boxed.canUndo && !same(boxed, st), "a plain drag on empty canvas pans and selects nothing");
  await press("f");
  st = await editState(page);
  await page.keyboard.down("Shift");
  const selected = await dragTo((await emptyPoint(page, st, box)), at(st, paired).map((v) => v + 4));
  await page.keyboard.up("Shift");
  const [c0, c1] = [(await emptyPoint(page, st, box)), at(st, paired).map((v) => v + 4)];
  const inBox = st.sx.map((_, i) => i).filter((i) => {
    const [x, y] = at(st, i);
    return x >= Math.min(c0[0], c1[0]) && x <= Math.max(c0[0], c1[0]) && y >= Math.min(c0[1], c1[1]) && y <= Math.max(c0[1], c1[1]);
  });
  expect(inBox.length > 1 && selected.selected.join() === inBox.join(), `shift-drag selects the ${inBox.length} nucleotides in the box (got ${selected.selected.length})`);
  expect(same(selected, st), "box selection moves nothing");
  await press("Escape");

  // Whole-drawing moves, each one undo step.
  const settled = async () => {
    await page.waitForFunction(() => !document.querySelector(".busy"));
    await frames(page);
    return editState(page);
  };
  const gap = (s) => Math.hypot(s.sx[0] - s.sx[40], s.sy[0] - s.sy[40]);
  st = await editState(page);
  await withTool(page, "Move", () => click(page, "Looser"));
  let whole = await settled();
  expect(Math.abs(gap(whole) / gap(st) - 1.1) < 1e-6 && whole.canUndo, "Looser spreads the drawing by 10%");
  await withTool(page, "Move", () => click(page, "Tighter"));
  expect(Math.abs(gap(await settled()) / gap(st) - 1) < 1e-6, "Tighter takes it back");
  await withTool(page, "Move", () => click(page, "Mirror"));
  whole = await settled();
  const axis = whole.sx[0] + st.sx[0]; // twice the mirror line's x
  expect(whole.sx.every((x, i) => Math.abs(x + st.sx[i] - axis) < 1e-6 && Math.abs(whole.sy[i] - st.sy[i]) < 1e-6) && Math.abs(whole.sx[0] - st.sx[0]) > 1, "Mirror reflects left to right");
  for (let k = 0; k < 3; k++) await press("Control+z");
  expect(same(await editState(page), st) && !(await editState(page)).canUndo, "three undos take back the three moves");

  // A new layout keeps what was painted, and undo steps back to the old one.
  await setTool(page, "Style");
  await clickNt(paired);
  await page.getByRole("button", { name: "Color #009e73" }).click();
  await press("Escape");
  await setTool(page, "Move");
  const colored = () => page.evaluate((i) => { const { coloring } = window.rnaDraw; return coloring.palette[coloring.index[i]]; }, paired);
  await choose(page, "exterior", "arc");
  whole = await settled();
  expect((await colored()) === "#009e73", "the color survives a change of exterior loop");
  await choose(page, "drawing", "circle_plot");
  await settled();
  await choose(page, "drawing", "standard");
  await settled();
  expect((await colored()) === "#009e73", "and a trip through the circle plot");
  await choose(page, "exterior", "auto");
  whole = await settled();
  await press("f");
  expect(same(await editState(page), st, 1e-3), "back on Auto the layout is the first one again");
  await clickNt(loose);
  await press("ArrowRight");
  await withTool(page, "Move", () => click(page, "Re-layout"));
  whole = await settled();
  await press("f");
  expect(same(await editState(page), st, 1e-3) && (await colored()) === "#009e73", "Re-layout drops the manual move and keeps the color");
  await press("Control+z");
  whole = await editState(page);
  expect(whole.sx[loose] !== st.sx[loose] || whole.sy[loose] !== st.sy[loose], "undo brings the manual move back");
  await draw(page, STRUCTURES[0].text, "Move");
  expect(!(await editState(page)).canUndo && (await colored()) !== "#009e73", "Draw starts a fresh drawing");
  await filing(page, { paired, loose, clickNt, press });
}

/** Save, open and export: a saved drawing opens as it was, and exports show the whole picture. */
async function filing(page, { paired, loose, clickNt, press }) {
  const saved = async (button) => {
    if (button.startsWith("Export") && !(await page.getByRole("dialog", { name: "Export" }).count())) await click(page, "Export");
    const [download] = await Promise.all([page.waitForEvent("download"), page.getByRole("button", { name: button, exact: true }).click()]);
    return { name: download.suggestedFilename(), body: await readFile(await download.path()) };
  };
  const picture = () => page.evaluate(() => {
    const { drawing, coloring, style } = window.rnaDraw;
    return JSON.stringify({
      x: Array.from(drawing.x, (v) => +v.toFixed(6)), y: Array.from(drawing.y, (v) => +v.toFixed(6)),
      fills: Array.from(coloring.index, (slot) => coloring.palette[slot]), style,
      highlights: drawing.highlights, symbols: drawing.pairs.map((pair) => pair.symbol), numberStart: drawing.numberStart,
    });
  });
  expect((await page.locator("header .doc").textContent()) === "untitled", "a pasted structure without a name is untitled");
  await page.locator("input.structure-file").setInputFiles({ name: "tRNA-Phe.dbn", mimeType: "text/plain", buffer: Buffer.from(STRUCTURES[0].text + "\n") });
  await page.waitForFunction(() => !document.querySelector(".busy") && document.querySelector("header .doc").textContent === "tRNA-Phe");
  await press("f");
  // A drawing with a manual move, a color, a highlight, a pair symbol and changed settings.
  await clickNt(loose);
  await press("ArrowRight");
  await setTool(page, "Style");
  await press("Escape");
  await clickNt(paired);
  await clickNt(paired);
  await page.getByRole("button", { name: "Color #cc79a7" }).click();
  await click(page, "Highlight");
  await page.getByRole("button", { name: "Highlight #f0e442" }).click();
  await page.locator("#pair-symbol").selectOption("hs_cis");
  await page.locator(".layers details").filter({ has: page.locator("summary", { hasText: "Numbers" }) }).locator("summary").click();
  await page.getByLabel("First number").fill("101");
  await page.getByLabel("First number").press("Tab");
  await click(page, "Letters");
  await press("Escape");
  await frames(page);
  const before = await picture();
  expect(JSON.parse(before).numberStart === 101 && JSON.parse(before).symbols.includes("hs_cis"), "the drawing to save carries the edits");

  const file = await saved("Save");
  const document = JSON.parse(file.body.toString());
  expect(file.name === "tRNA-Phe.rnadoc.json" && document.schema === "rna_draw/document", `Save writes ${file.name}`);
  expect(document.derived.layout.coords.length === 76 && Object.keys(document.color_overrides).length === 8 && document.highlights.length === 1, "the document holds coordinates, colors and highlights");

  await draw(page, STRUCTURES[1].text);
  expect((await picture()) !== before, "another structure is on screen");
  await page.locator("input.structure-file").setInputFiles({ name: file.name, mimeType: "application/json", buffer: file.body });
  await page.waitForFunction(() => window.rnaDraw.drawing?.x.length === 76);
  await frames(page);
  expect((await picture()) === before, "the saved drawing opens exactly as it was saved");
  expect((await page.locator("header .doc").textContent()) === "tRNA-Phe" && (await page.locator(".error").count()) === 0, "it is named after its file and opens clean");
  expect((await saved("Save")).body.toString() === file.body.toString(), "saving it again writes the same file");

  // A drawing saved with an overlap opens flagged, and says why.
  const crashed = structuredClone(document);
  crashed.derived.layout.coords[loose] = [...crashed.derived.layout.coords[paired]];
  await page.locator("input.structure-file").setInputFiles({ name: "crashed.rnadoc.json", mimeType: "application/json", buffer: Buffer.from(JSON.stringify(crashed)) });
  await page.waitForFunction(() => window.rnaDraw.flagged);
  expect((await page.locator(".loadnote").textContent()).includes("NOT clean") && (await page.locator(".verdict").getAttribute("class")).includes("bad"), "a saved overlap opens flagged, with the reason");
  for (const [name, body, reason] of [["broken.json", "{not json", "broken.json"], ["other.json", "{\"schema\": \"something/else\"}", "not an RNA drawing document"]]) {
    await page.locator("input.structure-file").setInputFiles({ name, mimeType: "application/json", buffer: Buffer.from(body) });
    await frames(page);
    expect((await page.locator(".error").first().textContent()).includes(reason) && (await page.evaluate(() => window.rnaDraw.flagged)), `${name} is refused and the drawing stays`);
  }

  // CT and BPSEQ open as structures.
  const ct = "5 hairpin\n" + ["G 0 2 5", "G 1 3 4", "A 2 4 0", "C 3 5 2", "C 4 0 1"].map((row, i) => `${i + 1} ${row} ${i + 1}`).join("\n") + "\n";
  const bpseq = "1 G 5\n2 G 4\n3 A 0\n4 C 2\n5 C 1\n";
  for (const [name, body] of [["hairpin.ct", ct], ["hairpin.bpseq", bpseq]]) {
    await page.locator("input.structure-file").setInputFiles({ name, mimeType: "text/plain", buffer: Buffer.from(body) });
    await page.waitForFunction(() => window.rnaDraw.drawing?.x.length === 5 && !document.querySelector(".busy"));
    const opened = await page.evaluate(() => ({ pairs: [...window.rnaDraw.drawing.pairMap], sequence: window.rnaDraw.drawing.sequence }));
    expect(opened.pairs.join() === "4,3,-1,1,0" && opened.sequence === "GGACC" && (await page.locator(".error").count()) === 0, `${name} opens with its pairs and sequence (${opened.pairs})`);
  }

  // Exports: the whole drawing, readable as an image, without the selection.
  await page.locator("input.structure-file").setInputFiles({ name: file.name, mimeType: "application/json", buffer: file.body });
  await page.waitForFunction(() => window.rnaDraw.drawing?.x.length === 76);
  await setTool(page, "Style");
  await clickNt(paired);
  const svg = await saved("Export SVG");
  const read = await page.evaluate(async (text) => {
    const parsed = new DOMParser().parseFromString(text, "image/svg+xml");
    const image = new Image();
    image.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(text);
    await image.decode();
    return { error: parsed.querySelector("parsererror")?.textContent ?? "", texts: parsed.querySelectorAll("text").length, paths: parsed.querySelectorAll("path").length, rect: parsed.querySelectorAll("rect").length, width: image.naturalWidth, height: image.naturalHeight };
  }, svg.body.toString());
  expect(svg.name === "tRNA-Phe.svg" && !read.error && read.width > 300 && read.height > 300, `the SVG is a valid image (${read.width}×${read.height}) ${read.error}`);
  expect(read.texts >= 76 + 7 && read.paths > 5 && read.rect === 1, `it has the letters, numbers and background (${read.texts} texts)`);
  const accent = await page.evaluate(() => getComputedStyle(document.querySelector(".stage")).getPropertyValue("--accent").trim());
  const pink = await page.evaluate(() => window.rnaDraw.legible("#cc79a7"));
  expect(!svg.body.toString().includes(accent) && ["#cc79a7", pink].some((color) => svg.body.toString().includes(color)) && svg.body.toString().includes("#f0e442"), "the SVG has the colors and highlight but not the selection ring");
  await page.getByLabel("Transparent background").check();
  // The holes of rings and letters are cut with a mask, whose own rectangle is not a background.
  expect(!(await saved("Export SVG")).body.toString().replace(/<mask[\s\S]*?<\/mask>/g, "").includes("<rect"), "a transparent SVG has no background");
  const png = await saved("Export PNG");
  const shot = await page.evaluate(async (base64) => {
    const image = new Image();
    image.src = "data:image/png;base64," + base64;
    await image.decode();
    const canvas = Object.assign(document.createElement("canvas"), { width: image.naturalWidth, height: image.naturalHeight });
    const context = canvas.getContext("2d");
    context.drawImage(image, 0, 0);
    const data = context.getImageData(0, 0, canvas.width, canvas.height).data;
    let inked = 0;
    for (let k = 3; k < data.length; k += 4) if (data[k] > 40) inked++;
    return { width: canvas.width, height: canvas.height, inked, corner: data[3] };
  }, png.body.toString("base64"));
  expect(png.name === "tRNA-Phe.png" && shot.width === 3 * read.width && shot.height === 3 * read.height, `the PNG is the same picture at 3× (${shot.width}×${shot.height})`);
  expect(shot.inked > 20000 && shot.corner === 0, "the transparent PNG is painted on a clear background");
  await page.getByLabel("Transparent background").uncheck();
  const solid = await saved("Export PNG");
  expect(solid.body.length !== png.body.length, "with a background the PNG differs");
  await press("Escape");
}

/** The Edit tool changes the molecule and what is painted on it follows; overlap warnings can be switched off. */
/** Fold predicts the structure of the sequence, undoes like any edit, and follows the sequence when asked to. */
async function folding(page) {
  await draw(page, "GGGGAAAACCCC\n............", "Edit");
  const structure = () => page.locator("#typed-structure").inputValue();
  const foldedTo = (brackets) => page.waitForFunction((want) => document.querySelector("#typed-structure").value === want && !document.querySelector(".busy"), brackets, { timeout: 20000 }).then(() => true, () => false);
  const mfe = page.getByRole("button", { name: "MFE", exact: true });
  const lit = () => mfe.getAttribute("aria-pressed");
  await mfe.click();
  expect(await foldedTo("((((....))))"), `fold: the hairpin is predicted (${await structure()})`);
  expect(/^-\d+\.\d kcal\/mol$/.test(await page.locator("output.fold").textContent()), "fold: the free energy is shown");
  await page.keyboard.press("ControlOrMeta+z");
  expect(await foldedTo("............") && (await page.locator("output.fold").textContent()) === "", "fold: undo gives the structure back and drops the energy");
  expect((await lit()) === "false", "fold: after the undo the toggle reads Target");
  await mfe.click();
  expect(await foldedTo("((((....))))"), "fold: MFE shows the fold again");
  await page.locator("#typed-sequence").fill("GGGCAAAAGCCC");
  expect(await foldedTo("((((....))))") && (await lit()) === "true", "fold: while MFE is shown, a changed sequence is folded again");
  await click(page, "Target");
  expect(await foldedTo("............") && (await lit()) === "false", "fold: Target puts back the structure as given");
  const marks = page.getByLabel("Mark where target and MFE differ");
  await marks.check();
  const counted = (text) => page.locator("aside .hint", { hasText: text }).waitFor({ timeout: 20000 }).then(() => true, () => false);
  expect(await counted("8 of 12 nucleotides pair differently"), "fold: the unpaired target differs from the fold at its eight paired nucleotides");
  await mfe.click();
  expect(await foldedTo("((((....))))") && await counted("8 of 12"), "fold: the same differences are marked on the fold");
  await click(page, "Target");
  await page.locator("#typed-structure").fill("((((....))))");
  expect(await counted("The sequence folds into the target"), "fold: a target the sequence folds into has no differences");
  await marks.uncheck();
  // A sequence that comes without a structure is drawn as its fold, typed or opened from a file.
  await draw(page, "GGGGAAAACCCC", "Edit");
  expect(await foldedTo("((((....))))") && (await lit()) === "true", "fold: a sequence drawn without a structure is folded");
  await page.locator("input.structure-file").setInputFiles({ name: "hairpin.fasta", mimeType: "text/plain", buffer: Buffer.from(">hairpin\nGGGCCAAAA\nGGCCC\n") });
  expect(await foldedTo("(((((....)))))") && (await page.locator(".error").count()) === 0, "fold: a FASTA file of one sequence opens as its fold");
  await draw(page, "GGGAAACCC&GGGAAACCC\n(((...)))&(((...)))", "Edit");
  expect(await mfe.isDisabled(), "fold: two strands cannot be folded");
  await draw(page, `${"A".repeat(500)}\n${".".repeat(500)}`, "Style");
  expect((await mfe.count()) === 0, "fold: not offered at 500 nt or more");
}

/**
 * Every kind of edit, one after another: one undo puts back exactly what was there before it, one redo what it made,
 * and the whole history steps back to the start and forward to the end.
 */
async function undoing(page) {
  await setTool(page, "Style");
  await click(page, "Disks"); // whatever the checks before left on
  await draw(page, STRUCTURES[0].text);
  await page.keyboard.press("f");
  const state = () => page.evaluate(() => window.rnaDraw.state());
  const idle = async () => {
    await page.waitForFunction(() => !document.querySelector(".busy"));
    await frames(page);
  };
  /** After an edit: typing is drawn after a pause, a fold after its worker. */
  const settle = async () => {
    await page.waitForTimeout(450);
    await idle();
  };
  /** Undo and redo act at once; a fold they set off is done when the drawing has stopped changing. */
  const step = async (name) => {
    await page.getByRole("button", { name, exact: true }).first().click();
    await idle();
    for (let before = await state(); ; ) {
      await page.waitForTimeout(100);
      await idle();
      const now = await state();
      if (now === before) return now;
      before = now;
    }
  };
  const box = await page.locator("canvas").boundingBox();
  const at = async (i) => {
    const st = await editState(page);
    return [box.x + st.sx[i], box.y + st.sy[i]];
  };
  const clickNt = async (i) => {
    await page.mouse.click(...(await at(i)));
    await frames(page);
  };
  const drag = async (i, dx, dy) => {
    const [x, y] = await at(i);
    await page.mouse.move(x, y);
    await page.mouse.down();
    await page.mouse.move(x + dx, y + dy, { steps: 6 });
    await page.mouse.up();
  };
  const escape = () => page.keyboard.press("Escape");
  const layer = (name) => page.locator(".layers details").filter({ has: page.locator("summary", { hasText: name }) });
  const typed = (line) => page.locator(`#typed-${line}`);
  const paired = 29, loose = 34;
  let steps = 0;
  const first = await state();
  const check = async (name, action) => {
    const before = await state();
    await action();
    await settle();
    const after = await state();
    steps++;
    expect(after !== before, `undo: ${name} changes the drawing`);
    expect((await step("Undo")) === before, `undo: one undo takes back ${name}, all of it and nothing else`);
    expect((await step("Redo")) === after, `undo: redo brings ${name} back`);
  };

  await clickNt(paired);
  await clickNt(paired);
  await click(page, "Color");
  await check("a color", () => page.getByRole("button", { name: "Color #d55e00" }).click());
  await click(page, "Highlight");
  await check("a highlight", () => page.getByRole("button", { name: "Highlight #56b4e9" }).click());
  await check("a pair symbol with the widening it brings", () => page.locator("#pair-symbol").selectOption("ws_trans"));
  await check("a second pair symbol", () => page.locator("#pair-symbol").selectOption("hs_cis"));
  await check("a cleared highlight", () => page.getByRole("group", { name: "Highlight" }).getByRole("button", { name: "Clear" }).click());
  await escape();
  await check("the style", () => click(page, "Letters"));
  await check("the coloring", () => colorBy(page, "Pairing"));
  await layer("Circles").locator("summary").click();
  await check("the circle size", () => layer("Circles").locator('input[type="range"]').fill("70"));
  await layer("Backbone").locator("summary").click();
  await check("the hidden backbone", () => page.getByLabel("Show backbone").uncheck());
  await layer("Numbers").locator("summary").click();
  await check("the hidden numbers", () => page.getByLabel("Show numbers").uncheck());
  await check("the number spacing", () => page.getByRole("group", { name: "Number every" }).getByRole("button", { name: "5", exact: true }).click());
  await check("the first number", async () => {
    await page.getByLabel("First number").fill("55");
    await page.getByLabel("First number").press("Tab");
  });

  await setTool(page, "Move");
  await clickNt(paired);
  await check("a nudge", () => page.keyboard.press("ArrowRight"));
  await check("a dragged helix", () => drag(paired, 30, 20));
  await escape();
  for (const button of ["Looser", "Tighter", "Mirror", "Re-layout"]) await check(button, () => click(page, button));
  await check("the exterior loop", () => page.locator("#layout-exterior").selectOption("circle"));
  await check("the orientation", () => page.locator("#layout-orientation").selectOption("tall"));
  await check("the helix width", () => page.locator('label.ctl:has-text("Helix width") input').fill("180"));
  await check("pseudoknots as helices", () => page.locator("#layout-pseudoknots").selectOption("helices"));
  await setTool(page, "Rotate");
  await clickNt(paired);
  await clickNt(paired);
  await check("a rotation", () => drag(paired + 3, 40, 40));
  await escape();

  await setTool(page, "Edit");
  await clickNt(loose);
  await check("a changed letter", () => page.getByRole("group", { name: "Base" }).getByRole("button", { name: "G", exact: true }).click());
  await check("a deleted nucleotide", () => click(page, "Delete"));
  await clickNt(loose);
  await check("an inserted nucleotide", () => click(page, "Insert"));
  await escape();
  await clickNt(paired);
  await check("a broken pair", () => click(page, "Unpair"));
  await escape();
  await check("a typed structure", async () => typed("structure").fill(".".repeat((await typed("structure").inputValue()).length)));
  await check("the switch to the fold", () => page.getByRole("button", { name: "MFE", exact: true }).click());
  await check("a sequence changed while the fold is shown, with its new fold", async () => typed("sequence").fill(`GGGG${(await typed("sequence").inputValue()).slice(4)}`));
  await check("the switch back to the target", () => click(page, "Target"));

  const last = await state();
  let back = last, undone = 0;
  for (; (await editState(page)).canUndo; undone++) back = await step("Undo");
  expect(back === first && undone === steps, `undo: ${steps} undos step back to the drawing as it was first drawn, and no further (${undone})`);
  let forward = back;
  for (let k = 0; k < undone; k++) forward = await step("Redo");
  expect(forward === last, `undo: ${steps} redos bring every edit back`);
  // The page's own settings go back to where the other checks expect them.
  while ((await editState(page)).canUndo) await step("Undo");
}

/** The <rna-draw> element (public/embed.js) shows a drawing as a figure in a frame, and follows its attributes. */
/** Scenes hold several drawings in one file, each with its own style; a structure can be added to a drawing as a strand. */
/** A session: every scene, named, saved in one file and opened again as it was; scenes read from a file of several records. */
async function sessions(page) {
  const pager = page.getByRole("group", { name: "Scenes" });
  const count = () => pager.locator("output").textContent();
  const shown = () => page.locator("header .doc").textContent();
  const settle = () => page.waitForFunction(() => !document.querySelector(".busy")).then(() => frames(page));
  const close = () => page.locator(".scrim").click({ position: { x: 1400, y: 800 } });
  await openSheet(page);
  expect((await page.locator(".files dt").count()) === 4, "session: the sheet says what each kind of file must hold");
  await click(page, "Hairpin series, made-up reactivities 6 scenes");
  await settle();
  expect((await count()) === "1 of 6" && (await shown()) === "4 pairs" && (await page.locator("#color-by").inputValue()) === "data", `session: an example opens several scenes, colored by their values (${await count()})`);
  await click(page, "Next scene");
  await settle();
  await openSheet(page);
  await page.locator("#session-name").fill("hairpins");
  await page.locator("#doc-name").fill("Renamed");
  await close();
  const [download] = await Promise.all([page.waitForEvent("download"), click(page, "Save")]);
  const file = JSON.parse(await readFile(await download.path(), "utf8"));
  const names = [file, ...file.scenes].map((scene) => scene.scene.name).join();
  expect(download.suggestedFilename() === "hairpins.rnadoc.json" && file.session === "hairpins", `session: Save names the file after the session (${download.suggestedFilename()})`);
  expect(names === "4 pairs,Renamed,6 pairs,7 pairs,8 pairs,9 pairs" && file.scenes.every((scene) => scene.scene.values && scene.source.structure.ss), `session: Save writes every scene with its name and values (${names})`);
  await draw(page, "(((...)))"); // something else on screen, so the reload is what brings the session back
  await page.locator("input.structure-file").setInputFiles({ name: "other.rnadoc.json", mimeType: "application/json", buffer: Buffer.from(JSON.stringify(file)) });
  await pager.waitFor();
  await settle();
  expect((await count()) === "2 of 6" && (await shown()) === "Renamed", `session: the saved file opens every scene again, on the one it was saved on (${await count()})`);
  await openSheet(page);
  expect((await page.locator("#session-name").inputValue()) === "hairpins", "session: the session keeps its name through a save");
  await close();
  await click(page, "Next scene");
  await settle();
  expect((await shown()) === "6 pairs" && (await page.locator("#typed-structure").inputValue()) === "..((((((....))))))..", "session: a scene never opened before the save comes back too");
  await page.locator("input.structure-file").setInputFiles({ name: "three.dbn", mimeType: "text/plain", buffer: Buffer.from(">first\nGGGAAACCC\n(((...)))\n>second\n((((....))))\n>third\nGGAAACC\n((...))\n") });
  await settle();
  expect((await count()) === "1 of 3" && (await shown()) === "first", `session: a file of several records opens a scene for each, named by its record (${await count()})`);
  await draw(page, "((((....))))");
}

async function scenes(page) {
  await draw(page, "GGGGAAAACCCC\n((((....))))");
  const pager = page.getByRole("group", { name: "Scenes" });
  const count = () => pager.locator("output").textContent();
  const shown = () => page.locator("header .doc").textContent();
  const structure = () => page.locator("#typed-structure").inputValue();
  const rings = () => page.getByRole("group", { name: "Shape" }).locator("button.on").evaluate((button) => button.lastChild.textContent.trim());
  const backbone = () => page.getByLabel("Show backbone").isChecked();
  const settle = () => page.waitForFunction(() => !document.querySelector(".busy")).then(() => frames(page));
  expect((await pager.count()) === 0, "scenes: one drawing shows no scene list");
  await click(page, "Add scene");
  await page.waitForFunction(() => document.querySelectorAll(".gallery canvas").length === 2);
  expect((await count()) === "1–2 of 2" && (await page.locator(".gallery button.on").textContent()).trim().startsWith("Scene 2"), `scenes: a new scene is shown beside the first, and marked (${await count()})`);
  await page.locator("#scene-view").selectOption({ label: "Show one" });
  expect((await count()) === "2 of 2" && (await shown()) === "Scene 2", `scenes: the new scene is the one in the editor (${await count()})`);
  await page.getByRole("group", { name: "Shape" }).getByRole("button", { name: "Rings" }).click();
  await page.getByLabel("Show backbone").uncheck();
  await draw(page, "((((....))))+(((...)))");
  expect((await structure()) === "((((....))))+(((...)))", `scenes: a structure is added as a strand of its own (${await structure()})`);
  await click(page, "Previous scene");
  await settle();
  expect((await structure()) === "((((....))))" && (await shown()) === "untitled", "scenes: the first scene keeps its own structure");
  expect((await rings()) === "Disks" && (await backbone()), "scenes: the first scene keeps its own style and layers");
  await click(page, "Next scene");
  await settle();
  expect((await rings()) === "Rings" && !(await backbone()), "scenes: the second scene comes back with the style and layers it was given");
  await openSheet(page);
  await page.locator("#doc-name").fill("Dimer");
  await page.locator(".scrim").click({ position: { x: 1400, y: 800 } });
  expect((await shown()) === "Dimer" && (await structure()).includes("+"), "scenes: the second scene comes back as it was left, and is renamed");
  await page.getByLabel("Search scenes").fill("dim");
  expect((await count()) === "1 of 1 matching", `scenes: a search finds a scene by name (${await count()})`);
  await page.getByLabel("Search scenes").fill("");
  const [download] = await Promise.all([page.waitForEvent("download"), click(page, "Save")]);
  const file = JSON.parse(await readFile(await download.path(), "utf8"));
  expect(file.scenes?.length === 1 && file.scenes[0].scene.name === "Dimer" && file.source.structure.ss === "((((....))))" && file.scene_at === 1, "scenes: one file holds every scene");
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Delete scene");
  await settle();
  expect((await pager.count()) === 0 && (await structure()) === "((((....))))", "scenes: deleting the shown scene shows the one left");
  await page.getByLabel("Show backbone").check();
  await page.locator("input.structure-file").setInputFiles({ name: "two.rnadoc.json", mimeType: "application/json", buffer: Buffer.from(JSON.stringify(file)) });
  await pager.waitFor();
  await settle();
  expect((await shown()) === "Dimer" && (await structure()).includes("+") && (await rings()) === "Rings" && !(await backbone()), "scenes: the file opens on the scene it was saved on, with its style");
  await page.locator("#scene-view").selectOption({ label: "Show 6" });
  await page.waitForFunction(() => document.querySelectorAll(".gallery canvas").length === 2);
  expect((await count()) === "1–2 of 2", "scenes: the grid shows the scenes side by side, as it does a table's rows");
  await page.locator("#scene-view").selectOption({ label: "Show one" });
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Delete scene");
  await settle();
  await page.getByLabel("Show backbone").check();
  await page.getByRole("group", { name: "Shape" }).getByRole("button", { name: "Disks" }).click();
}

/** Each scene is its own: nothing done to one shows in another, through switches, a save and a reload; one button gives every scene the look shown. */
async function isolation(page) {
  await draw(page, "GGGGAAAACCCC\n((((....))))");
  const settle = () => page.waitForFunction(() => !document.querySelector(".busy")).then(() => frames(page));
  const state = () => page.evaluate(() => window.rnaDraw.state());
  /** The parts of a scene that are a look: what "apply to all" hands over. */
  const look = async () => {
    const { style, colorMode, numberEvery, document } = JSON.parse(await state());
    return JSON.stringify({ style, colorMode, numberEvery, view: document.source.style_preset.view });
  };
  const go = async (button) => {
    await click(page, button);
    await settle();
    return state();
  };
  const layer = (name) => page.locator(".layers details").filter({ has: page.locator("summary", { hasText: name }) });
  const first = await state();
  await click(page, "Add scene");
  await page.locator("#scene-view").selectOption({ label: "Show one" });
  await settle();
  expect((await state()) === first, "isolation: a new scene starts as a copy of the one shown");

  // Everything a scene can be given, given to the second.
  await click(page, "Rings");
  await colorBy(page, "Pairing");
  for (const name of ["Circles", "Backbone", "Numbers"]) await layer(name).locator("summary").click();
  await layer("Circles").locator('input[type="range"]').fill("70");
  await page.getByLabel("Backbone color").fill("#d55e00");
  await page.getByRole("group", { name: "Number every" }).getByRole("button", { name: "5", exact: true }).click();
  await page.getByLabel("First number").fill("21");
  await page.getByLabel("First number").press("Tab");
  const box = await page.locator("canvas").boundingBox(), st = await editState(page);
  await page.mouse.click(box.x + st.sx[0], box.y + st.sy[0]);
  await frames(page);
  await click(page, "Color");
  await page.getByRole("button", { name: "Color #009e73" }).click();
  await click(page, "Color");
  await page.keyboard.press("Escape");
  await setTool(page, "Move");
  for (const [setting, value] of [["exterior", "circle"], ["orientation", "tall"]]) {
    await page.locator(`#layout-${setting}`).selectOption(value);
    await settle();
  }
  await page.locator('label.ctl:has-text("Helix width") input').fill("180");
  await settle();
  await setTool(page, "Style");
  const second = await state();
  expect(second !== first, "isolation: the second scene is changed");

  expect((await go("Previous scene")) === first, "isolation: nothing given to the second scene shows in the first");
  expect((await go("Next scene")) === second, "isolation: the second scene comes back exactly as it was left");
  await go("Previous scene");
  await setTool(page, "Move");
  expect((await page.locator("#layout-exterior").inputValue()) === "auto" && (await page.locator('label.ctl:has-text("Helix width") output').textContent()) === "100%", "isolation: the Layout panel shows each scene's own choices");
  await setTool(page, "Style");

  const [download] = await Promise.all([page.waitForEvent("download"), click(page, "Save")]);
  const file = await readFile(await download.path());
  await draw(page, "(((...)))");
  await page.locator("input.structure-file").setInputFiles({ name: "two.rnadoc.json", mimeType: "application/json", buffer: file });
  await page.getByRole("group", { name: "Scenes" }).waitFor();
  await settle();
  expect((await state()) === first, "isolation: a saved file opens the first scene as it was");
  expect((await go("Next scene")) === second, "isolation: and the second as it was, with its own look and layout choices");

  // One button gives every scene the look shown, and leaves each drawing its own coordinates and colors.
  const given = await look();
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Apply this look to all 2 scenes");
  await settle();
  expect((await state()) === second, "isolation: applying the look to all changes nothing in the scene shown");
  const after = JSON.parse(await go("Previous scene")), before = JSON.parse(first);
  expect((await look()) === given, "isolation: the other scene takes the style, coloring, numbering and layers");
  expect(JSON.stringify(after.document.derived) === JSON.stringify(before.document.derived) && after.exterior === "auto" && !Object.keys(after.document.color_overrides ?? {}).length, "isolation: and keeps its own coordinates, layout choices and painted colors");
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Delete scene");
  await settle();

  // A table's rows share one look until one is edited; that one is then its own.
  await openSheet(page);
  await click(page, "Hairpin series, made-up reactivities 6 scenes");
  await settle();
  const rows = await look();
  await click(page, "Letters");
  const edited = await look();
  await go("Next scene");
  expect((await look()) === rows, "isolation: an edited row's look does not reach the rows after it");
  await go("Previous scene");
  expect((await look()) === edited, "isolation: the edited row keeps its look");
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Apply this look to all 6 scenes");
  await go("Next scene");
  await go("Next scene");
  expect((await look()) === edited, "isolation: applied to all, the look reaches rows never opened");
  await click(page, "Disks");
  await draw(page, "((((....))))");
}

/** What a first release must not get wrong: odd input, and nothing lost between Save and Open. */
async function hardening(page) {
  const settle = () => page.waitForFunction(() => !document.querySelector(".busy")).then(() => frames(page));
  const state = () => page.evaluate(() => window.rnaDraw.state());
  const fills = () => page.evaluate(() => Array.from(window.rnaDraw.coloring.index, (slot) => window.rnaDraw.coloring.palette[slot]).join());
  await page.reload();
  await page.waitForFunction(() => window.rnaDraw?.drawing);

  await draw(page, "\uFEFFGGG AAA CCC\n((( ... )))");
  let now = JSON.parse(await state());
  expect(now.typedSequence === "GGGAAACCC" && now.typedStructure === "(((...)))", `input: a line in groups after a byte-order mark is read whole (${now.typedSequence} ${now.typedStructure})`);
  await openSheet(page);
  await page.locator("textarea").first().fill("GGGGAAACCC\n((((...)))");
  await click(page, "Draw");
  await settle();
  now = JSON.parse(await state());
  expect(now.error.includes("Unmatched") && now.typedSequence === "GGGAAACCC" && now.typedStructure === "(((...)))", `input: an unmatched bracket is refused and the drawing on screen stands (${now.typedSequence})`);
  await page.keyboard.press("Escape");

  // A pseudoknot's nucleotides are paired, in color and for the Edit tool.
  await draw(page, "(((...[[[)))...]]]");
  await colorBy(page, "Pairing");
  const colors = (await fills()).split(",");
  expect(colors[6] === colors[0] && colors[6] !== colors[3], "pseudoknot: its nucleotides are colored as paired");
  const box = await page.locator("canvas").boundingBox(), st = await editState(page);
  await setTool(page, "Edit");
  await page.mouse.click(box.x + st.sx[6], box.y + st.sy[6]);
  await frames(page);
  expect(!(await page.getByRole("button", { name: "Unpair", exact: true }).isDisabled()), "pseudoknot: its pair can be unpaired");
  await page.keyboard.press("Escape");
  await setTool(page, "Style");

  // Numbers on screen are the numbers the selection is named by.
  await draw(page, "GGGAAACCC\n(((...)))");
  await page.locator(".layers details").filter({ has: page.locator("summary", { hasText: "Numbers" }) }).locator("summary").click();
  await page.getByLabel("First number").fill("50");
  await page.getByLabel("First number").press("Tab");
  const small = await editState(page);
  await page.mouse.click(box.x + small.sx[0], box.y + small.sy[0]);
  await frames(page);
  const named = await page.locator(".bar, .selection").first().innerText().catch(() => "");
  expect(named.includes("Nucleotide 50"), `numbers: the first nucleotide is named 50 when numbering starts there (${named.replace(/\s+/g, " ").slice(0, 60)})`);
  await page.keyboard.press("Escape");

  // One drawing saves everything it shows: look, layout choices and the values of a data file.
  await click(page, "Rings");
  await page.locator("input.data-file").setInputFiles({ name: "values.txt", mimeType: "text/plain", buffer: Buffer.from("0.1\n0.2\n0.3\n0.9\n0.8\n0.7\n0.1\n0.2\n0.3\n") });
  await settle();
  await setTool(page, "Move");
  await page.locator('label.ctl:has-text("Helix width") input').fill("160");
  await settle();
  await setTool(page, "Style");
  const before = JSON.parse(await state()), data = await fills();
  expect(before.colorMode === "data" && new Set(data.split(",")).size > 3, "data: a data file colors the drawing");
  const [download] = await Promise.all([page.waitForEvent("download"), click(page, "Save")]);
  const file = await readFile(await download.path());
  await draw(page, "((....))");
  await click(page, "Disks");
  await page.locator("input.structure-file").setInputFiles({ name: "one.rnadoc.json", mimeType: "application/json", buffer: file });
  await new Promise((done) => setTimeout(done, 300));
  await settle();
  const after = JSON.parse(await state());
  expect(after.style === "rings" && after.colorMode === "data" && after.helixWidth === before.helixWidth && after.helixWidth !== 1 && (await fills()) === data,
    `save: one drawing comes back with its look, helix width and data (${after.style} ${after.colorMode} ${after.helixWidth})`);
  expect(JSON.stringify(after.document.derived) === JSON.stringify(before.document.derived), "save: and with its coordinates");

  // The values of a data file stay with their scene.
  await click(page, "Add scene");
  await page.locator("#scene-view").selectOption({ label: "Show one" });
  await settle();
  await colorBy(page, "Base");
  await click(page, "Previous scene");
  await settle();
  expect((await fills()) === data, "data: a scene left and shown again keeps the values of its data file");
  page.once("dialog", (dialog) => dialog.accept());
  await click(page, "Delete scene");
  await settle();

  // A file of several records, each wrapped over lines, opens a scene for each.
  await page.locator("input.structure-file").setInputFiles({ name: "wrapped.fa", mimeType: "text/plain", buffer: Buffer.from(">one\nGGGG\nAAAACCCC\n((((....\n))))\n>two\nGGGAAACCC\n(((...)))\n") });
  await page.getByRole("group", { name: "Scenes" }).waitFor();
  await settle();
  now = JSON.parse(await state());
  expect((await page.getByRole("group", { name: "Scenes" }).locator("output").textContent()) === "1 of 2" && now.typedStructure === "((((....))))", `input: wrapped records open a scene each, not one fused molecule (${now.typedStructure})`);
  await click(page, "Disks");
  await colorBy(page, "Base");
  await draw(page, "((((....))))");
}

/** Each tool brings its own side panel, and every control on screen says what it does on hover. */
async function panels(page) {
  await draw(page, STRUCTURES[0].text);
  for (const [tool, headings] of [["Style", "Drawing style,Color,Data,Customize appearance"], ["Move", "Layout"], ["Rotate", "Layout"], ["Edit", "Edit"]]) {
    await setTool(page, tool);
    await frames(page);
    const shown = await page.locator("aside h2").allTextContents();
    expect(shown.join() === headings, `${tool}: the side panel shows ${headings} (${shown.join()})`);
    const untitled = await page.evaluate(() => {
      for (const details of document.querySelectorAll("aside details")) details.open = true;
      return [...document.querySelectorAll("button, select, input, textarea, summary")]
        .filter((el) => el.getClientRects().length && !el.closest("[title]") && !(el.id && document.querySelector(`label[for="${el.id}"][title]`)))
        .map((el) => (el.getAttribute("aria-label") || el.textContent || el.id).trim().slice(0, 30));
    });
    expect(untitled.length === 0, `${tool}: controls without hover text: ${untitled.join(", ")}`);
  }
  await setTool(page, "Style");
}

async function embedding(page) {
  await page.evaluate(async () => {
    await import(new URL("embed.js", location.href).href);
    document.body.insertAdjacentHTML("beforeend", '<rna-draw id="embedded" style="position:fixed;inset:0;z-index:99" structure="((((....))))" sequence="GGCAGAAAUGCC" theme="light"></rna-draw>');
  });
  const frame = () => page.frames().at(-1);
  const drawn = (length) => frame().waitForFunction((n) => window.rnaDraw?.drawing?.x.length === n && !document.querySelector(".busy"), length, { timeout: 20000 }).then(() => true, () => false);
  expect(page.frames().length === 2 && (await drawn(12)), "embed: the element draws its structure");
  const shown = await frame().evaluate(() => ["header", ".strip", "aside", ".rail"].filter((part) => document.querySelector(part)?.getClientRects().length));
  expect(shown.length === 0 && (await frame().locator(".zoom").isVisible()), `embed: the figure shows no editing controls (${shown})`);
  await page.locator("#embedded").evaluate((element) => element.removeAttribute("sequence") ?? element.setAttribute("structure", "(((((....)))))"));
  expect(await drawn(14), "embed: a changed attribute redraws it");
  await page.locator("#embedded").evaluate((element) => element.remove());
}

async function reshaping(page) {
  await draw(page, STRUCTURES[0].text, "Style");
  await page.keyboard.press("f");
  await frames(page);
  const box = await page.locator("canvas").boundingBox();
  const at = (st, i) => [box.x + st.sx[i], box.y + st.sy[i]];
  const settle = async () => {
    await page.waitForFunction(() => !document.querySelector(".busy"));
    await frames(page);
    return editState(page);
  };
  const clickNt = async (i) => {
    await page.mouse.click(...at(await editState(page), i));
    return settle();
  };
  const press = async (key) => {
    await page.keyboard.press(key);
    return settle();
  };
  const dragNt = async (i, j) => {
    const st = await editState(page);
    await page.mouse.move(...at(st, i));
    await page.mouse.down();
    await page.mouse.move(...at(st, j), { steps: 8 });
    await page.mouse.up();
    return settle();
  };
  const molecule = () => page.evaluate(() => {
    const { drawing, coloring } = window.rnaDraw;
    return { n: drawing.x.length, sequence: drawing.sequence, pairs: [...drawing.pairMap], fills: Array.from(coloring.index, (slot) => coloring.palette[slot]), halos: drawing.overlapping.length };
  });
  const start = await molecule();
  const paired = 29, partner = start.pairs[paired], loose = start.pairs.findIndex((j, i) => j < 0 && i > 30 && i < 40);

  // A color painted with Select follows its nucleotide through every edit.
  await clickNt(loose);
  await click(page, "Color");
  await page.getByRole("button", { name: "Color #d55e00" }).click();
  await press("Escape");
  await setTool(page, "Edit");
  await clickNt(loose);
  expect(await page.getByRole("button", { name: "Pair", exact: true }).isDisabled() && await page.getByRole("button", { name: "Unpair", exact: true }).isDisabled(), "one unpaired nucleotide can be neither paired nor unpaired");
  const other = start.sequence[loose] === "G" ? "C" : "G";
  await page.getByRole("group", { name: "Base" }).getByRole("button", { name: other }).click();
  expect((await molecule()).sequence[loose] === other, `the ${other} button changes the letter`);
  await press("a");
  expect((await molecule()).sequence[loose] === "A", "typing a letter changes it too");
  await press("Control+z");
  await press("Control+z");
  expect((await molecule()).sequence === start.sequence, "undo takes the letters back");

  await clickNt(0);
  await click(page, "Delete");
  await settle();
  let now = await molecule();
  expect(now.n === 75 && now.sequence === start.sequence.slice(1) && now.pairs[start.pairs[0] - 1] === -1, `Delete removes the nucleotide and unpairs its partner (${now.n} nt)`);
  expect(now.fills[loose - 1] === "#d55e00" && now.fills[loose] !== "#d55e00", "the color moved with its nucleotide");
  expect((await page.locator("header .docchip small").textContent()) === "75 nt", "the name chip counts the nucleotides");
  await clickNt(10);
  await click(page, "Insert");
  now = await settle().then(molecule);
  expect(now.n === 76 && now.sequence[11] === "N" && now.fills[loose] === "#d55e00", "Insert adds an unknown nucleotide after the selection, and the color moves back");
  await clickNt(11);
  await page.getByLabel("Piece to insert").fill("GGGGAAAACCCC ((((....))))");
  await click(page, "Insert");
  now = await settle().then(molecule);
  expect(now.n === 88 && now.sequence.slice(12, 24) === "GGGGAAAACCCC" && now.pairs[12] === 23 && now.pairs[15] === 20, `Insert adds a typed hairpin after the selection (${now.n} nt)`);
  await page.getByLabel("Piece to insert").fill("((..");
  await click(page, "Insert");
  expect((await settle().then(molecule)).n === 88 && (await page.locator(".notes").textContent()).includes("do not pair up"), "a piece with an unpaired bracket is refused, with the reason");
  await page.getByLabel("Piece to insert").fill("");
  await clickNt(12);
  for (let k = 0; k < 2; k++) {
    await click(page, "Add pair");
    await settle();
  }
  now = await molecule();
  expect(now.n === 92 && now.pairs[12] === 27 && now.pairs[17] === 22 && now.sequence.slice(13, 15) === "NN", `Add pair lengthens the selected helix, a pair a click with the selection kept (${now.n} nt)`);
  for (let k = 0; k < 5; k++) await press("Control+z");
  now = await molecule();
  expect(now.n === 76 && now.sequence === start.sequence && now.pairs.join() === start.pairs.join() && now.fills[loose] === "#d55e00", "undos bring the molecule back");

  await clickNt(paired);
  await click(page, "Unpair");
  now = await settle().then(molecule);
  expect(now.pairs[paired] === -1 && now.pairs[partner] === -1 && now.n === 76, "Unpair opens the pair");
  await dragNt(paired, partner);
  now = await molecule();
  expect(now.pairs[paired] === partner, "dragging from one nucleotide to the other pairs them");
  await dragNt(loose, paired);
  expect((await page.locator(".error").textContent()).includes("already paired") && (await molecule()).pairs.join() === now.pairs.join(), "a pair onto a paired nucleotide is refused with the reason");

  // Overlap warnings can be switched off, and back on.
  await setTool(page, "Move");
  const crash = await dragNt(loose, paired);
  expect(crash.flagged && (await molecule()).halos > 0 && (await page.locator(".warncard").count()) === 1, "an overlap is marked and warned about");
  await click(page, "Stop warning about overlaps");
  await frames(page);
  expect((await molecule()).halos === 0 && (await page.locator(".warncard").count()) === 0 && (await page.locator(".verdict").count()) === 0 && (await editState(page)).flagged, "switched off, nothing on screen mentions the overlap");
  await withTool(page, "Style", () => page.getByLabel("Overlap warnings").check());
  await frames(page);
  expect((await molecule()).halos > 0 && (await page.locator(".warncard").count()) === 1, "switched back on, the warning returns");
  await press("Control+z");
  await setTool(page, "Style");

  // The lines above the drawing retype the molecule: letters at once, a new structure laid out with its colors kept.
  const before = await molecule();
  const retype = async (line, value) => {
    await page.getByLabel(line, { exact: true }).fill(value);
    await page.waitForTimeout(450); // typing rests, then the drawing follows
    await settle();
    return molecule();
  };
  const painted = (m) => m.fills.filter((fill) => fill === "#d55e00").length;
  const letters = before.sequence.replace(/^./, (base) => (base === "A" ? "U" : "A"));
  let typed = await retype("Sequence", letters);
  expect(typed.sequence === letters && typed.pairs.join() === before.pairs.join(), "typing in the Sequence line changes the letters");
  const brackets = await page.getByLabel("Structure", { exact: true }).inputValue();
  typed = await retype("Structure", brackets + ".");
  expect(typed.n === before.n && (await page.locator(".strip .bad").count()) === 1, "lines that do not fit together say so and leave the drawing alone");
  typed = await retype("Sequence", letters + "A");
  expect(typed.n === before.n + 1 && painted(typed) === painted(before) && painted(before) > 0 && (await page.locator(".strip .bad").count()) === 0, "a longer molecule typed in is drawn, with its colors kept");
  await page.getByRole("button", { name: "Undo", exact: true }).click(); // ⌘Z in the line itself is the text field's own undo
  await settle();
  expect((await molecule()).n === before.n, "undo takes the typed structure back");
}

/** A table of structures: each row is drawn in turn, by paging or by search, with or without the ends they share. */
async function paging(page) {
  const rows = [["one", "GGAACCCAAAGGGAAUU"], ["two", "GGAAGGCAAAGCCAAUU"], ["three", "GGAAGCGAAACGCAAUU"]];
  const values = Array.from({ length: 17 }, (_, i) => (i / 20).toFixed(2));
  const csv = "name,sequence,structure,data\n" + rows.map((row) => `${row.join()},((..(((...)))..)),"[${values.join(", ")}]"`).join("\n");
  await page.locator("input.structure-file").setInputFiles({ name: "set.csv", mimeType: "text/csv", buffer: Buffer.from(csv) });
  const shown = async () => {
    await page.waitForFunction(() => !document.querySelector(".busy"));
    await frames(page);
    return page.evaluate(() => ({ name: document.querySelector("header .doc").textContent, sequence: window.rnaDraw.drawing.sequence, count: document.querySelector(".pager output").textContent, values: document.querySelector("textarea.values")?.value, bad: document.querySelectorAll("aside .error").length }));
  };
  let now = await shown();
  expect(now.name === "one" && now.sequence === rows[0][1] && now.count === "1 of 3", `a table opens on its first row (${now.name}, ${now.count})`);
  expect(now.values === values.join(" ") && now.bad === 0, `the row's data column is loaded and colors the drawing (${now.values})`);
  await click(page, "Next scene");
  now = await shown();
  expect(now.name === "two" && now.sequence === rows[1][1] && now.count === "2 of 3", "Next draws the following row");
  await page.getByLabel("Search scenes").fill("thr");
  now = await shown();
  expect(now.name === "three" && now.count === "1 of 1 matching", `a search draws the first row that matches (${now.name}, ${now.count})`);
  await page.getByLabel("Search scenes").fill("");

  // The Filter menu: a motif is letters and brackets found at the same nucleotides.
  await click(page, "Filter");
  await page.getByLabel("Sequence motif").fill("ygaaacg");
  await page.getByLabel("Structure motif").fill("((...))");
  now = await shown();
  expect(now.name === "three" && now.count === "1 of 1 matching", `a sequence and structure motif keeps the rows that hold it (${now.name}, ${now.count})`);
  await page.getByLabel("Sequence motif").fill("gaxa");
  expect((await page.locator(".filterbar .error").count()) === 1 && (await page.locator(".pager output").textContent()) === "3 of 3 matching", "a motif that cannot be read says why and filters nothing");
  await page.getByLabel("Common motifs").selectOption({ label: "Any tetraloop" });
  expect((await page.getByLabel("Structure motif").inputValue()) === "(....)" && (await page.locator(".filterbar .count").textContent()) === "0 of 3 scenes", "a common motif fills the fields in");
  const pushed = await page.evaluate(() => document.querySelector(".filterbar").getBoundingClientRect().bottom <= document.querySelector(".stage, .gallery").getBoundingClientRect().top);
  expect(pushed, "the filter bar sits above the drawing, not over it");
  await click(page, "Clear filter");
  await click(page, "Close filter");
  expect((await page.locator(".pager output").textContent()) === "3 of 3" && (await page.locator(".filterbar").count()) === 0, "Clear filter brings every row back");

  // Keys: the arrows step through scenes, G goes to the grid and back, / goes to the search.
  await page.locator("canvas").click({ position: { x: 5, y: 300 } });
  await page.keyboard.press("Home");
  await page.keyboard.press("ArrowRight");
  now = await shown();
  expect(now.name === "two", `Home then Right Arrow shows the second row (${now.name})`);
  await page.keyboard.press("g");
  await page.waitForFunction(() => document.querySelectorAll(".gallery canvas").length === 3);
  await page.keyboard.press("g");
  await page.keyboard.press("End");
  now = await shown();
  expect(now.name === "three" && (await page.locator(".gallery").count()) === 0, "G shows the grid and G again the one drawing; End shows the last row");
  await page.keyboard.press("/");
  expect(await page.evaluate(() => document.activeElement?.getAttribute("aria-label") === "Search scenes"), "/ puts the cursor in the search");
  await page.keyboard.press("Escape");
  await page.getByLabel("Trim shared ends").check();
  now = await shown();
  expect(now.name === "three" && now.sequence === "GCGAAACGC", `trimming draws the row without the shared ends (${now.sequence})`);
  expect(now.values === values.slice(4, -4).join(" ") && now.bad === 0, "its values are trimmed with it");
  await page.locator("canvas").click({ position: { x: 5, y: 300 } });
  await page.keyboard.press("PageUp");
  now = await shown();
  expect(now.name === "two" && now.sequence === "GGCAAAGCC", "Page Up goes back a row, still trimmed");

  // Several at once: the grid draws the matching rows side by side, and a click opens one in the editor.
  await page.locator("#scene-view").selectOption({ label: "Show 6" });
  await page.waitForFunction(() => document.querySelectorAll(".gallery canvas").length === 3 && [...document.querySelectorAll(".gallery canvas")].every((tile) => tile.width > 0));
  const inked = await page.evaluate(() => [...document.querySelectorAll(".gallery canvas")].every((tile) => new Set(tile.getContext("2d").getImageData(0, 0, tile.width, tile.height).data).size > 8));
  expect(inked && (await page.locator(".pager output").textContent()) === "1–3 of 3", "the grid draws every row of the table at once");
  expect((await page.locator("header .doc").textContent()) === "set" && (await page.getByLabel("Sequence", { exact: true }).count()) === 0, "the grid names the table, not one row, and hides the one row's lines");
  await page.locator(".gallery button", { hasText: "three" }).click();
  now = await shown();
  expect(now.name === "three" && (await page.locator(".gallery").count()) === 0, "a click on a tile opens that row in the editor");

  // A row is a scene: one that is edited is kept as it was left, and a scene added beside the rows is one more of them.
  await page.locator("#typed-sequence").fill("GCGAAACGA");
  await page.locator("#typed-sequence").press("Enter");
  await shown();
  await page.keyboard.press("PageUp");
  await shown();
  await page.keyboard.press("PageDown");
  now = await shown();
  expect(now.sequence === "GCGAAACGA", `an edited row comes back as it was left (${now.sequence})`);
  await click(page, "Add scene");
  await page.locator("#scene-view").selectOption({ label: "Show one" });
  now = await shown();
  expect(now.count === "4 of 4" && now.sequence === "GCGAAACGA", `a scene added to a table is its next entry (${now.count})`);

  // A data frame saved as JSON opens the same way.
  const frame = rows.map(([name, sequence]) => ({ name, sequence, structure: "((..(((...)))..))", data: values.map(Number) }));
  await page.locator("input.structure-file").setInputFiles({ name: "set.json", mimeType: "application/json", buffer: Buffer.from(JSON.stringify(frame)) });
  now = await shown();
  expect(now.name === "one" && now.count === "1 of 3" && now.values === values.map(Number).slice(4, -4).join(" ") && now.bad === 0, `a JSON table opens on its first row with its data, trimmed as before (${now.name}, ${now.count})`);

  // What a row is found by stays with its scene through a save: the other cells of its row.
  await page.locator("input.structure-file").setInputFiles({ name: "batches.csv", mimeType: "text/csv", buffer: Buffer.from("name,sequence,structure,batch\nleft,AAA,...,sample17\nright,CCC,...,sample42\n") });
  await shown();
  const [download] = await Promise.all([page.waitForEvent("download"), click(page, "Save")]);
  await page.locator("input.structure-file").setInputFiles({ name: "batches.rnadoc.json", mimeType: "application/json", buffer: await readFile(await download.path()) });
  await shown();
  await page.getByLabel("Search scenes").fill("sample42");
  now = await shown();
  expect(now.name === "right" && now.count === "1 of 1 matching", `a reopened scene is still found by its row's other cells (${now.name}, ${now.count})`);
  await page.getByLabel("Search scenes").fill("");

  // A strand break is not a nucleotide: three molecules of six count six each.
  await page.locator("input.structure-file").setInputFiles({ name: "six.csv", mimeType: "text/csv", buffer: Buffer.from("name,sequence,structure\none,GAACCU,......\ntwo,AAA+CCC,...+...\nthree,CA+GG+CG,..+..+..\n") });
  await shown();
  await page.evaluate(() => document.activeElement.blur()); // the search field held the keys
  await page.keyboard.press("g");
  await page.waitForFunction(() => document.querySelectorAll(".gallery canvas").length === 3);
  const sizes = await page.locator(".gallery small").allTextContents();
  expect(sizes.join() === "6 nt,6 nt,6 nt", `tiles count nucleotides, not strand breaks (${sizes.join()})`);
  await page.keyboard.press("g");

  // The trace is the backbone: its switch is held on and says why, not offered to no effect.
  await shown();
  await click(page, "Trace");
  const held = page.getByLabel("Show backbone");
  expect((await held.isDisabled()) && (await held.isChecked()) && (await page.locator(".layers", { hasText: "is the trace" }).count()) === 1, "in the trace style the backbone cannot be switched off, and the panel says so");
  await click(page, "Disks");
  expect(await held.isEnabled(), "another style gives the backbone its switch back");
}

/** Ctrl-wheel on the middle nucleotide until labels show (level of detail 2). */
async function zoomToLabels(page) {
  await page.evaluate(async () => {
    const canvas = document.querySelector("canvas");
    const rect = canvas.getBoundingClientRect();
    const { drawing, view } = window.rnaDraw;
    const middle = Math.floor(drawing.x.length / 2);
    const clientX = rect.left + drawing.x[middle] * view.scale + view.ox;
    const clientY = rect.top + drawing.y[middle] * view.scale + view.oy;
    for (let i = 0; i < 400 && window.rnaDraw.lod < 2; i++) {
      canvas.dispatchEvent(new WheelEvent("wheel", { deltaY: -25, ctrlKey: true, clientX, clientY, bubbles: true, cancelable: true }));
      await new Promise((r) => requestAnimationFrame(r));
    }
  });
  await frames(page);
}

async function matrix(page, tag, { structures, shots }) {
  for (const structure of structures) {
    await draw(page, structure.text);
    for (const zoomed of [false, true]) {
      if (zoomed) await zoomToLabels(page);
      else await page.keyboard.press("f");
      for (const mode of MODES) {
        // Base needs a sequence.
        if (mode === "Base" && !(await page.evaluate(() => window.rnaDraw.drawing.sequence))) continue;
        await colorBy(page, mode);
        if (mode === "Data") await page.getByRole("button", { name: "Fill with demo values" }).click();
        for (const style of STYLES) {
          await click(page, style);
          await frames(page);
          const where = `${tag} · ${structure.label} · ${mode} · ${style} · ${zoomed ? "zoomed" : "fit"}`;
          const report = await page.evaluate(inspect);
          sampled += report.sampled;
          for (const problem of report.problems) expect(false, `${where}: ${problem}`);
          expect(report.problems.length === 0, `${where}: clean`);
          expect(Math.abs(report.pixelWidth - Math.round(report.cssWidth * report.ratio)) <= 1, `${where}: canvas backing store matches the screen density`);
          if (!zoomed && report.box) {
            const { box, width, height } = report;
            expect(box.minX > 1 && box.minY > 1 && box.maxX < width - 2 && box.maxY < height - 2, `${where}: fitted drawing is cut off (${JSON.stringify(box)} in ${width}×${height})`);
          }
          if (shots && !zoomed && shots.includes(structure.label)) {
            await page.locator(".stage").screenshot({ path: join(SHOTS, `${tag}-${structure.label}-${mode}-${style}.png`.replace(/[^\w.-]+/g, "_")) });
          }
        }
      }
    }
  }
}

async function interactions(page) {
  const trna = STRUCTURES[0].text;
  await draw(page, trna);
  await colorBy(page, "Base");
  await click(page, "Disks");
  const box = await page.locator("canvas").boundingBox();
  const screen = (st, i) => [box.x + st.x[i] * st.view.scale + st.view.ox, box.y + st.y[i] * st.view.scale + st.view.oy];

  // Hover: the readout names the nucleotide under the pointer.
  let st = await state(page);
  for (const i of [0, 7, 33, 49]) {
    await page.mouse.move(...screen(st, i));
    await frames(page);
    const readout = await page.locator(".readout").textContent();
    expect(readout?.startsWith(`${trna[i]}${i + 1} `), `hover on nucleotide ${i + 1} reads "${readout}"`);
  }
  await page.mouse.move(box.x + 5, box.y + 5);
  await frames(page);
  expect((await page.locator(".readout").count()) === 0, "no readout over empty canvas");

  // Zoom keeps the point under the pointer fixed.
  const [px, py] = screen(st, 20).map(Math.round);
  const world = [(px - box.x - st.view.ox) / st.view.scale, (py - box.y - st.view.oy) / st.view.scale];
  await page.mouse.move(px, py);
  await page.keyboard.down("Control");
  await page.mouse.wheel(0, -300);
  await page.keyboard.up("Control");
  await frames(page);
  const zoomedState = await state(page);
  const drift = Math.hypot(box.x + world[0] * zoomedState.view.scale + zoomedState.view.ox - px, box.y + world[1] * zoomedState.view.scale + zoomedState.view.oy - py);
  expect(zoomedState.view.scale > st.view.scale * 1.5, "ctrl-wheel zooms in");
  expect(drift < 0.5, `zoom moved the point under the pointer by ${drift.toFixed(2)} px`);

  // Dragging empty canvas pans by exactly the drag.
  const [ex, ey] = await emptyPoint(page, await editState(page), box);
  await page.mouse.move(ex, ey);
  await page.mouse.down();
  await page.mouse.move(ex + 80, ey - 45, { steps: 6 });
  await page.mouse.up();
  await frames(page);
  const panned = await state(page);
  expect(Math.abs(panned.view.ox - zoomedState.view.ox - 80) < 0.5 && Math.abs(panned.view.oy - zoomedState.view.oy + 45) < 0.5, "drag pans by the drag distance");

  // No pan or zoom scrolls past the structure: it stays under the middle of the stage.
  const onStage = () => page.evaluate(() => {
    const { view, width, height, drawing } = window.rnaDraw, reach = drawing.nodeR * view.scale + 1;
    const under = (values, offset, size) => Math.min(...values) * view.scale + offset - reach <= size / 2 && Math.max(...values) * view.scale + offset + reach >= size / 2;
    return under(drawing.x, view.ox, width) && under(drawing.y, view.oy, height);
  });
  for (const [dx, dy] of [[9000, 9000], [-9000, -9000], [9000, -9000]]) {
    await page.mouse.wheel(dx, dy);
    await frames(page);
    expect(await onStage(), `a scroll of ${dx}, ${dy} stops at the structure's edge`);
  }
  await page.mouse.move(ex, ey);
  await page.mouse.down();
  await page.mouse.move(ex - 3000, ey + 3000, { steps: 4 });
  await page.mouse.up();
  await page.keyboard.down("Control");
  await page.mouse.wheel(0, 2000);
  await page.keyboard.up("Control");
  await frames(page);
  expect(await onStage(), "a long drag and a zoom out keep the structure on the stage");

  // F, the Fit button and a double-click all refit.
  for (const refit of [() => page.keyboard.press("f"), () => click(page, "Fit"), () => page.mouse.dblclick(box.x + 300, box.y + 40)]) {
    await page.mouse.move(box.x + 300, box.y + 300);
    await page.mouse.wheel(60, 90);
    await frames(page);
    await refit();
    await frames(page);
    const fitted = await state(page);
    expect(Math.abs(fitted.view.scale - st.view.scale) < 1e-9 && Math.abs(fitted.view.ox - st.view.ox) < 1e-6, "refit returns to the fitted view");
  }
  // + and − zoom about the center and invert each other.
  await page.mouse.move(box.x + 5, box.y + 5);
  await page.keyboard.press("+");
  await page.keyboard.press("-");
  await frames(page);
  expect(Math.abs((await state(page)).view.scale - st.view.scale) < 1e-9, "+ then − returns to the same zoom");
  await page.keyboard.press("f");

  // A fitted drawing stays fitted when the window changes size.
  for (const size of [{ width: 900, height: 500 }, { width: 600, height: 900 }, { width: 1440, height: 900 }]) {
    await page.setViewportSize(size);
    await frames(page);
    await frames(page);
    const report = await page.evaluate(inspect);
    expect(report.problems.length === 0, `after resize to ${size.width}×${size.height}: ${report.problems.join("; ")}`);
    expect(report.box && report.box.minX > 1 && report.box.maxX < report.width - 2 && report.box.minY > 1 && report.box.maxY < report.height - 2, `after resize to ${size.width}×${size.height} the drawing is cut off`);
  }

  // Theme switch repaints in the other theme's colors.
  const before = await page.evaluate(inspect);
  await page.getByTitle("Switch theme").click();
  await frames(page);
  const after = await page.evaluate(inspect);
  expect(before.dark !== after.dark && after.problems.length === 0, `theme switch: ${after.problems.join("; ")}`);
  await page.getByTitle("Switch theme").click();

  // Data: a wrong count is explained, the drawing survives, and a fixed count recovers.
  await colorBy(page, "Data");
  const values = page.locator("textarea.values");
  await values.fill("0.1 0.2 0.3");
  await frames(page);
  expect((await page.locator(".error").textContent())?.includes("Expected 76 values"), "wrong value count is explained");
  expect((await page.evaluate(inspect)).painted > 0, "drawing survives bad values");
  await values.fill(Array.from({ length: 76 }, (_, i) => (i % 9 === 0 ? "NA" : (i / 75).toFixed(3))).join(", "));
  await frames(page);
  expect((await page.locator(".error").count()) === 0, "valid values clear the error");
  const dataReport = await page.evaluate(inspect);
  expect(dataReport.problems.length === 0, `data coloring: ${dataReport.problems.join("; ")}`);
  expect((await page.locator(".legend").textContent()).includes("no data"), "legend shows the missing-value swatch");

  // A data file: columns found from the header, checked against the sequence; a refused file changes nothing.
  await values.fill("");
  const letters = STRUCTURES[0].text.split("\n")[0];
  const table = (sequence) => "Nucleotide\tSequence\tHQ_profile\n" + [...sequence].map((base, i) => `${i + 1}\t${base}\t${i === 4 ? "nan" : (i / 100).toFixed(2)}`).join("\n") + "\n";
  const dataColors = () => page.evaluate(() => { const { coloring } = window.rnaDraw; return Array.from(coloring.index, (slot) => coloring.palette[slot]); });
  const openData = async (name, content) => {
    await page.locator("input.data-file").setInputFiles({ name, mimeType: "text/plain", buffer: Buffer.from(content) });
    await frames(page);
  };
  expect(letters.length === 76, "the tRNA text starts with its sequence");
  const unloaded = await dataColors();
  expect(new Set(unloaded).size === 1, "with no data every nucleotide is the no-data color");
  await openData("tRNA_DMS_profile.txt", table(letters));
  const fileline = await page.locator(".fileline").textContent();
  expect(fileline.includes("tRNA_DMS_profile.txt") && fileline.includes("75 of 76 residues have values") && fileline.includes("0 to 0.75"), `the panel names the file, its coverage and range (${fileline})`);
  const loaded = await dataColors();
  expect(loaded[4] === unloaded[4] && loaded[0] !== unloaded[0] && loaded[0] !== loaded[75], "values color the nucleotides and the missing one stays grey");
  expect((await page.evaluate(inspect)).problems.length === 0, "the data-colored drawing paints cleanly");
  await openData("wrong_molecule.txt", table("A".repeat(76)));
  expect((await page.locator(".error").count()) === 1 && (await page.locator(".fileline").textContent()).includes("tRNA_DMS_profile.txt"), "a file for another sequence is refused and the loaded data stays");
  expect((await dataColors()).join() === loaded.join(), "the refused file changes no color");
  await openData("not_a_table.txt", "hello world\n");
  expect((await page.locator(".error").count()) === 1, "a file that is not a table is refused with a reason");
  await page.locator(".fileline").getByRole("button", { name: "Remove" }).click();
  await frames(page);
  expect((await page.locator(".fileline").count()) === 0 && (await page.locator(".error").count()) === 0 && (await dataColors()).join() === unloaded.join(), "Remove clears the data");
  await colorBy(page, "Base");
  // The one Open takes a data file too: with a drawing open, a table without structures is that drawing's values.
  await page.locator("input.structure-file").setInputFiles({ name: "tRNA_DMS_profile.txt", mimeType: "text/plain", buffer: Buffer.from(table(letters)) });
  await page.waitForSelector(".fileline");
  expect((await page.locator("#color-by").inputValue()) === "data" && (await page.locator(".pager").count()) === 0 && (await editState(page)).sx.length === 76, "Open reads a data file onto the drawing shown, which stays");
  await click(page, "Remove");
  await colorBy(page, "Base");

  // Bad structures are refused with a reason and leave the drawing alone.
  for (const [bad, reason] of [["((..)", "position"], ["GGGAAA\n(((...)))", "6 letters"], ["hello!", "Cannot read"], ["A".repeat(500), "folded only under"]]) {
    await openSheet(page);
    await page.locator("textarea").first().fill(bad);
    // Unreadable text is named as it is typed and cannot be drawn; the engine refuses the rest on Draw.
    const drawButton = page.getByRole("button", { name: "Draw", exact: true });
    if (await drawButton.isDisabled()) {
      expect((await page.locator(".okline.bad").textContent()).includes(reason), `"${bad}" is refused while typing, mentioning "${reason}"`);
    } else {
      await drawButton.click();
      await frames(page);
      expect(reason === "position" && (await page.locator(".error").textContent())?.includes(reason), `"${bad}" is refused mentioning "${reason}"`);
    }
    expect((await state(page)).n === 76, "a refused structure leaves the previous drawing");
  }

  // Files: dot-bracket and FASTA-style, through the file picker.
  for (const [name, content, length] of [
    ["hairpin.dbn", ">hp\nGGGGAAAACCCC\n((((....))))\n", 12],
    ["two.fasta", ">two\nGGGAAACCCAAGGGAAACCC\n(((...)))..(((...)))\n", 20],
  ]) {
    await page.locator("input.structure-file").setInputFiles({ name, mimeType: "text/plain", buffer: Buffer.from(content) });
    await page.waitForFunction((n) => window.rnaDraw.drawing?.x.length === n, length);
    await frames(page);
    const report = await page.evaluate(inspect);
    expect(report.problems.length === 0, `${name}: ${report.problems.join("; ")}`);
    expect((await page.locator("header .doc").textContent()) === content.match(/>(\w+)/)[1], `${name}: named by its header line`);
  }

  // Every example, diagram and exterior option draws cleanly.
  for (const example of examples) {
    await openSheet(page);
    await page.locator(".sheet").getByRole("button", { name: new RegExp(example.label) }).click();
    await page.waitForFunction((n) => !document.querySelector(".busy") && window.rnaDraw.drawing?.x.length === n, example.structure.length, { timeout: 30000 });
    if (example.structure.length > 1500) continue;
    for (const [setting, option] of [["drawing", "circle_plot"], ["drawing", "arc_plot"], ["drawing", "standard"], ["exterior", "line"], ["exterior", "arc"], ["exterior", "circle"], ["exterior", "auto"], ["orientation", "wide"], ["orientation", "tall"]]) {
      await choose(page, setting, option);
      await page.waitForFunction(() => !document.querySelector(".busy"));
      await frames(page);
      const report = await page.evaluate(inspect);
      const cut = report.box && (report.box.minX <= 1 || report.box.minY <= 1 || report.box.maxX >= report.width - 2 || report.box.maxY >= report.height - 2);
      expect(report.problems.length === 0 && !cut, `${example.label} · ${option}: ${report.problems.join("; ")}${cut ? " cut off" : ""}`);
    }
    await choose(page, "orientation", "auto");
  }
}

/** The help lists every feature, and its tour carries each one out and then gives the drawing back. */
async function touring(page) {
  const mine = "((((...))))..((...))";
  await draw(page, mine);
  await page.getByRole("button", { name: "Help", exact: true }).click();
  expect((await page.locator(".help dt").count()) >= 20, "tour: the help lists the features");
  await page.screenshot({ path: join(SHOTS, "help.png") });
  await click(page, "Take the tour");
  const steps = +(await page.locator(".tour span").textContent()).split(" of ")[1];
  const seen = {};
  for (let at = 0; at < steps; at++) {
    await page.waitForFunction((at) => window.rnaDraw.tourAt === at && !document.querySelector(".busy"), at, { timeout: 10000 });
    await frames(page);
    const title = await page.locator(".tour b").textContent();
    seen[title] = await page.evaluate(() => {
      const { selected, tool, style, drawing } = window.rnaDraw;
      return { selected: selected.length, tool, style, nucleotides: drawing?.x.length ?? 0, tiles: document.querySelectorAll(".gallery canvas, .tile").length, legend: document.querySelector(".legend")?.textContent ?? "", exporting: !!document.querySelector('[aria-label="Export"][role="dialog"]') };
    });
    expect(seen[title].nucleotides > 0, `tour: "${title}" draws something`);
    await page.screenshot({ path: join(SHOTS, `tour-${String(at + 1).padStart(2, "0")}.png`) });
    await page.locator(".tour").getByRole("button", { name: at + 1 < steps ? "Next" : "Done", exact: true }).click();
  }
  expect(seen["Select and style"]?.selected > 1, "tour: the Select step selects a helix");
  expect(seen["Move and rotate"]?.tool === "rotate" && seen["Edit the molecule"]?.tool === "edit", "tour: the tool steps pick their tools");
  expect(seen["Color by data"]?.legend.includes("no data") || /\d/.test(seen["Color by data"]?.legend ?? ""), "tour: the data step colors by value");
  expect(seen["Shapes and layers"]?.style === "letters", "tour: the layers step draws letters");
  expect(seen["Save and export"]?.exporting, "tour: the export step opens the export menu");
  await frames(page);
  expect((await page.locator(".tour").count()) === 0 && (await page.locator("#typed-structure").inputValue()) === mine, "tour: ending it gives the drawing back");
}

/** A phone held upright: nothing runs off the screen, the name is readable, two fingers zoom. */
async function phone() {
  const { page, errors, close } = await openApp({ viewport: { width: 390, height: 664 }, isMobile: true, hasTouch: true, overlapWarnings: false });
  expect((await page.evaluate(() => localStorage.getItem("rna_draw.show_overlap_warnings"))) === "off", "a first visit has overlap warnings off");
  const fits = () => page.evaluate(() => document.documentElement.scrollWidth <= innerWidth && [...document.querySelectorAll(".pop, .selbar, header button")].every((el) => { const box = el.getBoundingClientRect(); return box.left >= 0 && box.right <= innerWidth && box.bottom <= innerHeight; }));
  expect(await fits(), "phone: the editor fits the screen");
  expect((await page.locator(".docchip .doc").evaluate((el) => el.scrollWidth <= el.clientWidth)), "phone: the drawing's name is shown whole");
  const lines = await page.evaluate(() => new Set([...document.querySelectorAll("header > *")].filter((el) => el.getBoundingClientRect().height > 0).map((el) => { const box = el.getBoundingClientRect(); return Math.round((box.top + box.height / 2) / 30); })).size);
  expect(lines === 2, `phone: the header takes two lines (${lines})`);
  const tall = () => page.locator("canvas").evaluate((el) => el.clientHeight);
  const open = await tall();
  await page.getByRole("button", { name: /^Hide .* options$/ }).click();
  await frames(page);
  expect((await tall()) > open * 1.3 && (await page.locator("aside section").first().isHidden()), `phone: folding the panel away gives the drawing its room (${open} to ${await tall()} px)`);
  await page.getByRole("button", { name: /^Show .* options$/ }).click();
  await frames(page);
  expect((await tall()) === open && (await fits()), "phone: the panel comes back as it was");
  const [legend, zoom] = await Promise.all([".corner:not(.end)", ".corner.end"].map((part) => page.locator(part).boundingBox()));
  expect(legend.y + legend.height <= zoom.y, "phone: the legend sits above the zoom buttons, not across them");
  for (const name of ["Export", "Help"]) {
    await click(page, name);
    await frames(page);
    expect((await page.locator(".pop").count()) === 1 && (await fits()), `phone: the ${name} menu fits the screen`);
    await page.locator(".scrim").click({ position: { x: 4, y: 330 } });
  }
  await openSheet(page);
  expect(await fits(), "phone: the structure sheet fits the screen");
  await page.locator(".scrim").click({ position: { x: 4, y: 660 } });
  const touch = await page.context().newCDPSession(page);
  const box = await page.locator("canvas").boundingBox();
  const fingers = (type, apart) => touch.send("Input.dispatchTouchEvent", { type, touchPoints: apart ? [-apart, apart].map((dx, id) => ({ x: box.x + box.width / 2 + dx, y: box.y + 20, id })) : [] });
  const scale = () => page.evaluate(() => window.rnaDraw.view.scale);
  const before = await scale();
  await fingers("touchStart", 30);
  for (const apart of [40, 50, 60]) await fingers("touchMove", apart);
  await fingers("touchEnd");
  await frames(page);
  expect(Math.abs((await scale()) / before - 2) < 0.05, `phone: spreading two fingers to twice as far apart doubles the zoom (${((await scale()) / before).toFixed(2)}×)`);
  expect(errors.length === 0, `phone: console errors: ${errors.join(" | ")}`);
  await close();
}

await mkdir(SHOTS, { recursive: true });
const started = Date.now();
const RUNS = [
  { tag: "light@2x", options: { colorScheme: "light", deviceScaleFactor: 2 }, structures: STRUCTURES, shots: ["tRNA-Phe", "H-type pseudoknot", "Seven domains"], interact: true },
  { tag: "dark@1x", options: { colorScheme: "dark", deviceScaleFactor: 1 }, structures: STRUCTURES.filter((s) => s.text.length < 2000), shots: ["tRNA-Phe"] },
  { tag: "small@3x", options: { colorScheme: "dark", deviceScaleFactor: 3, viewport: { width: 700, height: 560 } }, structures: STRUCTURES.slice(0, 3) },
];
/** Runs `sections` one after another in an app of their own, which must open on the first example and log no error. */
async function inApp(run, name, sections) {
  const began = Date.now();
  const { page, errors, start, close } = await openApp(run.options);
  expect(!start.landing && start.status.includes("tRNA-Phe"), `${run.tag}: the app opens on tRNA-Phe, not an empty editor`);
  for (const section of sections) await section(page);
  expect(errors.length === 0, `${run.tag} ${name}: console errors: ${errors.join(" | ")}`);
  await close();
  if (process.env.TIMES) console.log(`  ${run.tag} ${name}: ${((Date.now() - began) / 1000).toFixed(0)} s`);
}
// Each job has a browser of its own, and `AT_ONCE` of them run side by side, the long ones first.
const AT_ONCE = 5;
const jobs = [];
for (const run of RUNS) {
  if (!ONLY_EDITING && !ONLY_TOUR) jobs.push(() => inApp(run, "matrix", [(page) => matrix(page, run.tag, run)]));
  if (!run.interact) continue;
  if (!ONLY_TOUR) {
    jobs.unshift(...[[interactions, editing], [folding], [undoing], [embedding, panels], [scenes, isolation, hardening, sessions, reshaping, paging]]
      .map((sections) => () => inApp(run, sections[0].name, sections)));
  }
  if (!ONLY_EDITING) jobs.push(() => inApp(run, "tour", [touring]));
}
if (!ONLY_EDITING && !ONLY_TOUR) jobs.push(phone);
await Promise.all(Array.from({ length: AT_ONCE }, async () => {
  while (jobs.length) await jobs.shift()();
}));

await writeFile(join(SHOTS, "failures.txt"), failures.join("\n"));
if (!ONLY_EDITING && !ONLY_TOUR) expect(sampled > 10000, `only ${sampled} nucleotide colors were compared`);
console.log(`${checks} checks (${sampled.toLocaleString()} nucleotide colors compared) in ${((Date.now() - started) / 1000).toFixed(0)} s, ${failures.length} failed. Screenshots: ${SHOTS}`);
for (const failure of failures.slice(0, 60)) console.log(`  FAIL ${failure}`);
process.exit(failures.length ? 1 : 0);
