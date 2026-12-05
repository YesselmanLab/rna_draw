// Visual audit of the built app in headless Chromium: hundreds of drawings × styles, each measured on its real
// SVG export (the browser's own text boxes) for small defects of spacing and size, then the page's controls at
// several window sizes. Slow, so it is run now and then, not with every change.
// Usage: npm run build && npm run test:audit [-- <dir for the worst drawing of each defect>]
import { mkdir, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { click, colorBy, draw, examples, openApp } from "./harness.mjs";

const OUT = process.argv[2] || join(tmpdir(), "rna-draw-audit");
const STYLES = ["Disks", "Rings", "Letters", "Trace"];
const MODES = ["Base", "Pairing", "Element", "Position", "Strand", "Data", "Plain"];
/** Windows the controls are checked at: desktop, small laptop, phone. */
const WINDOWS = [[1440, 900], [1024, 700], [390, 844]];
/** Random structures drawn, on top of the examples and the fixed ones; AUDIT_RANDOM=10 for a quick look. */
const RANDOM = +(process.env.AUDIT_RANDOM ?? 150);
/**
 * Defects still present, by name: the audit fails when a count rises above its entry here (a defect not named
 * is allowed none). Lower an entry whenever a fix lowers the count.
 */
const ALLOWED = { "number-left-out": 8 };

/** A seeded generator (mulberry32), so every run audits the same drawings. */
function seeded(seed) {
  return () => {
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** A random nested structure of about `length` nucleotides: stems, bulges, internal loops, junctions. */
function randomStructure(random, length) {
  const between = (low, high) => low + Math.floor(random() * (high - low + 1));
  const loop = (budget, depth) => {
    if (budget < 8 || depth > 12) return ".".repeat(between(3, 7));
    const branches = random() < 0.3 ? between(2, 4) : 1;
    let inside = ".".repeat(random() < 0.5 ? 0 : between(1, 4));
    for (let k = 0; k < branches; k++) {
      const stem = between(2, 8);
      inside += "(".repeat(stem) + loop(budget / branches - 2 * stem, depth + 1) + ")".repeat(stem) + ".".repeat(random() < 0.5 && branches === 1 ? 0 : between(0, 5));
    }
    return inside;
  };
  return ".".repeat(between(0, 6)) + loop(length, 0) + ".".repeat(between(0, 6));
}

function cases() {
  const random = seeded(7);
  const letters = (n) => Array.from({ length: n }, () => "ACGU"[Math.floor(random() * 4)]).join("");
  const list = [
    ...examples.filter((e) => e.structure.length <= 1200).map((e) => ({ label: e.label, text: [e.sequence, e.structure].filter(Boolean).join("\n") })),
    { label: "Kissing hairpins", text: "((((.[[[.))))....((((.]]].))))" },
    { label: "Two pseudoknots", text: "(((((..[[[[[..)))))..(((..{{{{..)))..]]]]]....}}}}" },
    { label: "Unpaired strand", text: ".".repeat(30) },
    { label: "Two nucleotides", text: "AU\n.." },
    { label: "Wide letters", text: "GGGGWWMMGGGGAAAAMMWWCCCC\n((((((((....))))))))...." },
  ];
  for (let k = 0; k < RANDOM; k++) {
    const structure = randomStructure(random, [20, 40, 80, 150, 300][k % 5]);
    // One in four has no sequence: its nucleotides carry no letters.
    list.push({ label: `random ${k} (${structure.length} nt)`, text: k % 4 === 3 ? structure : `${letters(structure.length)}\n${structure}` });
  }
  return list;
}

/** Runs in the page: the defects of the current drawing's export, as `{ name, detail, size }` (size in radii). */
function measure() {
  const out = window.rnaDraw.exported();
  if (!out) return { defects: [{ name: "nothing-exported", detail: "", size: 0 }], svg: "" };
  const { drawing: d, style } = window.rnaDraw;
  const { svg, view, width, height } = out;
  const host = document.createElement("div");
  host.style.cssText = "position:absolute;left:-99999px;top:0";
  host.innerHTML = svg;
  document.body.append(host);
  const R = d.nodeR * view.scale, n = d.x.length;
  const X = (i) => d.x[i] * view.scale + view.ox, Y = (i) => d.y[i] * view.scale + view.oy;
  const defects = [];
  const defect = (name, detail, size) => defects.push({ name, detail, size: +(size / R).toFixed(2) });
  const box = (el) => {
    const b = el.getBBox();
    return { x0: b.x, y0: b.y, x1: b.x + b.width, y1: b.y + b.height, text: el.textContent };
  };
  /** How deep the disk of nucleotide `i` reaches into `b`; negative when clear of it. */
  const into = (b, i) => R - Math.hypot(X(i) - Math.max(b.x0, Math.min(X(i), b.x1)), Y(i) - Math.max(b.y0, Math.min(Y(i), b.y1)));

  const texts = [...host.querySelectorAll("text")].map(box);
  const isLetter = (b) => {
    const cx = (b.x0 + b.x1) / 2, cy = (b.y0 + b.y1) / 2;
    return b.text.length === 1 && d.sequence !== undefined && Array.from({ length: n }, (_, i) => i).some((i) => d.sequence[i] === b.text && Math.hypot(X(i) - cx, Y(i) - cy) < R);
  };
  const letters = texts.filter(isLetter), labels = texts.filter((b) => !isLetter(b));
  const disks = style !== "trace";

  // Letters: inside their disk, centered on it. A glyph's box holds the font's full line height, so the
  // ink is judged by width and by where the box is centered.
  for (const b of letters) {
    const cx = (b.x0 + b.x1) / 2, cy = (b.y0 + b.y1) / 2;
    let at = 0;
    for (let i = 1; i < n; i++) if (Math.hypot(X(i) - cx, Y(i) - cy) < Math.hypot(X(at) - cx, Y(at) - cy)) at = i;
    if (disks && style !== "letters" && b.x1 - b.x0 > 1.7 * R) defect("letter-wider-than-disk", `${b.text} at ${at + 1}`, b.x1 - b.x0 - 1.7 * R);
    if (Math.abs(cx - X(at)) > 0.1 * R) defect("letter-off-center", `${b.text} at ${at + 1}`, Math.abs(cx - X(at)));
  }

  // Labels (numbers, 5′ and 3′): clear of nucleotides, of each other and of every line; near what they label; inside the picture.
  const strokes = [...host.querySelectorAll("path")].filter((p) => p.getAttribute("stroke") && (p.getAttribute("fill") ?? "none") === "none" && +(p.getAttribute("opacity") ?? 1) > 0.5);
  const probe = host.querySelector("svg").createSVGPoint();
  for (const [k, b] of labels.entries()) {
    let nearest = Infinity, deepest = -Infinity;
    for (let i = 0; i < n; i++) {
      const depth = into(b, i);
      deepest = Math.max(deepest, depth);
      nearest = Math.min(nearest, -depth);
    }
    if (disks && deepest > 0.05 * R) defect("label-on-nucleotide", b.text, deepest);
    else if (nearest > 2.5 * R) defect("label-far-from-nucleotide", b.text, nearest);
    for (const other of labels.slice(k + 1)) {
      const overlap = Math.min(b.x1, other.x1) - Math.max(b.x0, other.x0), rise = Math.min(b.y1, other.y1) - Math.max(b.y0, other.y0);
      if (overlap > 1 && rise > 1) defect("label-on-label", `${b.text} and ${other.text}`, Math.min(overlap, rise));
    }
    // The ink of a label is its box less the line height's blank rows.
    const inset = (b.y1 - b.y0) * 0.2;
    let crossed = 0;
    for (probe.x = b.x0 + 1; probe.x < b.x1; probe.x += 2) {
      for (probe.y = b.y0 + inset; probe.y < b.y1 - inset; probe.y += 2) crossed += strokes.some((p) => p.isPointInStroke(probe)) ? 1 : 0;
    }
    if (crossed > 1) defect("label-on-line", b.text, crossed * 2);
    if (b.x0 < 0 || b.y0 < 0 || b.x1 > width || b.y1 > height) defect("label-cut-off", b.text, Math.max(-b.x0, -b.y0, b.x1 - width, b.y1 - height));
  }

  // Numbers: one at every interval; a crowded one is left out rather than drawn over its neighbors.
  const numbers = labels.map((b) => +b.text).filter(Number.isInteger).sort((a, b) => a - b);
  const interval = Math.min(numbers[0] ?? Infinity, ...numbers.slice(1).map((value, k) => value - numbers[k]));
  for (let number = interval; number <= n; number += interval) if (!numbers.includes(number)) defect("number-left-out", String(number), R);

  // Contrast (WCAG 1.4.3 large text and 1.4.11 graphics: 3 to 1): every text against what it sits on, every line against the canvas.
  const pen = document.createElement("canvas").getContext("2d", { willReadFrequently: true });
  const rgb = (color) => {
    pen.clearRect(0, 0, 1, 1);
    pen.fillStyle = color;
    pen.fillRect(0, 0, 1, 1);
    return [...pen.getImageData(0, 0, 1, 1).data.slice(0, 3)];
  };
  const over = (color, opacity, under) => rgb(color).map((v, k) => v * opacity + under[k] * (1 - opacity));
  const luminance = (c) => c.map((v) => v / 255).map((v) => (v <= 0.03928 ? v / 12.92 : ((v + 0.055) / 1.055) ** 2.4)).reduce((sum, v, k) => sum + v * [0.2126, 0.7152, 0.0722][k], 0);
  const contrast = (a, b) => (Math.max(luminance(a), luminance(b)) + 0.05) / (Math.min(luminance(a), luminance(b)) + 0.05);
  const canvas = rgb(getComputedStyle(document.querySelector(".stage")).getPropertyValue("--canvas").trim());
  const opacity = (el) => +(el.getAttribute("opacity") ?? 1) * +(el.getAttribute("fill-opacity") ?? 1);
  const filled = [...host.querySelectorAll("path, circle")].filter((shape) => (shape.getAttribute("fill") ?? "none") !== "none");
  for (const el of host.querySelectorAll("text")) {
    const b = el.getBBox();
    [probe.x, probe.y] = [b.x + b.width / 2, b.y + b.height / 2];
    const disk = filled.findLast((shape) => shape.isPointInFill(probe));
    const under = disk ? over(disk.getAttribute("fill"), opacity(disk), canvas) : canvas;
    const ratio = contrast(over(el.getAttribute("fill") ?? "#000", opacity(el), under), under);
    if (ratio < 3) defect("text-low-contrast", `${el.getAttribute("fill")} on ${disk ? disk.getAttribute("fill") : "canvas"}: ${ratio.toFixed(1)}`, (3 - ratio) * R);
  }
  // A stroke that starts on a filled shape is that shape's rim, not a line on the canvas.
  const onShape = (line) => filled.some((shape) => shape.isPointInFill(line.getPointAtLength(0)));
  for (const el of strokes.filter((line) => !onShape(line))) {
    const ratio = contrast(over(el.getAttribute("stroke"), +(el.getAttribute("opacity") ?? 1) * +(el.getAttribute("stroke-opacity") ?? 1), canvas), canvas);
    if (ratio < 3) defect("line-low-contrast", `${el.getAttribute("stroke")}: ${ratio.toFixed(1)}`, (3 - ratio) * R);
  }

  // The picture: an even margin, neither tight nor wasteful.
  if (n) {
    const all = host.querySelector("svg").getBBox();
    const margins = [all.x, all.y, width - all.x - all.width, height - all.y - all.height];
    if (Math.min(...margins) < 1 * R) defect("margin-tight", margins.map((m) => (m / R).toFixed(1)).join(" "), R - Math.min(...margins));
    if (Math.max(...margins) > 3 * R) defect("margin-wasted", margins.map((m) => (m / R).toFixed(1)).join(" "), Math.max(...margins) - 3 * R);
  }
  host.remove();
  return { defects, svg };
}

/** Runs in the page: nucleotides of the fitted drawing that lie under a control floating on the canvas, or off it. */
function measureScreen() {
  const { drawing: d, view } = window.rnaDraw;
  const stage = document.querySelector(".stage").getBoundingClientRect();
  const R = d.nodeR * view.scale;
  const covers = [...document.querySelectorAll(".rail, .zoom, .corner > .icon, .corner .chip, .selbar")].map((el) => [el, el.getBoundingClientRect()]);
  const hint = document.querySelector(".toolhint");
  if (hint) {
    const words = document.createRange();
    words.selectNodeContents(hint);
    for (const rect of words.getClientRects()) covers.push([hint, rect]);
  }
  const under = new Map();
  let off = 0;
  for (let i = 0; i < d.x.length; i++) {
    const x = stage.left + d.x[i] * view.scale + view.ox, y = stage.top + d.y[i] * view.scale + view.oy;
    if (x - R < stage.left || y - R < stage.top || x + R > stage.right || y + R > stage.bottom) off++;
    for (const [el, r] of covers) {
      if (x + R > r.left && x - R < r.right && y + R > r.top && y - R < r.bottom) under.set(el, (under.get(el) ?? 0) + 1);
    }
  }
  const defects = [...under].map(([el, count]) => ({ name: "drawing-under-control", detail: `under .${el.className.split(" ")[0]} at scale ${view.scale.toFixed(2)}`, size: count }));
  if (off) defects.push({ name: "drawing-off-canvas", detail: `${off} nt`, size: off });
  return defects;
}

/** Runs in the page: controls that are cut off, off the window, or overlapping one another. */
function measureControls() {
  const visible = (el) => {
    const r = el.getBoundingClientRect(), style = getComputedStyle(el);
    return r.width > 0 && r.height > 0 && style.visibility !== "hidden" && style.display !== "none";
  };
  const name = (el) => `${el.tagName.toLowerCase()} "${(el.getAttribute("aria-label") || el.textContent || el.id || "").trim().replace(/\s+/g, " ").slice(0, 30)}"`;
  const controls = [...document.querySelectorAll("button, select, input:not([type=file]), label, output, .label")].filter(visible);
  const defects = [];
  for (const el of controls) {
    const r = el.getBoundingClientRect();
    if (el.scrollWidth > el.clientWidth + 1 && getComputedStyle(el).overflowX !== "visible" && !el.matches("input, select, textarea")) defects.push({ name: "control-text-cut-off", detail: name(el), size: el.scrollWidth - el.clientWidth });
    // Off the window sideways, unless it sits in something that scrolls.
    let scrolls = false;
    for (let up = el.parentElement; up && !scrolls; up = up.parentElement) scrolls = /auto|scroll/.test(getComputedStyle(up).overflowX + getComputedStyle(up).overflowY);
    if (!scrolls && (r.left < -1 || r.right > innerWidth + 1)) defects.push({ name: "control-off-window", detail: name(el), size: Math.max(-r.left, r.right - innerWidth) });
    if (el.matches("button, select, input") && matchMedia("(pointer: coarse)").matches && Math.min(r.width, r.height) < 24) defects.push({ name: "control-small-to-touch", detail: name(el), size: 24 - Math.min(r.width, r.height) });
  }
  // Only what can be pressed where it shows: a control folded away or scrolled under another is not on screen.
  const onScreen = (el) => {
    const r = el.getBoundingClientRect();
    return el.contains(document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2));
  };
  const pressable = controls.filter((el) => el.matches("button, select, input") && onScreen(el));
  for (const [k, a] of pressable.entries()) {
    const ra = a.getBoundingClientRect();
    for (const b of pressable.slice(k + 1)) {
      if (a.contains(b) || b.contains(a)) continue;
      const rb = b.getBoundingClientRect();
      const overlap = Math.min(ra.right, rb.right) - Math.max(ra.left, rb.left), rise = Math.min(ra.bottom, rb.bottom) - Math.max(ra.top, rb.top);
      if (overlap > 2 && rise > 2) defects.push({ name: "controls-overlap", detail: `${name(a)} and ${name(b)}`, size: Math.min(overlap, rise) });
    }
  }
  return defects;
}

const started = Date.now();
await mkdir(OUT, { recursive: true });
/** name → { count, drawings, worst: { size, where, detail, svg } } */
const found = new Map();
const record = (where, { name, detail, size }, svg) => {
  const entry = found.get(name) ?? found.set(name, { count: 0, drawings: new Set(), details: new Map(), worst: { size: -1 } }).get(name);
  entry.count++;
  entry.details.set(detail, (entry.details.get(detail) ?? 0) + 1);
  entry.drawings.add(where);
  if (size > entry.worst.size) entry.worst = { size, where, detail, svg };
};

const list = cases();
let drawn = 0;
/** Runs `work` in an app of its own; what its console says is a defect too. */
async function inApp(work) {
  const { page, errors, close } = await openApp();
  await work(page);
  for (const error of errors) record("console", { name: "console-error", detail: error, size: 0 });
  await close();
}
/** Every style of each structure in `part`. */
const styled = (part) => async (page) => {
  for (const item of part) {
    await draw(page, item.text);
    for (const style of STYLES) {
      await click(page, style);
      const { defects, svg } = await page.evaluate(measure);
      drawn++;
      if (process.stdout.isTTY) process.stdout.write(`\r${drawn} drawings`);
      for (const defect of defects) record(`${item.label} · ${style}`, defect, svg);
    }
  }
};
/** Every way of coloring, in both themes, on one structure with a sequence. */
async function colored(page) {
  await draw(page, list[0].text);
  for (const theme of ["first", "other"]) {
    for (const mode of MODES) {
      await colorBy(page, mode);
      if (mode === "Data") await click(page, "Fill with demo values");
      for (const style of STYLES) {
        await click(page, style);
        const { defects, svg } = await page.evaluate(measure);
        drawn++;
        for (const defect of defects) record(`${list[0].label} · ${mode} · ${style} · ${theme} theme`, defect, svg);
      }
    }
    await click(page, "Switch theme");
  }
}
/** The controls in one window, and every drawing as it is first shown, fitted to it. */
const windowed = ([width, height]) => async (page) => {
  await page.setViewportSize({ width, height });
  await draw(page, list[0].text);
  for (const defect of await page.evaluate(measureControls)) record(`window ${width}×${height}`, defect);
  for (const item of list) {
    await draw(page, item.text);
    for (const defect of await page.evaluate(measureScreen)) record(`${item.label} · window ${width}×${height}`, defect);
  }
};
// Each job has a browser of its own, and `AT_ONCE` of them run side by side.
const AT_ONCE = 5;
const half = Math.ceil(list.length / 2);
const jobs = [styled(list.slice(0, half)), styled(list.slice(half)), ...WINDOWS.map(windowed), colored];
await Promise.all(Array.from({ length: AT_ONCE }, async () => {
  while (jobs.length) await inApp(jobs.shift());
}));

const rows = [...found].sort((a, b) => b[1].count - a[1].count);
let failed = 0;
console.log(`${drawn} drawings of ${list.length} structures (styles, colorings, themes), each fitted to ${WINDOWS.length} windows, in ${Math.round((Date.now() - started) / 1000)} s\n`);
for (const [name, { count, drawings, details, worst }] of rows) {
  const allowed = ALLOWED[name] ?? 0;
  if (count > allowed) failed++;
  console.log(`${count > allowed ? "FAIL" : "known"}  ${name}: ${count} in ${drawings.size} (allowed ${allowed}); worst ${worst.size} in "${worst.where}": ${worst.detail}`);
  // What it is most often: the same detail many times over is one cause.
  for (const [detail, times] of [...details].sort((a, b) => b[1] - a[1]).slice(0, 6)) console.log(`         ${times} × ${detail}`);
  if (worst.svg) await writeFile(join(OUT, `${name}.svg`), worst.svg);
}
for (const name of Object.keys(ALLOWED)) {
  if ((found.get(name)?.count ?? 0) < ALLOWED[name]) console.log(`lower  ${name}: allowed ${ALLOWED[name]}, found ${found.get(name)?.count ?? 0}`);
}
console.log(`\n${failed ? `${failed} defect(s) above what is allowed` : "nothing above what is allowed"}. Worst drawings: ${OUT}`);
process.exit(failed ? 1 : 0);
