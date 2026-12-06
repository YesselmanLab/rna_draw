// Retakes the screenshots in docs/images from the built app: `npm run build && npm run docs:shots`.
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { frames, openApp } from "./harness.mjs";

const ROOT = fileURLToPath(new URL("../../", import.meta.url));
/** The grid cell of the demo notebook, run as it stands, printed as SVG. */
const NOTEBOOK_GRID = `
import functools, json, sys, rna_draw as rd
if sys.argv[1] == "dark":
    rd.grid = functools.partial(rd.grid, dark=True)
cells = json.load(open("examples/rna_draw_demo.ipynb"))["cells"]
source = next("".join(c["source"]) for c in cells if c["cell_type"] == "code" and "rd.grid(" in "".join(c["source"]))
head, last = source.rsplit("\\n", 1)
exec(head)
print(eval(last)._repr_svg_())
`;

const IMAGES = `${ROOT}docs/images/`;

const DESIGNS = [
  "(((((((....)))))))......(((((....)))))",
  "((((..(((((....)))))..(((((....)))))..))))",
  "((((.((((....))))...))))..((((....))))",
  "((((((..((((....))))..))))))........",
  "(((((..((((....))))..((((....)))))))))",
  "..((((....))))..((((....))))........",
  "((((((.((.((((....)))).)).)))))).......",
  "(((((.(((..((((....))))..))).)))))...",
  "((((....))))..(((((....)))))..((((....))))",
  "((((((((((....))))))))))..............",
  "((((.((((....)))).((((....)))).((((....)))).))))",
  ".......((((.((((....))))..))))........",
];

/** A repeatable stream of numbers in [0, 1), so the picture is the same on every run. */
function stream(seed) {
  return () => ((seed = (seed * 1664525 + 1013904223) >>> 0) / 2 ** 32);
}

/** A table of designs: a sequence that fits each structure, and DMS-like values, high on unpaired A and C. */
function designsCsv() {
  const next = stream(7);
  const rows = DESIGNS.map((structure, k) => {
    const letters = [], open = [];
    [...structure].forEach((mark, i) => {
      if (mark === "(") open.push(i);
      else if (mark === ")") [letters[open.pop()], letters[i]] = ["GC", "CG", "GC", "AU", "UA", "GU"][Math.floor(next() * 6)];
      else letters[i] = "AAACGU"[Math.floor(next() * 6)];
    });
    const values = letters.map((letter, i) => (structure[i] === "." && "AC".includes(letter) ? 0.35 + 0.65 * next() : 0.12 * next()).toFixed(3));
    return `design-${String(k + 1).padStart(2, "0")},${letters.join("")},${structure},"${values.join(" ")}"`;
  });
  return ["name,sequence,structure,data", ...rows].join("\n");
}

/** Takes the three pictures in one theme; the dark ones are named `-dark` and shown on the dark docs theme. */
async function shots(dark) {
  const suffix = dark ? "-dark" : "";
  const { page, errors, close } = await openApp({ overlapWarnings: false, colorScheme: dark ? "dark" : "light" });
  await frames(page);
  await page.screenshot({ path: `${IMAGES}editor${suffix}.png` });

  await page.locator("input.structure-file").setInputFiles({ name: "designs.csv", mimeType: "text/csv", buffer: Buffer.from(designsCsv()) });
  await page.waitForFunction(() => !document.querySelector(".busy") && document.querySelector(".gallery, canvas"));
  if (!(await page.locator(".gallery").count())) await page.keyboard.press("g");
  await page.locator(".gallery canvas").nth(DESIGNS.length - 1).waitFor();
  await frames(page);
  await page.screenshot({ path: `${IMAGES}table-grid${suffix}.png` });

  // The Python figure of the notebook guide, at the width a notebook shows it.
  const svg = execFileSync(`${ROOT}.venv/bin/python`, ["-c", NOTEBOOK_GRID, dark ? "dark" : "light"], { cwd: ROOT, encoding: "utf8", timeout: 60_000 });
  await page.setContent(`<body style="margin:0;background:${dark ? "transparent" : "#fff"}">${svg}</body>`);
  await page.locator("body > svg").screenshot({ path: `${IMAGES}notebook-grid${suffix}.png`, omitBackground: dark });

  await close();
  if (errors.length) throw new Error(errors.join("\n"));
}

await shots(false);
await shots(true);
console.log(`editor, table-grid and notebook-grid, light and dark, written to ${IMAGES}`);
