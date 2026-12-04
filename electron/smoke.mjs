/** Smoke test of the desktop shell: the built editor loads, and the menus open, save and export through native dialogs. */
import { existsSync } from "node:fs";
import { mkdtemp, readFile, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { _electron } from "playwright";

const here = dirname(fileURLToPath(import.meta.url));
const work = await mkdtemp(join(tmpdir(), "rna-draw-shell-"));
const failures = [];
const expect = (ok, what) => ok || failures.push(what);

// `node smoke.mjs` runs the source; `node smoke.mjs <path to the packaged executable>` runs an installer build.
const packaged = process.argv[2];
// CI runners do not allow Chromium's sandbox.
const flags = [`--user-data-dir=${join(work, "profile")}`, ...(process.env.CI ? ["--no-sandbox"] : [])];
const shell = await _electron.launch(packaged ? { executablePath: packaged, args: flags } : { args: [here, ...flags] });
const page = await shell.firstWindow();
const errors = [];
page.on("pageerror", (error) => errors.push(String(error)));
const menu = (id) => shell.evaluate(({ Menu }, id) => Menu.getApplicationMenu().getMenuItemById(id).click(), id);
const app = () => page.evaluate(() => ({ tool: window.rnaDraw.tool, n: window.rnaDraw.drawing?.x.length ?? 0, canUndo: window.rnaDraw.canUndo, dark: window.rnaDraw.dark }));
const saved = async (id, name) => {
  const target = join(work, name);
  await shell.evaluate(({ dialog }, target) => (dialog.showSaveDialogSync = () => target), target);
  await menu(id);
  for (let tries = 0; tries < 50 && !existsSync(target); tries++) await new Promise((resolve) => setTimeout(resolve, 100));
  return existsSync(target) ? readFile(target, "utf8") : "";
};

// The editor opens on its first example and the engine (WebAssembly in a worker) draws.
await page.waitForFunction(() => window.rnaDraw?.drawing && !document.querySelector(".busy"));
expect((await app()).n === 76, "the first example draws in the shell");

// File ▸ Open reads the chosen file from disk.
const structure = join(work, "hairpin.dbn");
await writeFile(structure, ">hairpin\nGGGAAACCC\n(((...)))\n");
await shell.evaluate(({ dialog }, structure) => (dialog.showOpenDialog = async () => ({ filePaths: [structure] })), structure);
await menu("open");
await page.waitForFunction(() => window.rnaDraw.drawing?.x.length === 9 && !document.querySelector(".busy"));
expect((await page.title()) === "hairpin · rna_draw", `the window is titled after the file (${await page.title()})`);

// View ▸ tools and theme; Edit ▸ Undo steps the drawing back.
for (const tool of ["move", "rotate", "edit", "select"]) {
  await menu(`tool-${tool}`);
  await page.waitForFunction((tool) => window.rnaDraw.tool === tool, tool);
}
const before = (await app()).dark;
await menu("theme");
await page.waitForFunction((before) => window.rnaDraw.dark !== before, before);
await page.getByRole("group", { name: "Tool" }).getByRole("button", { name: "Move" }).click(); // the Layout panel comes with it
await page.getByRole("button", { name: "Mirror", exact: true }).click();
expect((await app()).canUndo, "an edit can be undone");
await menu("undo");
await page.waitForFunction(() => !window.rnaDraw.canUndo);

// File ▸ Save and Export write where the save dialog says.
const document = await saved("save", "hairpin.rnadoc.json");
expect(document.includes('"rna_draw/document"'), "Save writes the drawing document");
expect((await saved("export-svg", "hairpin.svg")).startsWith("<svg"), "Export SVG writes an SVG");
expect((await saved("export-png", "hairpin.png")).length > 1000, "Export PNG writes an image");

// The last folder and the window size are remembered.
await shell.close();
const settings = JSON.parse(await readFile(join(work, "profile", "settings.json"), "utf8"));
expect(settings.folder === work && settings.bounds?.width > 0, `settings are kept (${JSON.stringify(settings)})`);
expect(errors.length === 0, `page errors: ${errors.join(" | ")}`);

console.log(failures.length ? failures.map((failure) => `FAIL ${failure}`).join("\n") : "desktop shell: all checks passed");
process.exit(failures.length ? 1 : 0);
