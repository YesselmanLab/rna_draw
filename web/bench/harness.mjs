// Serves the built app (web/dist) and opens it in headless Chromium.
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright";

const DIST = fileURLToPath(new URL("../dist", import.meta.url));
const MIME = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".wasm": "application/wasm" };

/**
 * Overlap warnings are off on a first visit; the checks are of the editor with them on, unless
 * `overlapWarnings: false` asks for the first visit itself.
 * @returns the page on the app's opening drawing, the errors it logs, and `close`.
 */
export async function openApp({ overlapWarnings = true, ...options } = {}) {
  const server = createServer(async (request, response) => {
    const path = join(DIST, request.url === "/" ? "index.html" : request.url.split("?")[0]);
    try {
      response.writeHead(200, { "content-type": MIME[extname(path)] ?? "application/octet-stream" });
      response.end(await readFile(path));
    } catch {
      response.writeHead(404).end();
    }
  });
  await new Promise((resolve) => server.listen(0, "127.0.0.1", resolve));
  const browser = await chromium.launch();
  const page = await browser.newPage({ viewport: { width: 1440, height: 900 }, deviceScaleFactor: 2, ...options });
  const errors = [];
  page.on("console", (message) => message.type() === "error" && errors.push(message.text()));
  page.on("pageerror", (error) => errors.push(String(error)));
  if (overlapWarnings) await page.addInitScript(() => localStorage.getItem("rna_draw.show_overlap_warnings") ?? localStorage.setItem("rna_draw.show_overlap_warnings", "on"));
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  // The app opens on its first example.
  await page.waitForFunction(() => window.rnaDraw?.drawing);
  const start = { landing: await page.locator(".landing").count(), status: await page.locator("header .doc, .docchip").first().textContent() };
  return { page, errors, start, close: () => browser.close().then(() => server.close()) };
}

/** Two animation frames: what was asked for is on screen. */
export const frames = (page) => page.evaluate(() => new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r))));
export const click = (page, name) => page.getByRole("button", { name, exact: true }).click();
/** Picks what the nucleotides are colored by, in the Style panel. */
export const colorBy = (page, name) => page.locator("#color-by").selectOption({ label: name });
export const setTool = (page, name) => page.getByRole("group", { name: "Tool" }).getByRole("button", { name }).click();
/** Runs `action` with `name` in hand (the side panel holds only that tool's controls), then takes the earlier tool back. */
export async function withTool(page, name, action) {
  const before = await page.evaluate(() => window.rnaDraw.tool);
  await setTool(page, name);
  const result = await action();
  await page.waitForFunction(() => !document.querySelector(".busy") && document.querySelector(".rail"));
  await setTool(page, { select: "Style", move: "Move", rotate: "Rotate", edit: "Edit" }[before]);
  return result;
}
/** Opens the structure sheet under the drawing's name, if it is not open already. */
export const openSheet = async (page) => (await page.locator(".sheet").count()) || page.locator(".docchip").click();
/** Draws `text` from the structure sheet, then picks `tool`. */
export async function draw(page, text, tool = "Style") {
  await openSheet(page);
  await page.locator("textarea").first().fill(text);
  await click(page, "Draw");
  await page.waitForFunction(() => !document.querySelector(".busy"));
  await setTool(page, tool);
  await frames(page);
}

export const examples = JSON.parse(await readFile(new URL("../src/examples.json", import.meta.url), "utf8"));
