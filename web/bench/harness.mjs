// Serves the built app (web/dist) and opens it in headless Chromium.
import { createServer } from "node:http";
import { readFile } from "node:fs/promises";
import { extname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { chromium } from "playwright";

const DIST = fileURLToPath(new URL("../dist", import.meta.url));
const MIME = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".wasm": "application/wasm" };

/** @returns the page on the app's first drawing, the errors it logs, and `close`. */
export async function openApp(options = {}) {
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
  await page.goto(`http://127.0.0.1:${server.address().port}/`);
  // The app starts with nothing open; the landing's first example gets it going.
  const landing = { card: await page.locator(".landing").textContent(), status: await page.locator("header .doc").textContent(), drawn: await page.evaluate(() => !!window.rnaDraw.drawing) };
  await page.locator(".landing button.link").first().click();
  await page.waitForFunction(() => document.querySelector(".verdict"));
  return { page, errors, landing, close: () => browser.close().then(() => server.close()) };
}

/** Two animation frames: what was asked for is on screen. */
export const frames = (page) => page.evaluate(() => new Promise((r) => requestAnimationFrame(() => requestAnimationFrame(r))));
export const click = (page, name) => page.getByRole("button", { name, exact: true }).click();
export const setTool = (page, name) => page.getByRole("group", { name: "Tool" }).getByRole("button", { name }).click();
/** Opens the structure sheet under the drawing's name, if it is not open already. */
export const openSheet = async (page) => (await page.locator(".sheet").count()) || page.locator(".docchip").click();
/** Draws `text` from the structure sheet, then picks `tool`. */
export async function draw(page, text, tool = "Select") {
  await openSheet(page);
  await page.locator("textarea").first().fill(text);
  await click(page, "Draw");
  await page.waitForFunction(() => !document.querySelector(".busy"));
  await setTool(page, tool);
  await frames(page);
}

export const examples = JSON.parse(await readFile(new URL("../src/examples.json", import.meta.url), "utf8"));
