// Speed benchmark of the built app in headless Chromium: layout time, full
// redraw, and frame time while panning, per structure size.
// Usage: npm run build && npm run bench   (serves web/dist itself)
import { examples, openApp } from "./harness.mjs";

const t0 = Date.now();
const { page, close } = await openApp();
console.log(`cold start to first drawing: ${Date.now() - t0} ms`);

const big = examples.find((e) => e.id === "big").structure;
const cases = [
  ...examples.map((e) => [e.label, e.structure]),
  ["Synthetic 5,000 nt", big.repeat(4) + ".".repeat(5000 - 4 * big.length)],
];

const LOD_NAMES = ["lines only", "shapes", "shapes + labels"];
for (const [label, structure] of cases) {
  await page.locator(".docchip").click(); // the structure box is in the sheet under the drawing's name
  const row = await page.evaluate(async ([ss, lodNames]) => {
    const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
    const frame = () => new Promise((r) => requestAnimationFrame(r));
    const status = () => `${Math.round(window.rnaDraw.view.scale * 100)}% · ${lodNames[window.rnaDraw.lod]}`;
    const textarea = document.querySelector("textarea");
    const canvas = document.querySelector("canvas");
    textarea.value = ss;
    textarea.dispatchEvent(new Event("input", { bubbles: true }));
    const start = performance.now();
    [...document.querySelectorAll("button")].find((b) => b.textContent === "Draw").click();
    await sleep(30);
    while (document.querySelector(".busy")) await sleep(10);
    await frame();
    await frame();
    const loadMs = performance.now() - start;
    const wheel = (dy, ctrl) =>
      canvas.dispatchEvent(new WheelEvent("wheel", {
        deltaY: dy, deltaX: ctrl ? 0 : 3, ctrlKey: ctrl, clientX: 800, clientY: 400, bubbles: true, cancelable: true,
      }));
    // Frame-to-frame interval while panning: 16.7 ms = a steady 60 fps.
    const pan = async () => {
      const gaps = [], draws = [];
      let last = performance.now();
      for (let i = 0; i < 90; i++) {
        wheel(i % 2 ? 5 : -5, false);
        await frame();
        const now = performance.now();
        gaps.push(now - last);
        last = now;
        draws.push(window.rnaDraw.drawMs);
      }
      const at = (list, q) => [...list].sort((a, b) => a - b)[Math.floor(list.length * q)];
      return { frameP50: at(gaps, 0.5), frameP95: at(gaps, 0.95), drawP50: at(draws, 0.5), drawMax: at(draws, 0.999) };
    };
    const fit = { status: status(), ...(await pan()) };
    // Zoom until disks and letters show (level of detail 2), the costly case.
    for (let i = 0; i < 200 && window.rnaDraw.lod < 2; i++) {
      wheel(-20, true);
      await frame();
    }
    const mid = { status: status(), ...(await pan()) };
    // The worst case on screen: the most nucleotides that still get disks.
    for (let i = 0; i < 200 && window.rnaDraw.lod > 0; i++) {
      wheel(4, true);
      await frame();
    }
    wheel(-4, true);
    await frame();
    const disks = { status: status(), ...(await pan()) };
    return { n: ss.length, loadMs, layout: `${(window.rnaDraw.layoutSeconds * 1000).toFixed(0)} ms`, fit, mid, disks };
  }, [structure, LOD_NAMES]);
  const line = (v) =>
    `draw p50 ${v.drawP50.toFixed(1)} max ${v.drawMax.toFixed(1)} ms · frame p50 ${v.frameP50.toFixed(1)} p95 ${v.frameP95.toFixed(1)} ms · ${v.status}`;
  console.log(`\n${label} (${row.n.toLocaleString()} nt): layout ${row.layout}, click-to-drawn ${row.loadMs.toFixed(0)} ms`);
  console.log(`  fit     ${line(row.fit)}`);
  console.log(`  labels  ${line(row.mid)}`);
  console.log(`  disks   ${line(row.disks)}`);
}
await close();
