import { describe, expect, it } from "vitest";
import { draw, layout } from "./lib";

const count = (text: string, piece: string) => text.split(piece).length - 1;

describe("the rna-draw library", () => {
  it("draws a structure as a standalone SVG and says where each nucleotide is", async () => {
    const { svg, width, height, flagged, x, y } = await draw("((((....))))", { sequence: "GGCAGAAAUGCC" });
    expect(svg.startsWith(`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${width} ${height}"`)).toBe(true);
    expect(flagged).toBe(false);
    expect(x).toHaveLength(12);
    expect([...x, ...y].every((value, k) => value > 0 && value < (k < 12 ? width : height))).toBe(true);
    for (const letter of "GCAU") expect(svg).toContain(`>${letter}</text>`);
  });

  it("reads the sequence line and strands from the text, as the editor does", async () => {
    const typed = await draw("GGCAGC+GCUGCC\n((((((+))))))", { color: "strand" });
    const given = await draw("((((((&))))))", { sequence: "GGCAGC&GCUGCC", color: "strand" });
    expect(typed.svg).toBe(given.svg);
    expect(count(typed.svg, ">5′</text>")).toBe(2);
  });

  it("takes data, a style, a theme and a background", async () => {
    const plain = await draw("(((...)))");
    const styled = await draw("(((...)))", { data: [0, 1, null, 2, 3, 4, 1, 0, 0], style: "rings", dark: true, background: "#000000", theme: { ink: "#abcdef" }, numbers: false });
    expect(styled.svg).toContain('fill="#000000"/>');
    expect(styled.svg).toContain("#abcdef");
    expect(styled.svg).not.toBe(plain.svg);
    expect(plain.svg).not.toContain("<rect");
    await expect(draw("(((...)))", { data: [1, 2] })).rejects.toThrow(/2 values for 9 nucleotides/);
    await expect(draw("(((...))")).rejects.toThrow();
  });

  it("lays out without drawing, with the layout options", async () => {
    const standard = await layout("((((....))))..((((....))))"), wide = await layout("((((....))))..((((....))))", { helixWidth: 2 });
    expect(standard.flagged).toBe(false);
    expect(standard.x).toHaveLength(26);
    expect(Math.hypot(wide.x[0] - wide.x[11], wide.y[0] - wide.y[11])).toBeGreaterThan(1.5 * Math.hypot(standard.x[0] - standard.x[11], standard.y[0] - standard.y[11]));
    expect((await layout("((..))..", { diagram: "arc_plot" })).diagram).toBe("arc_plot");
  });
});
