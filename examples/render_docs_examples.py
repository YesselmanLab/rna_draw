"""Draws the figures of docs/examples.md, light and dark, from the Python shown beside each one.

Run after changing an example: `.venv/bin/python examples/render_docs_examples.py`.
The page is the only copy of the code: the first Python block is the setup every example shares,
and each figure is made by the first Python block after its image.
"""

from __future__ import annotations

import os
import re
import sys
import tempfile
from pathlib import Path

import rna_draw

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "examples.md"
IMAGE = re.compile(r"!\[[^\]]*\]\(images/examples/([\w-]+)\.svg\)")
PYTHON = re.compile(r"```python\n(.*?)```", re.S)
DESIGNS = (
    "name,sequence,structure\n"
    "hairpin,GGGACUUCGGUCCC,(((((....)))))\n"
    "duplex,GGCAGC&GCUGCC,((((((&))))))\n"
)


def _block(text: str) -> str:
    """Returns the first Python block of `text`, without the indent a card gives it."""
    found = PYTHON.search(text)
    if found is None:
        raise ValueError("no Python block")
    lines = found.group(1).splitlines()
    indent = min(len(line) - len(line.lstrip()) for line in lines if line.strip())
    return "\n".join(line[indent:] for line in lines)


class _Dark:
    """`rd` for the dark copy of each figure: the same calls, in dark colors."""

    read_table = staticmethod(rna_draw.read_table)

    @staticmethod
    def figure(*args, **options):
        return rna_draw.figure(*args, **{"dark": True, **options})

    @staticmethod
    def grid(*args, **options):
        return rna_draw.grid(*args, **{"dark": True, **options})


def _figure_svg(code: str, names: dict) -> str:
    """Runs `code` and returns its last expression, a figure, as SVG."""
    head, _, last = code.strip().rpartition("\n")
    while last.startswith((" ", ")")) and head:
        head, _, line = head.rpartition("\n")
        last = f"{line}\n{last}"
    exec(head, names)
    return eval(last, names)._repr_svg_()


def render(out_dir: Path) -> list[str]:
    """Writes each example into `out_dir` as `name.svg` and `name-dark.svg`.

    Args:
        out_dir: Directory the figures go in.

    Returns:
        The names of the figures written.
    """
    setup, *cards = IMAGE.split(PAGE.read_text())
    names: dict = {}
    exec(_block(setup), names)
    out_dir = out_dir.resolve()
    written = []
    with tempfile.TemporaryDirectory() as work:
        os.chdir(work)
        Path("designs.csv").write_text(DESIGNS)
        for name, text in zip(cards[::2], cards[1::2]):
            code = _block(text)
            (out_dir / f"{name}.svg").write_text(_figure_svg(code, dict(names)))
            (out_dir / f"{name}-dark.svg").write_text(_figure_svg(code, {**names, "rd": _Dark}))
            written.append(name)
        os.chdir(ROOT)
    return written


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "images" / "examples"
    print(f"{len(render(target))} figures written to {target}")
