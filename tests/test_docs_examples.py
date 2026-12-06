"""The examples page: every figure on it is drawn by the code shown beside it."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SCRIPT = ROOT / "examples" / "render_docs_examples.py"
IMAGES = ROOT / "docs" / "images" / "examples"


def test_every_example_on_the_page_draws_its_figure(tmp_path):
    spec = importlib.util.spec_from_file_location("render", SCRIPT)
    render = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(render)
    written = render.render(tmp_path)
    assert written, "no examples found"
    for name in written:
        assert (IMAGES / f"{name}.svg").exists(), f"{name}.svg is not in docs/images"
        assert (tmp_path / f"{name}.svg").read_text().startswith("<svg")
