"""`rna_draw.figure`: the thin wrapper over the C++ SVG renderer."""

import math

import pytest

import rna_draw as rd

HAIRPIN = "((((....)))).."
SEQUENCE = "GGCAGAAAUGCCAA"


def test_figure_is_svg_a_notebook_can_show():
    drawn = rd.figure(HAIRPIN, SEQUENCE)
    assert drawn.svg.startswith("<svg xmlns")
    assert drawn._repr_svg_() == drawn.svg
    assert drawn.svg.count("<circle") == len(HAIRPIN)
    assert not drawn.flagged
    assert drawn.engine_name == "production"


def test_data_selects_data_coloring_and_none_is_missing():
    values = [0.0] * len(HAIRPIN)
    values[4] = 1.0
    values[5] = None
    values[6] = math.nan
    svg = rd.figure(HAIRPIN, SEQUENCE, data=values).svg
    assert svg.count('fill="#a8102c"') == 1  # top of the ramp
    assert svg.count('fill="#b4bcb8"') == 2  # no data


def test_numbers_can_be_turned_off_or_spaced():
    assert ">10<" in rd.figure(HAIRPIN).svg
    assert ">10<" not in rd.figure(HAIRPIN, numbers=False).svg
    assert ">5<" in rd.figure(HAIRPIN, numbers=5).svg


def test_plus_separates_strands():
    drawn = rd.figure("((((+))))", "GGCC+GGCC", color="strand")
    assert drawn.svg.count("<circle") == 8
    assert drawn.svg.count(">5′<") == 2
    assert drawn.svg.count(">3′<") == 2


def test_save_writes_the_svg(tmp_path):
    drawn = rd.figure(HAIRPIN)
    assert drawn.save(tmp_path / "hairpin.svg").read_text(encoding="utf-8") == drawn.svg


@pytest.mark.parametrize(
    "kwargs",
    [
        {"sequence": "GG"},
        {"data": [1.0]},
        {"color": "rainbow"},
        {"style": "cubes"},
    ],
)
def test_bad_input_raises_value_error(kwargs):
    with pytest.raises(ValueError):
        rd.figure(HAIRPIN, **kwargs)


def test_a_misplaced_strand_separator_raises_value_error():
    with pytest.raises(ValueError):
        rd.figure("+(())")
