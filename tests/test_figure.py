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


def test_blunt_duplex_end_is_a_clean_layout():
    duplex = rd.figure("((((+))))", "GGCC+GGCC")
    assert duplex.engine_name == "production" and not duplex.flagged
    assert duplex.svg.count("<circle") == 8
    assert rd.figure("(((())))").flagged  # one chain cannot close an empty hairpin


def test_editor_is_a_frame_whose_link_carries_the_drawing():
    opened = rd.editor("((((+))))", "GGCC+GGCC", name="duplex 1", url="http://localhost:8771/")
    assert opened.url == (
        "http://localhost:8771/#structure=%28%28%28%28%2B%29%29%29%29"
        "&sequence=GGCC%2BGGCC&name=duplex%201&theme=light"
    )
    assert rd.editor("(((...)))", dark=True).url.endswith("&theme=dark")
    assert f'<iframe src="{opened.url}"' in opened._repr_html_()


def test_grid_places_every_structure_at_one_scale_with_its_name():
    small, large = "((((....))))", "((((....))))....((((....))))"
    drawn = rd.grid([small, large, rd.figure(small)], names=["a", "b & c", "d"], columns=2)
    assert drawn.svg.count("<svg ") == 4  # the grid and three tiles
    assert drawn.svg.count("<circle") == 2 * len(small) + len(large)
    assert ">b &amp; c</text>" in drawn.svg
    assert rd.figure(small).svg.split("\n", 1)[1] in drawn.svg  # a tile is the figure, unscaled
    assert not drawn.flagged and drawn.num_overlaps == 0


def test_grid_scales_down_to_the_width_and_refuses_mismatched_lists():
    wide = rd.grid(["((((....))))"] * 6, columns=6, width=300)
    assert 'width="300"' in wide.svg.split("\n", 1)[0]
    with pytest.raises(ValueError, match="1 names for 2 structures"):
        rd.grid(["(...)", "(...)"], names=["only one"])
    with pytest.raises(ValueError, match="columns"):
        rd.grid(["(...)"], columns=0)


def test_a_pseudoknot_stack_is_drawn_as_one_mark():
    svg = rd.figure("((((..[[[[..))))..]]]]").svg
    assert svg.count("stroke-dasharray") == 1  # one joining line for the four pairs
    assert rd.figure("((((..[..))))..]").svg.count("stroke-dasharray") == 1


@pytest.mark.parametrize("width", [0, -1, float("nan"), float("inf")])
def test_helix_width_must_be_a_positive_number(width):
    with pytest.raises(ValueError, match="helix_width must be a positive number"):
        rd.figure("((...))", helix_width=width)


def test_background_cannot_add_markup():
    unsafe = '"/><script>alert(1)</script>'
    assert "<script" not in rd.figure("((...))", background=unsafe).svg
    assert "<script" not in rd.grid(["((...))"], background=unsafe).svg


def test_helix_width_moves_the_strands_apart():
    # The first engine cannot close these small loops around a wide pair.
    structure = "(((.(((...)))...)))"
    for width in (1.5, 2.5):
        wide = rd.figure(structure, helix_width=width)
        assert not wide.flagged
        assert wide.num_overlaps == 0
        assert "2147483647" not in wide.svg  # every nucleotide has a place


def test_docking_draws_a_pseudoknot_as_a_helix():
    docked = rd.figure("((((..[[[[..))))..]]]]", dock_pseudoknots=True)
    assert not docked.flagged
    assert docked.num_overlaps == 0
    assert "stroke-dasharray" not in docked.svg  # rungs, no joining line


def test_a_file_of_several_strands_reads_as_figure_takes_it(tmp_path):
    from rna_draw.io_formats import parse_structure_file

    duplex = tmp_path / "duplex.dbn"
    duplex.write_text(">duplex\nGGGG&CCCC\n((((&))))\n")
    structure, sequence, name = parse_structure_file(str(duplex))
    assert (structure, sequence, name) == ("((((+))))", "GGGG+CCCC", "duplex")
    assert not rd.figure(structure, sequence).flagged
    unmatched = tmp_path / "unmatched.dbn"
    unmatched.write_text("GGGAAACC\n(((...))\n")
    with pytest.raises(ValueError, match="Unmatched"):
        parse_structure_file(str(unmatched))


@pytest.mark.parametrize("length", [1, 2, 3, 4, 5, 40])
def test_a_circle_plot_is_not_flagged(length):
    drawn = rd.figure("." * length, diagram="circle_plot")
    assert not drawn.flagged and drawn.num_overlaps == 0
