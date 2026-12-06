"""The table reader and the command line's batch mode."""

import json
import sys
from pathlib import Path

import pytest

from rna_draw import TableRow, read_table
from rna_draw.draw import main
from rna_draw.table import table_rows

HAIRPIN = TableRow("hairpin", "((((....))))", "GGACUUCGGUCC", [0.1] * 11 + [None])
DUPLEX = TableRow("duplex", "((((((&))))))", "GGCAGC&GCUGCC")
VALUES = " ".join(["0.1"] * 11 + ["NA"])


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def test_csv_with_quoted_data_and_an_empty_data_cell(tmp_path):
    text = (
        "Name,Sequence,Structure,Data\n"
        f'hairpin,GGACUUCGGUCC,((((....)))),"{VALUES.replace(" ", ", ")}"\n'
        "duplex,GGCAGC&GCUGCC,((((((&)))))),\n"
    )
    assert read_table(write(tmp_path, "designs.csv", text)) == [HAIRPIN, DUPLEX]


def test_tsv_and_other_column_names(tmp_path):
    text = f"id\tseq\tdot_bracket\treactivity\nhairpin\tGGACUUCGGUCC\t((((....))))\t[{VALUES}]\n"
    assert read_table(write(tmp_path, "designs.tsv", text)) == [HAIRPIN]


def test_rows_without_a_structure_are_skipped_and_unnamed_rows_are_numbered(tmp_path):
    rows = read_table(write(tmp_path, "t.csv", "structure\n(((...)))\n\n((....))\n"))
    assert [(row.name, row.structure) for row in rows] == [
        ("row 1", "(((...)))"),
        ("row 2", "((....))"),
    ]


@pytest.mark.parametrize(
    "frame",
    [
        [{"name": "hairpin", "structure": "((((....))))", "data": [0.5] * 12}],
        {
            "columns": ["name", "structure", "data"],
            "data": [["hairpin", "((((....))))", [0.5] * 12]],
        },
        {"name": {"0": "hairpin"}, "structure": {"0": "((((....))))"}, "data": {"0": [0.5] * 12}},
        {"0": {"name": "hairpin", "structure": "((((....))))", "data": [0.5] * 12}},
    ],
)
def test_json_in_every_layout_pandas_writes(tmp_path, frame):
    rows = read_table(write(tmp_path, "t.json", json.dumps(frame)))
    assert rows == [TableRow("hairpin", "((((....))))", "", [0.5] * 12)]


def test_json_lines(tmp_path):
    text = '{"name": "a", "ss": "(...)"}\n\n{"name": "b", "ss": "(....)"}\n'
    assert [row.name for row in read_table(write(tmp_path, "t.jsonl", text))] == ["a", "b"]


def test_what_cannot_be_read_says_why(tmp_path):
    with pytest.raises(ValueError, match='no "structure" column among: x, y'):
        read_table(write(tmp_path, "t.csv", "x,y\n1,2\n"))
    with pytest.raises(ValueError, match="a table ends in"):
        read_table(write(tmp_path, "t.ct", ""))
    with pytest.raises(ValueError, match="odd: the data holds something that is not a number"):
        table_rows([{"name": "odd", "structure": "(...)", "data": "1 2 x 4 5"}])


def run(monkeypatch, *arguments):
    monkeypatch.setattr(sys, "argv", ["rna_draw", *map(str, arguments)])
    main()


@pytest.mark.parametrize("jobs", [1, 2])
def test_batch_draws_a_figure_per_row(tmp_path, monkeypatch, capsys, jobs):
    text = f'name,sequence,structure,data\nhairpin,GGACUUCGGUCC,((((....)))),"{VALUES}"\n'
    text += "hairpin,,((((....)))),\na/b,,(((...))),\n"
    out = tmp_path / "figures"
    run(monkeypatch, "-table", write(tmp_path, "t.csv", text), "-out", out, "-jobs", jobs)
    assert sorted(path.name for path in out.iterdir()) == [
        "a_b.png",
        "hairpin-2.png",
        "hairpin.png",
    ]
    assert "3 of 3 structures drawn" in capsys.readouterr().out


def test_batch_draws_the_rest_when_a_row_cannot_be_drawn(tmp_path, monkeypatch):
    table = write(
        tmp_path, "t.csv", "name,structure,data\ngood,((((....)))),\nshort,((....)),1 2 3\n"
    )
    out = tmp_path / "figures"
    with pytest.raises(
        SystemExit, match="not drawn: short: the data holds 3 values for 8 nucleotides"
    ):
        run(monkeypatch, "-table", table, "-out", out)
    assert [path.name for path in out.iterdir()] == ["good.png"]


def test_a_bracket_with_no_partner_is_refused(monkeypatch, tmp_path):
    with pytest.raises(SystemExit, match=r"error: Unmatched '\(' at position 1"):
        run(monkeypatch, "-ss", "((((....)))", "-out", tmp_path / "bad")
    assert not (tmp_path / "bad.png").exists()


EXAMPLES = Path(__file__).resolve().parent.parent / "docs" / "files"


@pytest.mark.parametrize("suffix", ["csv", "tsv", "json", "jsonl", "parquet"])
def test_the_example_tables_of_the_docs_all_read_as_the_same_rows(suffix):
    if suffix == "parquet":
        pytest.importorskip("pyarrow")
    rows = read_table(EXAMPLES / f"designs.{suffix}")
    assert [row.name for row in rows] == ["hairpin", "two-hairpins", "duplex"]
    assert rows[0].structure == "(((((....)))))" and rows[2].sequence == "GGCAGC&GCUGCC"
    assert rows[0].data[3] == 0.61 and rows[0].data[8] is None
    assert rows[1].data is None


def test_the_one_column_example_table_reads():
    assert [row.structure for row in read_table(EXAMPLES / "structures-only.csv")] == [
        "(((((....)))))",
        "((((....))))..((((....))))",
    ]
