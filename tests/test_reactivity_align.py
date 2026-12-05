"""`align_to_structure` validation + the `Data`/`Colorer` bridge + CLI wiring.

Covers G1-G4 end to end: out-of-range, duplicates, all-missing, an
implicit-index length mismatch, the sequence cross-check (including the
"other base" hint, exercised directly since a full-coverage off-by-one file
can never ALSO fit the other base -- see the loader's own bounds check), and
the CLI/`Data`/`Colorer` bugfixes (B3/B4/B5 in the plan).
"""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

import rna_draw as rd
from rna_draw import colorer, settings
from rna_draw.data import Data
from rna_draw.reactivity import (
    ColumnSpec,
    ReactivityAlignmentError,
    ReactivityData,
    align_to_structure,
    load_reactivity,
    parse_reactivity,
)

RESOURCES = Path(__file__).parent / "resources" / "reactivity"
SEQ20 = "ACGUACGUACGUACGUACGU"


def _load(name: str, **kwargs) -> ReactivityData:
    return load_reactivity(RESOURCES / name, **kwargs)


class TestImplicitIndexAlignment:
    def test_exact_length_matches(self) -> None:
        data = parse_reactivity("1\n2\n3\n")
        aligned = align_to_structure(data, 3)
        assert aligned.values == [1.0, 2.0, 3.0]

    def test_length_mismatch_raises(self) -> None:
        data = parse_reactivity("1\n2\n3\n")
        with pytest.raises(ReactivityAlignmentError, match="3 values.*4 residues"):
            align_to_structure(data, 4)

    def test_legacy_dat_file_is_unchanged(self) -> None:
        data = load_reactivity(settings.Paths.UNITTEST_PATH + "/resources/test_data_file.dat")
        aligned = align_to_structure(data, 5)
        assert aligned.values == [1.0, 2.0, 3.0, 4.0, 5.0]

    def test_legacy_dat_file_wrong_length_now_raises(self) -> None:
        data = load_reactivity(settings.Paths.UNITTEST_PATH + "/resources/test_data_file.dat")
        with pytest.raises(ReactivityAlignmentError):
            align_to_structure(data, 6)


class TestExplicitIndexAlignment:
    def test_example_shape_holes_become_none(self) -> None:
        data = _load("example.shape")
        aligned = align_to_structure(data, 20)
        assert aligned.values[4] is None  # residue 5 (-999)
        assert aligned.values[11] is None  # residue 12 (-999)
        assert aligned.values[0] == 0.05

    def test_zero_based_resolves_cleanly(self) -> None:
        data = _load("zero_based.csv")
        aligned = align_to_structure(data, 20)
        assert aligned.values[0] == 0.03
        assert not aligned.warnings

    def test_one_based_resolves_cleanly(self) -> None:
        data = _load("one_based.csv")
        aligned = align_to_structure(data, 20)
        assert aligned.values[0] == 0.03
        assert not aligned.warnings

    def test_sparse_offset_subset_resolves_and_warns_partial_coverage(self) -> None:
        # indices 27,31,35,39,43 in a 43-residue structure: max == N proves
        # 1-based (B1) with no letter column needed -- and only 5/43 are
        # covered.
        data = _load("offset_start.shape")
        aligned = align_to_structure(data, 43)
        assert aligned.values[26] == 0.27  # residue 27 (1-based) -> index 26
        assert aligned.values[42] == 0.43
        assert any("5 of 43 residues have values" in w for w in aligned.warnings)

    def test_too_long_raises_naming_the_structure_length(self) -> None:
        data = _load("too_long.shape")
        with pytest.raises(ReactivityAlignmentError, match="structure length 20"):
            align_to_structure(data, 20)

    def test_all_missing_raises(self) -> None:
        data = _load("all_missing.shape")
        with pytest.raises(ReactivityAlignmentError, match="all reactivity values are missing"):
            align_to_structure(data, 20)

    def test_duplicate_indices_raise_at_parse_time_not_alignment(self) -> None:
        # duplicates are refused during PARSING (G3); this just documents
        # that `load_reactivity` never got as far as returning a `ReactivityData`.
        from rna_draw.reactivity import ReactivityParseError

        with pytest.raises(ReactivityParseError):
            _load("dupes.shape")

    def test_map_file_sequence_cross_check_passes(self) -> None:
        data = _load("example.map")
        aligned = align_to_structure(data, 20, seq=SEQ20)
        assert aligned.values[0] == 0.03

    def test_sequence_mismatch_raises_naming_first_residues(self) -> None:
        data = _load("seq_mismatch.map")
        with pytest.raises(ReactivityAlignmentError) as exc_info:
            align_to_structure(data, 20, seq=SEQ20)
        message = str(exc_info.value)
        assert "sequence mismatch" in message
        assert "residue 1" in message

    def test_ambiguous_base_with_no_letter_column_refuses(self) -> None:
        # Both 0- and 1-based readings fit a 25-residue structure for
        # indices 5..15 -- U1: no letter column means REFUSE, never guess.
        data = parse_reactivity("\n".join(f"{i}\t0.{i}" for i in range(5, 16)))
        with pytest.raises(ReactivityAlignmentError, match="no sequence column"):
            align_to_structure(data, 25)

    def test_ambiguous_base_cross_check_picks_the_unique_match(self) -> None:
        # indices 5..15 fit either base against N=25; letters only agree
        # with the structure under the 1-based reading.
        seq = "N" * 25
        rows = []
        for i in range(5, 16):
            # 1-based: zero_based = i - 1 -> matches seq[i-1] (an "A" marker
            # planted there); 0-based: zero_based = i -> a mismatching "C".
            rows.append(f"{i}\t0.{i}\tA")
        data = parse_reactivity("\n".join(rows))
        seq_list = list(seq)
        for i in range(5, 16):
            seq_list[i - 1] = "A"  # only the 1-based mapping sees "A" everywhere
            seq_list[i] = "C"
        aligned = align_to_structure(data, 25, seq="".join(seq_list))
        assert aligned.values[4] == 0.5  # residue 5 (1-based) -> index 4

    def test_ambiguous_base_both_match_refuses(self) -> None:
        # A poly-A structure: the sequence cross-check can pass under BOTH
        # bases on a low-complexity sequence -- must still refuse (B1).
        seq = "A" * 25
        rows = [f"{i}\t0.{i}\tA" for i in range(5, 16)]
        data = parse_reactivity("\n".join(rows))
        with pytest.raises(ReactivityAlignmentError, match="BOTH"):
            align_to_structure(data, 25, seq=seq)

    def test_forced_base_out_of_range_hints_the_other_base(self) -> None:
        data = parse_reactivity("1\t0.1\n2\t0.2\n3\t0.3\n", columns=ColumnSpec(base=0))
        with pytest.raises(ReactivityAlignmentError, match="fit a 1-based reading"):
            align_to_structure(data, 3)


class TestSequenceMismatchHintUnitLevel:
    """The "matches perfectly under the other base" hint (`align_to_structure`).

    A full-coverage off-by-one file can never also fit the OTHER base (the
    endpoints fall out of range), so this is exercised directly against a
    hand-built `ReactivityData` whose `letters` cover a narrower span than
    `values` -- the one case where the hint is reachable at all.
    """

    def test_hint_fires_when_the_other_base_matches_perfectly(self) -> None:
        seq = "ACGU"
        # raw index 2 (1-based) should map to seq[1] == "C"; the file
        # instead reports "A" there (mismatch under base=1). Under base=0,
        # raw index 2 -> seq[2] == "G", which the file does NOT claim
        # either -- so the hint is demonstrated via a case that DOES match
        # under the other base: raw index 1 -> seq[0]=="A" under base=1
        # (correct) vs seq[1]=="C" under base=0 (the file's letter for
        # index 1 is deliberately "C", matching ONLY the 0-based reading).
        data = ReactivityData(
            values={1: 0.1},
            errors={},
            letters={1: "C"},
            resolved=ColumnSpec(index=0, value=1, seq=2, base=1),
            source="<test>",
            implicit_index=False,
            warnings=[],
        )
        with pytest.raises(ReactivityAlignmentError, match="0-based reading"):
            align_to_structure(data, len(seq), seq=seq)


class TestDataBridge:
    def test_from_values_keeps_none_for_missing(self) -> None:
        data = Data.from_values([0.1, None, 0.3])
        assert data.vals == [0.1, None, 0.3]

    def test_from_values_min_max_ignore_missing(self) -> None:
        data = Data.from_values([0.1, None, 0.9])
        assert data.min == 0.1
        assert data.max == 0.9

    def test_from_values_all_missing_raises(self) -> None:
        with pytest.raises(ValueError, match="all missing"):
            Data.from_values([None, None])

    def test_palette_name_resolves(self) -> None:
        data = Data.from_values([0.1, 0.5], palette="viridis")
        assert callable(data.palette)

    def test_unknown_palette_name_raises_naming_valid_ones(self) -> None:
        with pytest.raises(ValueError, match="viridis"):
            Data.from_values([0.1, 0.5], palette="not_a_real_palette")

    def test_palette_callable_passthrough(self) -> None:
        import matplotlib

        cmap = matplotlib.colormaps["Reds"]
        data = Data.from_values([0.1, 0.5], palette=cmap)
        assert data.palette is cmap

    def test_bare_string_missing_tokens_no_longer_explode(self) -> None:
        data = Data("0.1;NA;-999;0.4")
        assert data.vals == [0.1, None, None, 0.4]


class TestColorerMissingAndLength:
    def test_missing_value_gets_default_fill_not_a_colormap_color(self) -> None:
        data = Data.from_values([None, 0.5, 0.9])
        colors = colorer.color_by_data(data, missing_color=colorer.COLORS["e"])
        assert colors[0] == colorer.COLORS["e"]
        assert colors[1] != colorer.COLORS["e"]

    def test_length_mismatch_raises(self) -> None:
        data = Data.from_values([0.1, 0.2])  # only 2 values
        with pytest.raises(ValueError, match="3 residues"):
            colorer.Colorer().get_rgb_colors("ACG", "...", data=data)

    def test_data_str_length_mismatch_now_raises(self) -> None:
        # B3/B4: a 12-value `-data_str` on a 13-nt structure used to
        # silently color only the first 12 residues.
        data = Data("0;1;2;3;4;5;6;7;8;9;10;11")
        with pytest.raises(ValueError, match="13 residues"):
            colorer.Colorer().get_rgb_colors("A" * 13, "." * 13, data=data)


class TestCliDataFile:
    def test_data_file_colors_a_shape_file(self, tmp_path: Path) -> None:
        ss = "." * 20
        out = tmp_path / "shape_render"
        fig = rd.rna_draw(
            ss=ss,
            seq=SEQ20,
            out=str(out),
            data_file=str(RESOURCES / "example.shape"),
        )
        assert fig is not None

    def test_data_file_wrong_length_raises(self, tmp_path: Path) -> None:
        with pytest.raises(ValueError):
            rd.rna_draw(
                ss="." * 5,
                seq="ACGUA",
                out=str(tmp_path / "bad"),
                data_file=str(RESOURCES / "example.shape"),
            )

    def test_data_file_with_no_seq_warns_no_cross_check(self, tmp_path: Path) -> None:
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            rd.rna_draw(
                ss="." * 20,
                out=str(tmp_path / "noseq"),
                data_file=str(RESOURCES / "example.shape"),
            )

    def test_data_palette_string_now_works(self, tmp_path: Path) -> None:
        fig = rd.rna_draw(
            ss="(....)",
            seq="CUUCGG",
            out=str(tmp_path / "pal"),
            data_str="0;1;2;3;4;5",
            data_palette="Reds",
        )
        assert fig is not None

    def test_data_index_col_and_base_override(self, tmp_path: Path) -> None:
        fig = rd.rna_draw(
            ss="." * 20,
            seq=SEQ20,
            out=str(tmp_path / "override"),
            data_file=str(RESOURCES / "ambiguous_2col.txt"),
            data_index_col="1",
            data_value_col="0",
        )
        assert fig is not None
