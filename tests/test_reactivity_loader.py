"""Sniffing + parsing tests for `rna_draw.reactivity` (no structure alignment).

Assertions target ERROR MESSAGE CONTENT, not just exception type -- the
plan's own instruction, since a vague message is how a real user ends up
guessing (and silently misaligning) instead of fixing their `ColumnSpec`.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from rna_draw.reactivity import ColumnSpec, ReactivityParseError, load_reactivity, parse_reactivity
from rna_draw.reactivity.model import parse_value

RESOURCES = Path(__file__).parent / "resources" / "reactivity"


def _load(name: str, **kwargs):
    return load_reactivity(RESOURCES / name, **kwargs)


class TestMissingTokens:
    def test_all_missing_tokens_parse_to_none(self) -> None:
        for token in ("", "na", "NA", "n/a", "N/A", "nan", "NaN", "none", "null", ".", "-", "?"):
            assert parse_value(token) is None

    def test_sentinel_exact_values_are_missing(self) -> None:
        assert parse_value("-999") is None
        assert parse_value("-999.0") is None
        assert parse_value("-999.00") is None

    def test_negative_non_sentinel_values_are_kept(self) -> None:
        # Real background-subtracted reactivities can be legitimately
        # negative -- only the EXACT sentinels above count as missing (G4).
        assert parse_value("-0.5") == -0.5
        assert parse_value("-2.3") == -2.3
        assert parse_value("-998.9") == -998.9

    def test_unparseable_text_raises(self) -> None:
        with pytest.raises(ValueError):
            parse_value("banana")


class TestImplicitIndexLegacyPath:
    def test_bare_values_parse_in_line_order(self) -> None:
        data = parse_reactivity("1\n2\n3\n4\n5\n")
        assert data.implicit_index is True
        assert data.values == {0: 1.0, 1: 2.0, 2: 3.0, 3: 4.0, 4: 5.0}

    def test_a_strictly_increasing_1col_file_warns_but_still_parses(self) -> None:
        data = parse_reactivity("1\n2\n3\n")
        assert any("index list" in w for w in data.warnings)

    def test_header_row_is_stripped_from_a_1column_file(self) -> None:
        data = parse_reactivity("reactivity\n0.1\n0.2\n0.3\n")
        assert data.values == {0: 0.1, 1: 0.2, 2: 0.3}

    def test_missing_tokens_in_a_bare_file_do_not_explode(self) -> None:
        data = parse_reactivity("0.1\nNA\n0.3\n-999\n")
        assert data.values == {0: 0.1, 1: None, 2: 0.3, 3: None}


class TestDelimiterAndHeaderSniffing:
    def test_tab_delimited_2col_parses(self) -> None:
        data = parse_reactivity("1\t0.1\n2\t0.2\n3\t0.3\n")
        assert data.values == {1: 0.1, 2: 0.2, 3: 0.3}

    def test_comma_delimited_parses(self) -> None:
        data = parse_reactivity("1,0.1\n2,0.2\n3,0.3\n")
        assert data.values == {1: 0.1, 2: 0.2, 3: 0.3}

    def test_whitespace_delimited_parses(self) -> None:
        data = parse_reactivity("1   0.1\n2   0.2\n3   0.3\n")
        assert data.values == {1: 0.1, 2: 0.2, 3: 0.3}

    def test_a_map_letter_column_does_not_fake_a_header(self) -> None:
        # a headerless `.map`-style row: idx, value, error, nt -- the bare
        # single-letter "A" must not be mistaken for a header cell.
        data = parse_reactivity("1\t0.1\t0.01\tA\n2\t0.2\t0.02\tC\n3\t0.3\t0.03\tG\n")
        assert data.resolved.has_header is False


class TestShapeMapperHeaderRoles:
    def test_reactivity_profile_wins_over_norm_profile(self) -> None:
        """U2: the RAW `Reactivity_profile` column wins, never `Norm_profile`."""
        data = _load("shapemapper_profile.txt")
        assert data.resolved.value == 8  # Reactivity_profile column position
        assert data.values[1] == 0.04  # NOT 0.08 (Norm_profile's value)

    def test_nucleotide_column_reclassified_to_index_by_content(self) -> None:
        data = _load("shapemapper_profile.txt")
        assert data.resolved.index == 0  # "Nucleotide" (integer content)
        assert data.resolved.seq == 1  # "Sequence" (letter content)

    def test_std_err_resolved_as_error_column(self) -> None:
        data = _load("shapemapper_profile.txt")
        assert data.resolved.error == 9

    def test_missing_tokens_in_a_named_column(self) -> None:
        data = _load("shapemapper_profile.txt")
        assert data.values[3] is None  # blank field
        assert data.values[7] is None  # "nan"

    def test_dreem_style_header_picks_mut_rate(self) -> None:
        data = _load("dreem.csv")
        assert data.resolved.value == 2  # mut_rate column
        assert data.resolved.index == 0
        assert data.resolved.seq == 1
        assert data.values[1] == 0.01


class TestHeaderlessShapeInference:
    def test_two_column_file_is_index_value(self) -> None:
        data = parse_reactivity("1\t0.1\n2\t0.2\n3\t0.3\n")
        assert data.resolved.index == 0
        assert data.resolved.value == 1

    def test_two_column_non_counter_first_column_refuses(self) -> None:
        with pytest.raises(ReactivityParseError, match="cannot tell which column"):
            _load("ambiguous_2col.txt")

    def test_two_column_ambiguous_file_loads_with_explicit_columns(self) -> None:
        data = _load("ambiguous_2col.txt", columns=ColumnSpec(index=1, value=0))
        assert data.values[1] == 0.05
        assert data.values[20] == 1.0

    def test_three_plus_columns_split_index_value_error(self) -> None:
        data = _load("headerless_ws.txt")
        assert data.resolved.index == 0
        assert data.resolved.value == 1
        assert data.resolved.error == 2

    def test_map_style_four_columns_index_value_error_seq(self) -> None:
        data = _load("example.map")
        assert data.resolved.index == 0
        assert data.resolved.value == 1
        assert data.resolved.error == 2
        assert data.resolved.seq == 3
        assert data.letters[1] == "A"

    def test_too_many_unnamed_numeric_columns_refuses(self) -> None:
        text = "1\t0.1\t0.2\t0.3\t0.4\n2\t0.1\t0.2\t0.3\t0.4\n3\t0.1\t0.2\t0.3\t0.4\n"
        with pytest.raises(ReactivityParseError, match="unnamed numeric columns"):
            parse_reactivity(text)

    def test_non_numeric_non_letter_column_refuses(self) -> None:
        # Row 0's third field ("A") must look like plausible DATA on its own
        # (a single RNA letter) so header-detection is not triggered; the
        # column only reveals it is genuinely neither letter-like nor
        # numeric once row 1's "XYZ" breaks `is_letter_column`.
        text = "1\t0.1\tA\n2\t0.2\tXYZ\n3\t0.3\tC\n"
        with pytest.raises(ReactivityParseError, match="neither letter-like nor numeric"):
            parse_reactivity(text)


class TestColumnSpecOverrides:
    def test_named_header_columns_can_be_overridden_by_name(self) -> None:
        data = _load("shapemapper_profile.txt", columns=ColumnSpec(value="Norm_profile"))
        assert data.resolved.value == 12
        assert data.values[1] == 0.08

    def test_unknown_header_name_raises(self) -> None:
        with pytest.raises(ReactivityParseError, match="not found in header"):
            _load("shapemapper_profile.txt", columns=ColumnSpec(value="Nope"))

    def test_column_name_with_no_header_raises(self) -> None:
        with pytest.raises(ReactivityParseError, match="no header row"):
            parse_reactivity("1\t0.1\n2\t0.2\n", columns=ColumnSpec(value="reactivity"))


class TestValueRoleTie:
    def test_tied_value_columns_raise_naming_both(self) -> None:
        text = "idx\tnorm\tdata\n1\t0.1\t0.2\n2\t0.3\t0.4\n"
        with pytest.raises(ReactivityParseError, match="norm.*data|data.*norm"):
            parse_reactivity(text)


class TestDuplicateIndices:
    def test_duplicate_indices_always_raise(self) -> None:
        with pytest.raises(ReactivityParseError, match="duplicate reactivity index"):
            _load("dupes.shape")

    def test_duplicate_message_names_the_index(self) -> None:
        with pytest.raises(ReactivityParseError, match=r"\b10\b"):
            _load("dupes.shape")


class TestZeroVsOneBasedInference:
    def test_min_zero_is_conclusively_zero_based_at_parse_time(self) -> None:
        data = _load("zero_based.csv")
        assert data.resolved.base == 0

    def test_ambiguous_range_defers_base_to_alignment(self) -> None:
        # min > 1: NOT resolved at parse time (no structure length known yet,
        # B1) -- this is the fix for the dangerous old "min==1 -> assume
        # 1-based" heuristic.
        data = parse_reactivity("5\t0.1\n6\t0.2\n7\t0.3\n")
        assert data.resolved.base is None

    def test_forced_base_is_trusted_verbatim(self) -> None:
        data = parse_reactivity("1\t0.1\n2\t0.2\n", columns=ColumnSpec(base=0))
        assert data.resolved.base == 0
