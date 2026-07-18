"""Tests for `rna_draw.layout.arc_compact` (the compact-layout curl geometry).

Pure math over an `EditorModel`'s laid-out coordinates -- no Qt. The
headline claim (VALIDATED on 90 wide bpRNA structures, see the module
docstring) is exercised on a wide synthetic hairpin chain: the curl DROPS
the bounding-box aspect ratio substantially and does not increase the
overlap-checker's witness count on this clean case.
"""

from __future__ import annotations

import math

import pytest

from rna_draw.gui.model import EditorModel
from rna_draw.layout.arc_compact import curl_exterior_onto_arc, top_level_domains
from rna_draw.overlap import OverlapParams, check_overlaps

_WIDE_SS = "((((....))))" * 20
_TINY_SS = "((((....))))"


def _aspect(x: list[float], y: list[float]) -> float:
    width, height = max(x) - min(x), max(y) - min(y)
    return max(width, height) / max(1e-9, min(width, height))


def _witness_count(x: list[float], y: list[float], pair_map: list[int]) -> int:
    return check_overlaps(x, y, pair_map, OverlapParams()).num_overlaps


# -- top_level_domains --------------------------------------------------------


def test_top_level_domains_on_a_three_way_junction():
    # One outer domain spanning the whole structure; its two inner helices
    # are nested inside it, never themselves top-level.
    ss = "((((...((((....))))...((((....))))...))))"
    model = EditorModel.from_ss(ss)
    assert top_level_domains(model._pair_map) == [(0, len(ss) - 1)]


def test_top_level_domains_on_a_hairpin_chain():
    model = EditorModel.from_ss(_WIDE_SS)
    domains = top_level_domains(model._pair_map)
    assert len(domains) == 20
    assert domains[0] == (0, 11)
    assert domains[-1] == (12 * 19, 12 * 19 + 11)


def test_top_level_domains_skips_unpaired_exterior_bases():
    ss = "..((((....))))..((((....)))).."
    model = EditorModel.from_ss(ss)
    assert top_level_domains(model._pair_map) == [(2, 13), (16, 27)]


def test_top_level_domains_empty_for_fully_unpaired():
    model = EditorModel.from_ss("......")
    assert top_level_domains(model._pair_map) == []


# -- curl_exterior_onto_arc ----------------------------------------------------


def test_curl_drops_aspect_ratio_on_a_wide_structure():
    model = EditorModel.from_ss(_WIDE_SS)
    x, y, pair_map = list(model._x), list(model._y), list(model._pair_map)
    aspect_before = _aspect(x, y)
    nx, ny = curl_exterior_onto_arc(x, y, pair_map)
    aspect_after = _aspect(nx, ny)
    assert aspect_before > 5.0  # sanity: this really is a wide strip
    assert aspect_after < aspect_before / 2.0


def test_curl_does_not_increase_overlap_witnesses_on_the_clean_case():
    model = EditorModel.from_ss(_WIDE_SS)
    x, y, pair_map = list(model._x), list(model._y), list(model._pair_map)
    witnesses_before = _witness_count(x, y, pair_map)
    nx, ny = curl_exterior_onto_arc(x, y, pair_map)
    witnesses_after = _witness_count(nx, ny, pair_map)
    assert witnesses_before == 0  # sanity: the straight layout is clean
    assert witnesses_after == 0


def test_curl_preserves_nucleotide_count_and_returns_new_lists():
    model = EditorModel.from_ss(_WIDE_SS)
    x, y, pair_map = list(model._x), list(model._y), list(model._pair_map)
    nx, ny = curl_exterior_onto_arc(x, y, pair_map)
    assert len(nx) == len(x)
    assert len(ny) == len(y)
    assert nx is not x
    assert ny is not y


def test_curl_on_a_tiny_single_domain_structure_is_a_near_noop():
    # A single top-level domain, no exterior slack: the arc math collapses to
    # phi == 0 for its one segment -- a translation, never a rotation (see
    # `curl_exterior_onto_arc`'s docstring) -- so pairwise distances (the
    # SHAPE) are preserved exactly; only the whole domain's position moves.
    model = EditorModel.from_ss(_TINY_SS)
    x, y, pair_map = list(model._x), list(model._y), list(model._pair_map)
    nx, ny = curl_exterior_onto_arc(x, y, pair_map)
    n = len(x)
    for i in range(n):
        for j in range(i + 1, n):
            d0 = math.hypot(x[i] - x[j], y[i] - y[j])
            d1 = math.hypot(nx[i] - nx[j], ny[i] - ny[j])
            assert d1 == pytest.approx(d0, abs=1e-6)


def test_curl_on_empty_input_returns_empty_lists():
    nx, ny = curl_exterior_onto_arc([], [], [])
    assert nx == []
    assert ny == []
