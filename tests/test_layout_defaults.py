"""Tests for the WP1 Auto exterior rule and the `--report` path of `benchmarks.layout_defaults`."""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

from benchmarks.layout_defaults import RESULT_JSON, AutoRule, choose_exterior

REPO_ROOT = Path(__file__).resolve().parents[1]
MAX_RESULT_BYTES = 2_000_000
REPORT_BUDGET_S = 5.0


def test_trna_like_stays_line() -> None:
    assert (
        choose_exterior(n_domains=1, line_aspect=1.1, arc_clean=True, circle_clean=True) == "line"
    )


def test_wide_seven_domain_with_clean_circle_picks_circle() -> None:
    assert (
        choose_exterior(n_domains=7, line_aspect=4.2, arc_clean=True, circle_clean=True) == "circle"
    )


def test_dirty_circle_with_clean_arc_picks_arc() -> None:
    assert (
        choose_exterior(n_domains=7, line_aspect=4.2, arc_clean=True, circle_clean=False) == "arc"
    )


def test_both_curls_dirty_falls_back_to_line() -> None:
    assert (
        choose_exterior(n_domains=7, line_aspect=4.2, arc_clean=False, circle_clean=False) == "line"
    )


def test_rule_thresholds_are_inclusive_for_line() -> None:
    rule = AutoRule(d_min=2, a_line=2.0, a_circle=4.0)
    assert rule.choose(2, 9.0, True, True) == "line"
    assert rule.choose(3, 2.0, True, True) == "line"
    assert rule.choose(3, 3.9, True, True) == "arc"
    assert rule.choose(3, 4.0, True, True) == "circle"


def test_result_json_within_committed_size() -> None:
    assert RESULT_JSON.stat().st_size <= MAX_RESULT_BYTES


def test_report_runs_on_committed_json_quickly() -> None:
    start = time.monotonic()
    completed = subprocess.run(
        [sys.executable, "-m", "benchmarks.layout_defaults", "--report"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    elapsed = time.monotonic() - start
    assert elapsed < REPORT_BUDGET_S
    assert "AUTO_D_MIN=" in completed.stdout
