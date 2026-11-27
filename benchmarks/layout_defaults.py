"""WP1 layout-defaults study: which exterior shape should Auto pick, per size and shape?

Measures, on a size-stratified bpRNA sample plus the hard and worst sets, how
the three exterior shapes behave: `rna_draw.layout.layout_guaranteed` with
`exterior="line"`, `"arc"` and `"circle"` (an explicit curl reports
`flagged` when it finds no clean radius) at the entry's default budgets.

The committed `layout_defaults_result.json` (frozen) was measured in WP1 by
the Python pipeline this entry replaced: the curls were applied to the Line
pipeline's final coordinates with CPU-second budgets. The C++ entry curls
the escalation output (pre-post-pass) under wall-clock budgets, so a rerun
is comparable, not identical. The per-structure kill counts CPU seconds.

`--report` reads the committed JSON, prints the per-bucket and per-domain-count
tables, the arc/circle timing table, and grid-searches the Auto rule
(`AutoRule.choose`); the chosen constants are `AUTO_D_MIN`, `AUTO_A_LINE`,
`AUTO_A_CIRCLE` below. Plan: `.claude/plans/phase2-engine-port-plan.md` WP1.

Usage (repo root, py3 env):
    python -m benchmarks.layout_defaults run [--per-bucket 50] [--workers 10]
        [--limit N] [--out PATH]
    python -m benchmarks.layout_defaults --report
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import random
import resource
import statistics
import time
from collections import Counter, defaultdict
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

# The layout imports live inside the measurement functions so `--report` (which
# only reads JSON) starts in well under a second; see test_layout_defaults.py.

RESULT_JSON = Path(__file__).parent / "layout_defaults_result.json"

# Corpus buckets (nt, half-open). The hard set reaches 4,000 nt, so its tail gets
# its own bucket; the corpus sample is drawn only from the first five.
CORPUS_BUCKETS: tuple[tuple[str, int, int], ...] = (
    ("<120", 0, 120),
    ("120-300", 120, 300),
    ("300-600", 300, 600),
    ("600-1200", 600, 1200),
    ("1200-3000", 1200, 3000),
)
ALL_BUCKETS = (*CORPUS_BUCKETS, (">=3000", 3000, 10**9))
SAMPLE_SEED = 7
DEFAULT_PER_BUCKET = 50  # plan: 80; cut to 50 because the run exceeded 30 min (see WP1 results)
CPU_LIMIT_S = 60  # per-structure kill, in CPU seconds (RLIMIT_CPU): load-independent
WALL_BACKSTOP_S = 3600  # wall-clock kill for a child starved of CPU by other machine load

PRIMARY_SPACE = 20.0  # engine-unit backbone step (DrawParameters().PRIMARY_SPACE)
TARGET_NODE_R = 10.0  # OverlapParams().node_r; bbox padding, so aspect is of disks, not centres

GOOD_ASPECT = 2.0  # the objective: a drawing no more than twice as long as it is wide
VIEWPORTS = (("square", 1.0), ("16:10", 1.6))  # window width/height, long side horizontal
SLOW_P95_S = 3.0  # a bucket whose arc/circle p95 exceeds this needs a WP5 time budget
DOMAIN_CLASSES: tuple[tuple[str, int, int], ...] = (
    ("1", 0, 1),
    ("2", 2, 2),
    ("3-5", 3, 5),
    ("6-10", 6, 10),
    (">10", 11, 10**9),
)
GRID_D_MIN = (1, 2, 3)
GRID_A_LINE = (1.5, 2.0, 2.5, 3.0)
GRID_A_CIRCLE = (3.0, 4.0, 5.0, 6.0)
SHAPES = ("line", "arc", "circle")


@dataclass(frozen=True)
class AutoRule:
    """The Auto exterior rule: keep Line unless a curl is both needed and clean.

    Args:
        d_min: Structures with at most this many top-level domains stay Line.
        a_line: Line layouts at or below this aspect stay Line.
        a_circle: Line layouts at or above this aspect try Circle before Arc.
    """

    d_min: int
    a_line: float
    a_circle: float

    def choose(
        self, n_domains: int, line_aspect: float, arc_clean: bool, circle_clean: bool
    ) -> str:
        """Pick `"line"`, `"arc"` or `"circle"` for one structure.

        Args:
            n_domains: Top-level domains (exterior-loop helices).
            line_aspect: Bounding-box aspect (long/short side) of the Line layout.
            arc_clean: The Arc curl found a clean radius after the post-pass.
            circle_clean: The Circle curl found a clean radius after the post-pass.

        Returns:
            The exterior shape; Line whenever the chosen curl is not clean, so
            Auto never loses cleanliness relative to Line.
        """
        if n_domains <= self.d_min or line_aspect <= self.a_line:
            return "line"
        if line_aspect >= self.a_circle and circle_clean:
            return "circle"
        if arc_clean:
            return "arc"
        return "line"


# Chosen by `grid_search` on layout_defaults_result.json (see the plan's "WP1 results").
AUTO_D_MIN = 1
AUTO_A_LINE = 2.0
AUTO_A_CIRCLE = 3.0
AUTO_RULE = AutoRule(AUTO_D_MIN, AUTO_A_LINE, AUTO_A_CIRCLE)


def choose_exterior(n_domains: int, line_aspect: float, arc_clean: bool, circle_clean: bool) -> str:
    """The shipped Auto rule (`AUTO_RULE.choose`); see `AutoRule.choose`."""
    return AUTO_RULE.choose(n_domains, line_aspect, arc_clean, circle_clean)


# --------------------------------------------------------------------------- sampling


def _bucket_of(length: int, buckets: Sequence[tuple[str, int, int]]) -> str | None:
    """Name of the half-open `[lo, hi)` bucket containing `length`, or None."""
    for name, lo, hi in buckets:
        if lo <= length < hi:
            return name
    return None


def _is_measurable(structure: str) -> bool:
    """Pseudoknot-free and no empty `()` loop: the structures Line can lay out."""
    from rna_draw.layout.base import has_empty_loop, is_pseudoknot_free

    return is_pseudoknot_free(structure) and not has_empty_loop(structure)


def _corpus_pools() -> dict[str, list[tuple[str, str]]]:
    """Every measurable, deduplicated corpus structure, by bucket, in file-name order."""
    from benchmarks.hard_gate import CORPUS, parse_dbn

    pools: dict[str, list[tuple[str, str]]] = {name: [] for name, _lo, _hi in CORPUS_BUCKETS}
    seen: set[str] = set()
    for path in sorted(CORPUS.glob("*.dbn"), key=lambda p: p.name):
        parsed = parse_dbn(path)
        if parsed is None:
            continue
        structure = parsed[1]
        bucket = _bucket_of(len(structure), CORPUS_BUCKETS)
        if bucket is None or structure in seen or not _is_measurable(structure):
            continue
        seen.add(structure)
        pools[bucket].append((path.name, structure))
    return pools


def _add_source(item: dict, source: str) -> None:
    """Record that `item` is also in `source` (the hard set repeats some structures)."""
    if source not in item["source"].split("+"):
        item["source"] += f"+{source}"


def sample_structures(per_bucket: int) -> list[dict]:
    """The study set: a seeded corpus sample plus all of the hard and worst sets.

    Deduplicated by structure string; a structure in several sets keeps the
    first name and records every set in `source` (e.g. `"hard+worst"`).

    Args:
        per_bucket: Corpus structures drawn per length bucket.

    Returns:
        Items `{name, structure, bucket, source}`.
    """
    from benchmarks.hard_gate import HARD_SET_JSON, WORST_SET_JSON

    rng = random.Random(SAMPLE_SEED)
    by_structure: dict[str, dict] = {}
    for bucket, pool in _corpus_pools().items():
        for name, structure in rng.sample(pool, min(per_bucket, len(pool))):
            by_structure[structure] = {"name": name, "structure": structure, "source": "corpus"}
    for source, path in (("hard", HARD_SET_JSON), ("worst", WORST_SET_JSON)):
        for entry in json.loads(path.read_text()):
            structure = entry["structure"]
            if not _is_measurable(structure):
                continue
            if structure in by_structure:
                _add_source(by_structure[structure], source)
                continue
            by_structure[structure] = {
                "name": entry["name"],
                "structure": structure,
                "source": source,
            }
    items = list(by_structure.values())
    for item in items:
        item["bucket"] = _bucket_of(len(item["structure"]), ALL_BUCKETS)
    return items


# ------------------------------------------------------------------------ measurement


def _bbox_stats(x: Sequence[float], y: Sequence[float]) -> dict:
    """Aspect (long/short side) and area per nucleotide of the drawn disks' bounding box."""
    width = max(x) - min(x) + 2 * TARGET_NODE_R
    height = max(y) - min(y) + 2 * TARGET_NODE_R
    return {
        "aspect": round(max(width, height) / min(width, height), 4),
        "area_per_nt": round(width * height / len(x), 2),
    }


def _loop_depth(pair_map: Sequence[int], stack: Sequence[tuple[int, int]]) -> int:
    """Loops enclosing a nucleotide: its enclosing pairs minus stacked continuations."""
    return sum(1 for i, j in stack if pair_map[i + 1] != j - 1)


def _structure_stats(pair_map: list[int]) -> dict:
    """Shape descriptors that a rule could key on (all cheap, all pre-layout)."""
    from rna_draw.gui.model.structure_tree import build_structure_tree

    tree = build_structure_tree(pair_map)
    unpaired = [k for k in range(len(pair_map)) if pair_map[k] < 0]
    depths = [_loop_depth(pair_map, tree.enclosing_pairs[k]) for k in unpaired]
    multiloops = [loop for loop in tree.loops if loop.closing_pair and len(loop.children) >= 2]
    return {
        "n_domains": len(tree.exterior.children),
        "n_exterior_unpaired": sum(1 for k in unpaired if not tree.enclosing_pairs[k]),
        "max_depth": max(depths, default=0),
        "n_multiloops": len(multiloops),
    }


def _measure_shape(structure: str, exterior: str) -> dict:
    """One exterior shape's row: tier, cleanliness, radius, bbox and CPU time.

    Args:
        structure: Pseudoknot-free dot-bracket without empty loops.
        exterior: `line`, `arc` or `circle`.

    Returns:
        The row; `floor_overlaps` is the witness count of a flagged result.
    """
    from rna_draw.layout import layout_guaranteed

    start = time.process_time()
    result = layout_guaranteed(structure, exterior=exterior)
    seconds = time.process_time() - start
    return {
        "engine": result.engine_name,
        "flagged": result.flagged,
        "clean": not result.flagged,
        "node_r": result.node_r,
        "floor_overlaps": result.report.num_overlaps if result.flagged else 0,
        **_bbox_stats(result.x, result.y),
        "seconds": round(seconds, 3),
    }


def _arc_plot_aspect(pair_map: Sequence[int]) -> float | None:
    """Plan formula n*20 / max chord, chord = 20 * (j - i); None with no pairs."""
    spans = [j - i for i, j in enumerate(pair_map) if j > i]
    if not spans:
        return None
    return round(len(pair_map) * PRIMARY_SPACE / (PRIMARY_SPACE * max(spans)), 4)


def measure_structure(structure: str) -> dict:
    """Every per-structure measurement of the study (no coordinates kept).

    Args:
        structure: Pseudoknot-free dot-bracket without empty loops.

    Returns:
        Row with the shape descriptors, the `line`, `arc` and `circle` sub-rows,
        and the diagram aspects.
    """
    from rna_draw.render_rna import get_pairmap_from_secstruct

    pair_map = get_pairmap_from_secstruct(structure)
    return {
        "n": len(structure),
        **_structure_stats(pair_map),
        **{shape: _measure_shape(structure, shape) for shape in SHAPES},
        "circle_plot_aspect": 1.0,
        "arc_plot_aspect": _arc_plot_aspect(pair_map),
    }


def _measure_in_proc(structure: str, q) -> None:
    """Child body for `run_killable`: one row, or an error row.

    SIGXCPU at `CPU_LIMIT_S` kills the child; the parent records it as `killed`.
    """
    resource.setrlimit(resource.RLIMIT_CPU, (CPU_LIMIT_S, CPU_LIMIT_S + 5))
    try:
        q.put({"status": "ok", **measure_structure(structure)})
    except Exception as exc:  # noqa: BLE001 -- recorded in the row, never silent
        q.put({"status": "error", "error": repr(exc)[:200]})


def run(per_bucket: int, workers: int, limit: int | None = None, out: Path = RESULT_JSON) -> None:
    """Measure the study set and write `out` (one row per line).

    Rows are appended to a checkpoint next to `out` as they finish and a
    rerun skips them, so an interrupted run resumes instead of starting over.

    Args:
        per_bucket: Corpus structures per length bucket.
        workers: Concurrent processes (one per structure, killed after `CPU_LIMIT_S`).
        limit: Measure only the `limit` shortest structures (a smoke run).
        out: Result path; pass a scratch path so a smoke run never overwrites
            the frozen `RESULT_JSON`.
    """
    from benchmarks.hard_gate import run_killable

    started = time.monotonic()
    checkpoint_path = out.with_suffix(".partial.jsonl")
    rows = _load_checkpoint(checkpoint_path)
    items = [item for item in sample_structures(per_bucket) if item["name"] not in rows]
    items.sort(key=lambda item: len(item["structure"]))  # shortest first: most rows soonest
    items = items[:limit]
    print(f"{len(rows)} rows resumed, {len(items)} to measure", flush=True)
    args = [(item["structure"],) for item in items]
    with checkpoint_path.open("a") as checkpoint:
        for done, (idx, result, timed_out) in enumerate(
            run_killable(_measure_in_proc, args, workers, WALL_BACKSTOP_S), start=1
        ):
            row = _row_for(items[idx], result, timed_out)
            rows[row["name"]] = row
            checkpoint.write(json.dumps(row, separators=(",", ":")) + "\n")
            checkpoint.flush()
            if done % 50 == 0:
                print(f"  {done}/{len(items)}  {time.monotonic() - started:.0f} s", flush=True)
    cpu_s = sum(r[s]["seconds"] for r in rows.values() if r["status"] == "ok" for s in SHAPES)
    meta = {
        "per_bucket": per_bucket,
        "workers": workers,
        "cpu_s": round(cpu_s, 1),
        "load_avg_1min_at_end": round(os.getloadavg()[0], 1),
    }
    _write_result(sorted(rows.values(), key=lambda r: (r["n"], r["name"])), meta, out)
    checkpoint_path.unlink()
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB)")


def _load_checkpoint(path: Path) -> dict[str, dict]:
    """Rows already measured by an interrupted run, keyed by name."""
    if not path.exists():
        return {}
    rows = [json.loads(line) for line in path.read_text().splitlines() if line]
    return {row["name"]: row for row in rows}


def _row_for(item: dict, result: dict | None, timed_out: bool) -> dict:
    """The JSON row for one finished child; `killed` = CPU limit hit or crash."""
    outcome = result or {
        "status": "wall_timeout" if timed_out else "killed",
        "n": len(item["structure"]),
    }
    return {"name": item["name"], "source": item["source"], "bucket": item["bucket"], **outcome}


def _write_result(rows: list[dict], meta: dict, out: Path) -> None:
    """Compact JSON: a meta header and one row per line, so diffs stay readable."""
    body = ",\n".join(json.dumps(row, separators=(",", ":")) for row in rows)
    out.write_text(f'{{"meta":{json.dumps(meta)},\n"rows":[\n{body}\n]}}\n')


# ----------------------------------------------------------------------------- report


def _pct(count: int, total: int) -> str:
    return f"{100 * count / total:.0f}%" if total else "-"


def _median(values: list[float]) -> str:
    return f"{statistics.median(values):.2f}" if values else "-"


def _p95(values: list[float]) -> float:
    ordered = sorted(values)
    return ordered[min(len(ordered) - 1, int(0.95 * len(ordered)))] if ordered else 0.0


def _is_good(row: dict, shape: str) -> bool:
    """The shape is clean AND at most `GOOD_ASPECT`: the study's success criterion."""
    return row[shape]["clean"] and row[shape]["aspect"] <= GOOD_ASPECT


def _auto_shape(row: dict, rule: AutoRule) -> str:
    return rule.choose(
        row["n_domains"], row["line"]["aspect"], row["arc"]["clean"], row["circle"]["clean"]
    )


def _domain_class(n_domains: int) -> str:
    return next(name for name, lo, hi in DOMAIN_CLASSES if lo <= n_domains <= hi)


def _group_table(groups: dict[str, list[dict]], order: Sequence[str], label: str) -> None:
    """Clean rate, median aspect and good-rate per shape, plus Auto, for each group."""
    header = "| n | clean L/A/C | median aspect L/A/C | good L/A/C | Auto good | Auto picks L/A/C |"
    print(f"| {label} {header}")
    print("|---|---|---|---|---|---|---|")
    for name in order:
        rows = groups.get(name, [])
        if not rows:
            continue
        clean = "/".join(_pct(sum(r[s]["clean"] for r in rows), len(rows)) for s in SHAPES)
        aspect = "/".join(_median([r[s]["aspect"] for r in rows]) for s in SHAPES)
        good = "/".join(_pct(sum(_is_good(r, s) for r in rows), len(rows)) for s in SHAPES)
        picks = Counter(_auto_shape(r, AUTO_RULE) for r in rows)
        auto_good = sum(_is_good(r, _auto_shape(r, AUTO_RULE)) for r in rows)
        pick_text = "/".join(str(picks[s]) for s in SHAPES)
        cells = [str(len(rows)), clean, aspect, good, _pct(auto_good, len(rows)), pick_text]
        print(f"| {name} | {' | '.join(cells)} |")
    print()


def _time_table(by_bucket: dict[str, list[dict]]) -> None:
    """Median/p95 seconds per shape per bucket; flags buckets needing a WP5 budget."""
    print("| bucket | line med/p95 s | arc med/p95 s | circle med/p95 s | flag |")
    print("|---|---|---|---|---|")
    for name, _lo, _hi in ALL_BUCKETS:
        rows = by_bucket.get(name, [])
        if not rows:
            continue
        cells = []
        slow = False
        for shape in SHAPES:
            seconds = [r[shape]["seconds"] for r in rows]
            cells.append(f"{statistics.median(seconds):.2f}/{_p95(seconds):.2f}")
            slow |= shape != "line" and _p95(seconds) > SLOW_P95_S
        print(f"| {name} | {' | '.join(cells)} | {'p95 > 3 s' if slow else ''} |")
    print()


def _fit_scale(shape_row: dict, viewport_ratio: float) -> float:
    """Relative drawing scale when fitted to a window (long side horizontal).

    The bbox is recovered from `aspect` and `area_per_nt` (per-nt units cancel in
    a ratio of two shapes of the same structure).
    """
    long_side = math.sqrt(shape_row["area_per_nt"] * shape_row["aspect"])
    short_side = long_side / shape_row["aspect"]
    return min(viewport_ratio / long_side, 1.0 / short_side)


def _fit_table(by_bucket: dict[str, list[dict]]) -> None:
    """For structures Auto curls: fit-to-window scale of the curl relative to Line.

    Above 1 the curl draws nucleotides bigger than Line in that window; a lower
    aspect alone does not guarantee it, because the curl adds area inside the arc.
    """
    names = " | ".join(f"Auto/Line scale {name} (share > 1)" for name, _ratio in VIEWPORTS)
    print(f"| bucket | curled | {names} |")
    print("|---|---|" + "---|" * len(VIEWPORTS))
    for name, _lo, _hi in ALL_BUCKETS:
        curled = [(r, _auto_shape(r, AUTO_RULE)) for r in by_bucket.get(name, [])]
        curled = [(r, shape) for r, shape in curled if shape != "line"]
        if not curled:
            continue
        cells = []
        for _view, ratio in VIEWPORTS:
            gains = [
                _fit_scale(r[shape], ratio) / _fit_scale(r["line"], ratio) for r, shape in curled
            ]
            cells.append(
                f"{statistics.median(gains):.2f} ({_pct(sum(g > 1 for g in gains), len(gains))})"
            )
        print(f"| {name} | {len(curled)} | {' | '.join(cells)} |")
    print()


def grid_search(rows: list[dict]) -> list[tuple[float, float, AutoRule]]:
    """Every grid rule scored as (good share, final clean rate), best first.

    Objective: maximise the share with final aspect <= `GOOD_ASPECT`, subject to
    the final clean rate >= Line's. Ties go to the rule closest to Line
    (larger `d_min`, `a_line`, `a_circle`), the conservative choice.

    Args:
        rows: Successfully measured rows.

    Returns:
        `(good_share, clean_rate, rule)` for rules meeting the constraint, sorted.
    """
    line_clean = sum(r["line"]["clean"] for r in rows) / len(rows)
    scored = []
    for d_min, a_line, a_circle in itertools.product(GRID_D_MIN, GRID_A_LINE, GRID_A_CIRCLE):
        rule = AutoRule(d_min, a_line, a_circle)
        shapes = [_auto_shape(r, rule) for r in rows]
        good = sum(r[s]["aspect"] <= GOOD_ASPECT for r, s in zip(rows, shapes)) / len(rows)
        clean = sum(r[s]["clean"] for r, s in zip(rows, shapes)) / len(rows)
        if clean >= line_clean:
            scored.append((good, clean, rule))
    scored.sort(key=lambda t: (-t[0], -t[2].d_min, -t[2].a_line, -t[2].a_circle))
    return scored


def report(path: Path = RESULT_JSON) -> None:
    """Print the WP1 tables (markdown) and the grid-search result from `path`."""
    data = json.loads(path.read_text())
    rows = [r for r in data["rows"] if r.get("status") == "ok"]
    failed = Counter((r["bucket"], r["status"]) for r in data["rows"] if r.get("status") != "ok")
    print(f"meta {data['meta']}; measured {len(rows)}, not measured {dict(failed) or 0}\n")

    by_bucket: dict[str, list[dict]] = defaultdict(list)
    by_domains: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        by_bucket[row["bucket"]].append(row)
        by_domains[_domain_class(row["n_domains"])].append(row)
    _group_table(by_bucket, [b[0] for b in ALL_BUCKETS], "bucket")
    _group_table(by_domains, [c[0] for c in DOMAIN_CLASSES], "domains")
    _time_table(by_bucket)
    _fit_table(by_bucket)

    line_good = sum(r["line"]["aspect"] <= GOOD_ASPECT for r in rows) / len(rows)
    line_clean = sum(r["line"]["clean"] for r in rows) / len(rows)
    print(
        f"Line alone: aspect <= {GOOD_ASPECT} {100 * line_good:.1f}%, clean {100 * line_clean:.1f}%"
    )
    print("| rank | D_MIN | A_LINE | A_CIRCLE | aspect <= 2 | clean |")
    print("|---|---|---|---|---|---|")
    for rank, (good, clean, rule) in enumerate(grid_search(rows)[:5], start=1):
        thresholds = f"{rule.d_min} | {rule.a_line} | {rule.a_circle}"
        print(f"| {rank} | {thresholds} | {100 * good:.1f}% | {100 * clean:.1f}% |")
    shipped = f"AUTO_D_MIN={AUTO_D_MIN} AUTO_A_LINE={AUTO_A_LINE} AUTO_A_CIRCLE={AUTO_A_CIRCLE}"
    print(f"\nshipped: {shipped}")


def main() -> None:
    """CLI: `run` measures and writes the JSON; `--report` analyses it."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("cmd", nargs="?", choices=["run"])
    parser.add_argument("--report", action="store_true")
    parser.add_argument("--per-bucket", type=int, default=DEFAULT_PER_BUCKET)
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--out", type=Path, default=RESULT_JSON)
    args = parser.parse_args()
    if args.cmd == "run":
        run(args.per_bucket, args.workers, args.limit, args.out)
    if args.report or args.cmd is None:
        report()


if __name__ == "__main__":
    main()
