"""Pseudoknot layout gate (M3): the corpus-scale honesty check for the
shipped `rna_draw.layout.layout_guaranteed` on pseudoknotted RNA.

Runs `benchmarks/hard_gate.py`'s process-per-structure hard-kill harness
(`run_killable`) over the PSEUDOKNOTTED corpus subset (the complement of
`hard_gate.py`'s own `not is_pseudoknot_free` skip) and reports M3-specific
metrics: clean %, **0 silent overlaps** (the pass/fail gate), the % of
crossing stems' pairs placed as in-plane PK-B connectors vs routed PK-A
lines vs left unplaced, mean PK-A polyline length, mean crossing-endpoint
distance, and readability (`benchmarks.quality_metrics.compute_readability`).

Each structure runs `layout_guaranteed(exterior="line")`, whose tier 3 is
the C++ `layout_pseudoknot`; a structure that tier refuses lands on the
circle fallback and is counted as `fallback`. `--unbounded` lifts every
wall-clock budget (the deterministic comparison).

Usage (repo root, py3 env):
    python -m benchmarks.pseudoknot_gate select [--limit 400] [--max-length 600]
    python -m benchmarks.pseudoknot_gate run [--workers 10] [--timeout 30]
        [--unbounded] [--out PATH]
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from dataclasses import asdict, dataclass
from math import hypot
from pathlib import Path

from benchmarks.hard_gate import CORPUS, parse_dbn, run_killable
from rna_draw.layout import UNBOUNDED, layout_guaranteed
from rna_draw.layout.base import is_pseudoknot_free

PSEUDOKNOT_SET_JSON = Path(__file__).parent / "pseudoknot_set.json"
DEFAULT_LIMIT = 400
DEFAULT_MAX_LENGTH = 600
PER_STRUCT_TIMEOUT_S = 30
RESULT_JSON = Path(__file__).parent / "pseudoknot_gate_result.json"
CLOSER_TO_OPENER = {")": "(", "]": "[", "}": "{", ">": "<"}


def select_pseudoknot_set(limit: int, max_length: int) -> None:
    """Scan the corpus once and freeze a deterministic pseudoknot set.

    Args:
        limit: Stop once this many structures are selected.
        max_length: Skip structures longer than this (keeps a default gate
            run fast).
    """
    files = sorted(CORPUS.glob("*.dbn"), key=lambda p: p.name)
    selected: list[dict] = []
    for path in files:
        parsed = parse_dbn(path)
        if parsed is None:
            continue
        _seq, struct = parsed
        if is_pseudoknot_free(struct):
            continue
        if set(struct) - set(".()[]{}<>"):
            continue  # M3 scope is the four bracket types; skip bpRNA's rarer page letters
        if len(struct) > max_length:
            continue
        selected.append({"name": path.name, "structure": struct})
        if len(selected) >= limit:
            break
    PSEUDOKNOT_SET_JSON.write_text(json.dumps(selected, indent=0))
    print(f"Wrote {len(selected)} pseudoknotted structures to {PSEUDOKNOT_SET_JSON}")


@dataclass
class PkResult:
    """One structure's M3 gate measurement."""

    name: str
    length: int
    flagged: bool
    checker_clean: bool
    n_crossing_pairs: int
    n_pk_b: int
    n_pk_a: int
    n_unplaced: int
    mean_pk_a_length: float
    mean_crossing_endpoint_distance: float
    readability_index: float | None
    error: str
    engine_name: str = "pseudoknot"
    seconds: float = 0.0


def _mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def _polyline_length(points: list[tuple[float, float]]) -> float:
    return sum(hypot(x1 - x0, y1 - y0) for (x0, y0), (x1, y1) in zip(points, points[1:]))


def _bracket_pair_count(struct: str) -> int:
    """Count the base pairs `struct` writes, over every bracket type."""
    depth = dict.fromkeys(CLOSER_TO_OPENER.values(), 0)
    pairs = 0
    for char in struct:
        if char in depth:
            depth[char] += 1
        elif char in CLOSER_TO_OPENER and depth[CLOSER_TO_OPENER[char]] > 0:
            depth[CLOSER_TO_OPENER[char]] -= 1
            pairs += 1
    return pairs


def _measure_one(name: str, struct: str, unbounded: bool = False) -> PkResult:
    """Lay `struct` out with the entry and compute the gate metrics.

    The crossing stems' pairs are every written pair minus the retained
    nested ones; `pair_map` holds the retained pairs plus the PK-B
    connectors, so retained = pair_map pairs - PK-B pairs.
    """
    from benchmarks.quality_metrics import compute_readability

    budgets = UNBOUNDED if unbounded else {}
    start = time.perf_counter()
    result = layout_guaranteed(struct, exterior="line", **budgets)
    seconds = time.perf_counter() - start

    n_pk_b = len(result.crossing_pairs)
    n_pair_map_pairs = sum(1 for i, j in enumerate(result.pair_map) if j > i)
    n_crossing_pairs = _bracket_pair_count(struct) - (n_pair_map_pairs - n_pk_b)

    lines = [(line.i, line.j, line.points) for line in result.crossing_lines]
    pk_a_lengths = [_polyline_length(points) for _i, _j, points in lines]
    endpoints = list(result.crossing_pairs) + [(i, j) for i, j, _points in lines]
    endpoint_dists = [
        hypot(result.x[i] - result.x[j], result.y[i] - result.y[j]) for i, j in endpoints
    ]
    readability = compute_readability(result.x, result.y, result.pair_map, result.node_r)

    return PkResult(
        name=name,
        length=len(struct),
        flagged=result.flagged,
        checker_clean=result.report.passed,
        n_crossing_pairs=n_crossing_pairs,
        n_pk_b=n_pk_b,
        n_pk_a=len(lines),
        n_unplaced=n_crossing_pairs - n_pk_b - len(lines),
        mean_pk_a_length=_mean(pk_a_lengths),
        mean_crossing_endpoint_distance=_mean(endpoint_dists),
        readability_index=readability["readability_index"],
        error="",
        engine_name=result.engine_name,
        seconds=seconds,
    )


def _run_one_in_proc(name: str, struct: str, unbounded: bool, q: mp.Queue) -> None:
    """Child-process body: measure one structure, put the result (or an error)."""
    try:
        q.put(asdict(_measure_one(name, struct, unbounded)))
    except Exception as exc:  # never let one bad structure kill the gate
        q.put({"name": name, "length": len(struct), "error": repr(exc)})


def run_gate(
    workers: int, timeout_s: int, unbounded: bool = False, out: Path = RESULT_JSON
) -> None:
    """Measure every structure in `PSEUDOKNOT_SET_JSON` with a hard per-structure kill.

    Args:
        workers: Maximum concurrent child processes.
        timeout_s: Wall-clock seconds before a child is killed (an error row).
        unbounded: Lift every layout wall-clock budget.
        out: Where the per-structure results are written.
    """
    items = json.loads(PSEUDOKNOT_SET_JSON.read_text())
    args_list = [(item["name"], item["structure"], unbounded) for item in items]
    results: list[dict] = []
    for idx, value, timed_out in run_killable(_run_one_in_proc, args_list, workers, timeout_s):
        item = items[idx]
        if value is None:
            value = {
                "name": item["name"],
                "length": len(item["structure"]),
                "error": "timeout" if timed_out else "no result",
            }
        results.append(value)
        if len(results) % 50 == 0:
            print(f"  {len(results)}/{len(items)}")
    _report(results, out)


def _report(results: list[dict], out: Path = RESULT_JSON) -> None:
    errors = [r for r in results if r.get("error")]
    ok = [r for r in results if not r.get("error")]
    fallback = sum(1 for r in ok if r["engine_name"] == "fallback")
    clean_unflagged = sum(1 for r in ok if not r["flagged"])
    silent_overlap = [r for r in ok if not r["flagged"] and not r["checker_clean"]]

    total_pairs = sum(r["n_crossing_pairs"] for r in ok)
    total_pk_b = sum(r["n_pk_b"] for r in ok)
    total_pk_a = sum(r["n_pk_a"] for r in ok)
    total_unplaced = sum(r["n_unplaced"] for r in ok)

    print("\n" + "=" * 60)
    print(f"structures measured: {len(results)}   errors/timeouts: {len(errors)}")
    clean_pct = f"{100 * clean_unflagged / len(ok):.1f}%" if ok else "n/a"
    print(f"clean (flagged=False): {clean_unflagged}/{len(ok)} ({clean_pct})")
    print(f"SILENT OVERLAPS (flagged=False, checker-dirty): {len(silent_overlap)}  <-- MUST be 0")
    print(f"circle fallback (engine_name='fallback'): {fallback}")
    if total_pairs:
        pk_b_pct = 100 * total_pk_b / total_pairs
        pk_a_pct = 100 * total_pk_a / total_pairs
        unplaced_pct = 100 * total_unplaced / total_pairs
        print(f"crossing pairs total: {total_pairs}")
        print(f"  in-plane PK-B connectors: {total_pk_b} ({pk_b_pct:.1f}%)")
        print(f"  routed PK-A lines:        {total_pk_a} ({pk_a_pct:.1f}%)")
        print(f"  unplaced:                 {total_unplaced} ({unplaced_pct:.1f}%)")
    print("=" * 60)

    out.write_text(json.dumps(results, indent=0))
    print(f"per-structure results -> {out}")


def main() -> None:
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("select")
    s.add_argument("--limit", type=int, default=DEFAULT_LIMIT)
    s.add_argument("--max-length", type=int, default=DEFAULT_MAX_LENGTH)
    r = sub.add_parser("run")
    r.add_argument("--workers", type=int, default=10)
    r.add_argument("--timeout", type=int, default=PER_STRUCT_TIMEOUT_S)
    r.add_argument("--unbounded", action="store_true")
    r.add_argument("--out", type=Path, default=RESULT_JSON)
    args = ap.parse_args()
    if args.cmd == "select":
        select_pseudoknot_set(args.limit, args.max_length)
    else:
        run_gate(args.workers, args.timeout, args.unbounded, args.out)


if __name__ == "__main__":
    main()
