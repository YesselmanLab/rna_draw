"""Pluggable engines for the hard-structure gate.

`build_engine(name)` returns an object with `layout(structure) -> (x, y)`.
Successive layout levers are added here so each is measured by `hard_gate`
against the same frozen structure set and checker.

`EscalatingClearanceEngine` and `PostPassEngine` live in
`rna_draw.layout.production` (the real pipeline's default engine
composition) and are re-imported here rather than duplicated, so the
benchmark and the production pipeline measure/run the exact same code (see
that module's docstring for the composition and hang-safety rationale).
The parametrized `escalating_clearance:LEVELS` / `postpass:LEVELS` forms
expose those levers for the gate to sweep; every other name is delegated
to the shipped engine resolver so the benchmark measures exactly the
engines the runtime ships.
"""

from __future__ import annotations

from rna_draw.layout.pipeline import default_engine, resolve_engine
from rna_draw.layout.production import (
    EscalatingClearanceEngine,
    PostPassEngine,
)

__all__ = [
    "EscalatingClearanceEngine",
    "PostPassEngine",
    "build_engine",
]


def build_engine(name: str):
    """Build a benchmark engine by name.

    The parametrized `escalating_clearance:LEVELS` and `postpass:LEVELS`
    forms build the production pipeline's internal levers at explicit
    clearance ladders so the gate can sweep them. Every other name is
    delegated to `rna_draw.layout.pipeline.resolve_engine` (with `"auto"`
    mapped to `default_engine()`), so the benchmark measures exactly the
    engines the runtime ships (`production`, `constructive`, `legacy`,
    `native_puzzler`, `native_turtle`, ...).
    """
    if name == "escalating_clearance":
        return EscalatingClearanceEngine()
    if name.startswith("escalating_clearance:"):
        levels = tuple(float(x) for x in name.split(":", 1)[1].split(","))
        return EscalatingClearanceEngine(levels)
    if name == "postpass":
        return PostPassEngine()
    if name.startswith("postpass:"):
        levels = tuple(float(x) for x in name.split(":", 1)[1].split(","))
        return PostPassEngine(base=EscalatingClearanceEngine(levels))
    engine = resolve_engine(name)
    return engine if engine is not None else default_engine()
