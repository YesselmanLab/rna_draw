"""Gate engines for the hard-structure gate (`benchmarks/hard_gate.py`).

`build_engine(name)` returns an object with `layout(structure) -> (x, y)`.
`native_pipeline[:EXTERIOR]` is the shipped `rna_draw.layout.
layout_guaranteed` restricted to its production tier, with the exterior
shape picked by the suffix (`line` when omitted; `auto`, `arc`, `circle`).
"""

from __future__ import annotations

from rna_draw.layout import layout_guaranteed

__all__ = ["NativePipelineEngine", "build_engine"]


class NativePipelineEngine:
    """`layout_guaranteed`'s production tier, scored by the gate.

    Returns only production-tier coordinates and raises otherwise: the
    entry falls back to tiers whose layouts are often clean (the circle,
    the constructive tier), which would score as clean although the
    production tier was not. So the gate's clean count is exactly the
    production-clean count (other tiers show up as errors).
    """

    def __init__(self, exterior: str = "line") -> None:
        """Pick the exterior shape the entry draws.

        Args:
            exterior: `layout_guaranteed`'s `exterior` (`line`, `auto`, `arc`, `circle`).
        """
        self.exterior = exterior
        self.name = f"native_pipeline:{exterior}"

    def layout(self, structure: str) -> tuple[list[float], list[float]]:
        """Lay out `structure` with the entry at its default budgets.

        Args:
            structure: Dot-bracket secondary structure.

        Returns:
            `(x, y)` of the production tier.

        Raises:
            RuntimeError: If the entry answered with any other tier.
        """
        result = layout_guaranteed(structure, exterior=self.exterior)
        if result.engine_name != "production":
            raise RuntimeError(f"native pipeline fell back to {result.engine_name}")
        return result.x, result.y


def build_engine(name: str) -> NativePipelineEngine:
    """Build a gate engine by name.

    Args:
        name: `native_pipeline` or `native_pipeline:EXTERIOR`.

    Returns:
        The engine.

    Raises:
        ValueError: If `name` is not a known engine.
    """
    if name == "native_pipeline":
        return NativePipelineEngine()
    if name.startswith("native_pipeline:"):
        return NativePipelineEngine(name.split(":", 1)[1])
    raise ValueError(f"unknown gate engine: {name!r} (use native_pipeline[:EXTERIOR])")
