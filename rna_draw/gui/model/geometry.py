"""Pure geometry helpers: rotate, reflect, translate, principal axis.

No Qt, no model import -- headlessly testable plain math over coordinate
lists: rigid rotation of a CONTIGUOUS range (`rotate_range`), reflection /
translation of an arbitrary index SET (a selection is not always
contiguous, e.g. a "motif"/"range" selection), the PCA principal-axis
angle `orient_layout` rotates onto, and the nucleotides a checker witness
names (`witness_nucleotides`).
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence

from rna_draw.geometry import PrimitiveId
from rna_draw.overlap import Witness

#: Below this fraction of the point cloud's total spread, the two PCA
#: eigenvalues are considered indistinguishable (an isotropic/degenerate
#: cloud, e.g. a near-perfect circle) -- `principal_angle` returns `None`
#: rather than a numerically-noisy axis.
_ISOTROPY_TOLERANCE = 1e-9


def rotate_range(
    x: Sequence[float],
    y: Sequence[float],
    start: int,
    end: int,
    cx: float,
    cy: float,
    angle_rad: float,
) -> tuple[list[float], list[float]]:
    """Rigidly rotate `x[start:end+1]`/`y[start:end+1]` about `(cx, cy)`.

    Args:
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.
        start: First index of the slice to rotate (inclusive).
        end: Last index of the slice to rotate (inclusive).
        cx: Pivot x-coordinate.
        cy: Pivot y-coordinate.
        angle_rad: Rotation angle in radians (counter-clockwise positive).

    Returns:
        `(nx, ny)`: new coordinate lists, equal to the inputs outside
        `[start, end]` and exactly rotated (all pairwise distances within
        the slice preserved) inside it.
    """
    nx, ny = list(x), list(y)
    cos_a, sin_a = math.cos(angle_rad), math.sin(angle_rad)
    for i in range(start, end + 1):
        dx, dy = x[i] - cx, y[i] - cy
        nx[i] = cx + dx * cos_a - dy * sin_a
        ny[i] = cy + dx * sin_a + dy * cos_a
    return nx, ny


def reflect_indices(
    x: Sequence[float],
    y: Sequence[float],
    indices: Iterable[int],
    ax: float,
    ay: float,
    ux: float,
    uy: float,
) -> tuple[list[float], list[float]]:
    """Mirror only `indices` across the line through `(ax, ay)` direction `(ux, uy)`.

    Args:
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.
        indices: The indices to reflect; every other coordinate is untouched.
        ax: Mirror-line point x.
        ay: Mirror-line point y.
        ux: Mirror-line direction x (need not be unit length).
        uy: Mirror-line direction y (need not be unit length).

    Returns:
        `(nx, ny)`: new coordinate lists, unchanged outside `indices` and
        exactly mirrored (an involution; pairwise distances within the
        reflected set are preserved) inside it. A degenerate (zero-length)
        direction is a no-op copy.
    """
    nx, ny = list(x), list(y)
    norm = math.hypot(ux, uy)
    if norm == 0.0:
        return nx, ny
    ux, uy = ux / norm, uy / norm
    for i in indices:
        dx, dy = x[i] - ax, y[i] - ay
        t = dx * ux + dy * uy
        nx[i] = ax + 2.0 * t * ux - dx
        ny[i] = ay + 2.0 * t * uy - dy
    return nx, ny


def translate_indices(
    x: Sequence[float], y: Sequence[float], indices: Iterable[int], dx: float, dy: float
) -> tuple[list[float], list[float]]:
    """Shift only `indices` by `(dx, dy)`; every other coordinate is untouched.

    Args:
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.
        indices: The indices to translate.
        dx: Shift along x.
        dy: Shift along y.

    Returns:
        `(nx, ny)`: new coordinate lists, shifted by `(dx, dy)` at `indices`
        and bit-identical to the inputs everywhere else.
    """
    nx, ny = list(x), list(y)
    for i in indices:
        nx[i] = x[i] + dx
        ny[i] = y[i] + dy
    return nx, ny


def principal_angle(x: Sequence[float], y: Sequence[float]) -> float | None:
    """PCA major-axis angle of the point cloud `(x, y)`, in `[0, pi)`.

    Args:
        x: Nucleotide x-coordinates.
        y: Nucleotide y-coordinates.

    Returns:
        `0.5 * atan2(2*Sxy, Sxx - Syy)` wrapped into `[0, pi)`, or `None`
        when the cloud is empty or ISOTROPIC (the two covariance
        eigenvalues are within `_ISOTROPY_TOLERANCE` of each other, e.g. a
        near-perfect circle) -- there is no meaningful axis to rotate onto,
        so the caller must treat orientation as a no-op rather than apply a
        numerically-noisy angle.
    """
    n = len(x)
    if n == 0:
        return None
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((xi - mx) ** 2 for xi in x)
    syy = sum((yi - my) ** 2 for yi in y)
    sxy = sum((xi - mx) * (yi - my) for xi, yi in zip(x, y))
    scale = sxx + syy
    if scale <= 0.0:
        return None
    eigen_gap = math.hypot(sxx - syy, 2.0 * sxy)
    if eigen_gap < _ISOTROPY_TOLERANCE * scale:
        return None
    return (0.5 * math.atan2(2.0 * sxy, sxx - syy)) % math.pi


def _end_indices(pid: PrimitiveId, pair_map: Sequence[int]) -> tuple[int, int]:
    """Both nucleotide indices a primitive id identifies, lower index first.

    Args:
        pid: A witness-side primitive id (`kind` in `{"nt", "bb", "pair"}`).
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired.

    Returns:
        `(lower, upper)`; equal for `kind == "nt"` (a single nucleotide).

    Raises:
        ValueError: If `pid.kind` is not one of the three known kinds.
    """
    if pid.kind == "nt":
        return pid.index, pid.index
    if pid.kind == "bb":
        return pid.index, pid.index + 1
    if pid.kind == "pair":
        partner = pair_map[pid.index]
        return (pid.index, partner) if pid.index < partner else (partner, pid.index)
    raise ValueError(f"unknown witness primitive kind: {pid.kind!r}")


def witness_nucleotides(witness: Witness, pair_map: Sequence[int]) -> tuple[int, int]:
    """Representative (lower-index) nucleotide for each side of a witness.

    Args:
        witness: A checker witness.
        pair_map: Entry `i` holds the partner index of nucleotide `i`, or
            `-1` if unpaired.

    Returns:
        `(ka, kb)`, the lower-index nucleotide of `id_a` and of `id_b`.
    """
    ka, _ = _end_indices(witness.id_a, pair_map)
    kb, _ = _end_indices(witness.id_b, pair_map)
    return ka, kb


__all__ = [
    "rotate_range",
    "reflect_indices",
    "translate_indices",
    "principal_angle",
    "witness_nucleotides",
]
