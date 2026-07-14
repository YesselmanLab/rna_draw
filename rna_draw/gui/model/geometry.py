"""Pure index-set geometry helpers: reflect, translate, principal axis.

No Qt, no model import -- headlessly testable plain math over coordinate
lists. `rna_draw.layout.postpass.rotate_range`/`translate_range` already
cover a CONTIGUOUS range; these add the arbitrary index-SET reflection/
translation (a selection is not always contiguous, e.g. a "motif"/"range"
selection) plus the PCA principal-axis angle `orient_layout` rotates onto.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence

#: Below this fraction of the point cloud's total spread, the two PCA
#: eigenvalues are considered indistinguishable (an isotropic/degenerate
#: cloud, e.g. a near-perfect circle) -- `principal_angle` returns `None`
#: rather than a numerically-noisy axis.
_ISOTROPY_TOLERANCE = 1e-9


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


__all__ = ["reflect_indices", "translate_indices", "principal_angle"]
