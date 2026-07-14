"""Pure constants and small stateless helpers shared across the model package.

Leaf module: imports nothing from the rest of `rna_draw.gui.model` so every
other submodule can depend on it without creating a cycle.
"""

from __future__ import annotations

import math

# The target render radius; the pipeline scales down from here when gating.
_TARGET_NODE_R = 10.0

# Rotation clamp: a selected helix may swing at most this far (radians) from
# the direction it was LAID OUT / SELECTED at, in either sense. 120 degrees is
# generous enough for real re-arrangement while making it impossible to flip a
# helix around into an unphysical pose (a full 180 degree flip is barred). The
# per-selection bound is the TIGHTER of this and the neighbouring-anchor limit
# (a helix cannot rotate past a sibling helix / the loop's closing pair).
MAX_HELIX_ROTATION = math.radians(120.0)

# Angular breathing room kept between a rotating helix's base and a neighbour
# anchor on the parent loop, so the clamp stops just short of a collision.
_NEIGHBOR_MARGIN = math.radians(8.0)


def _normalize_pi(angle: float) -> float:
    """Wrap an angle to the half-open interval ``(-pi, pi]``."""
    wrapped = math.fmod(angle, 2.0 * math.pi)
    if wrapped <= -math.pi:
        wrapped += 2.0 * math.pi
    elif wrapped > math.pi:
        wrapped -= 2.0 * math.pi
    return wrapped


# The demo structure shown on launch so the window is populated immediately: a
# three-way junction (three hairpins off a central multiloop).
DEMO_SS = "((((...((((....))))...((((....))))...))))"

# A valid A/C/G/U sequence exactly len(DEMO_SS) long, complementary across the
# three stems, so the demo shows real letters (and any res_type/paired scheme
# has something to color) the moment the window opens.
DEMO_SEQ = "GGGGAAAGGGGAAAACCCCAAAGGGGAAAACCCCAAACCCC"
