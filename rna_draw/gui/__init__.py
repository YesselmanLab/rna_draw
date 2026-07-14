"""Interactive RNA-structure editor frontends for rna_draw.

The desktop Qt editor (`rna_draw.gui.desktop`) is the primary frontend.
Everything authoritative -- layout and the never-silent overlap check --
runs on the real `rna_draw.layout`/`rna_draw.overlap` engines over the
shared `rna_draw.scene.Scene`; the view is a thin renderer of that scene.
"""

from __future__ import annotations

__all__: list[str] = []
