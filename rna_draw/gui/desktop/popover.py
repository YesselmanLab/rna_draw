"""`clamp_near`: shared anchoring math for the canvas-floating popovers.

Both `FloatingSelectionPanel` and `LwPickerPopover` are small themed cards that
float OVER the canvas viewport, next to whatever the user just selected. This
is the ONE placement algorithm both use: prefer sitting just ABOVE the anchor
rect, drop BELOW it if there is no room, then clamp both axes so the whole
popover stays inside the viewport -- extracted here so neither popover can
independently drift into an unclamped, off-screen position (the bug this
fixes: the LW picker used to pin itself top-right with no bottom/left clamp).
"""

from __future__ import annotations

from PySide6 import QtCore


def clamp_near(
    size: QtCore.QSize,
    anchor: QtCore.QRect,
    viewport: QtCore.QRect,
    gap: int = 12,
    edge: int = 6,
) -> QtCore.QPoint:
    """Where to place a `size`-sized popover near `anchor`, inside `viewport`.

    Args:
        size: The popover's (already `adjustSize`d) width/height.
        anchor: The selection's bounding box, in viewport pixel coordinates.
        viewport: The canvas viewport's rect (the clamping bounds).
        gap: Pixels kept between the popover and `anchor`.
        edge: Minimum inset kept from the viewport's own edges.

    Returns:
        The top-left `QPoint` to `move()` the popover to -- always fully
        inside `viewport` (given `viewport` is at least as big as `size`).
    """
    w, h = size.width(), size.height()
    x = anchor.center().x() - w // 2
    y = anchor.top() - h - gap
    if y < viewport.top() + edge:
        below = anchor.bottom() + gap
        # Use below only if it fits better; otherwise clamp above anyway.
        if below + h <= viewport.bottom() - edge or below >= y:
            y = below
    x = max(viewport.left() + edge, min(x, viewport.right() - w - edge))
    y = max(viewport.top() + edge, min(y, viewport.bottom() - h - edge))
    return QtCore.QPoint(int(x), int(y))


__all__ = ["clamp_near"]
