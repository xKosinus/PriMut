"""
Collision-aware label placement for the plasmid maps.

Labels (annotation names) would otherwise overlap when features are close
together. :func:`layout_labels` places them greedily in priority order: each
label keeps its anchor position when free, otherwise it is nudged in rings
above and below the anchor, and it is dropped when no free slot exists inside
the widget bounds.

No Qt is imported here: text widths are estimated from a character advance.
"""

from __future__ import annotations

from dataclasses import dataclass

#: Height of one label row in pixels.
LABEL_HEIGHT = 14.0

#: Horizontal padding added around the text in a label box.
LABEL_PADDING = 4.0

#: Vertical gap between stacked label boxes.
LABEL_GAP = 2.0

#: How many rings of nudges to try before dropping a label.
DEFAULT_MAX_RINGS = 4


@dataclass(frozen=True)
class LabelRequest:
    """A label to place: text, anchor point, and priority (lower wins)."""

    text: str
    anchor_x: float
    anchor_y: float
    priority: int = 1
    kind: str = ""


@dataclass(frozen=True)
class LabelBox:
    """A placed label rectangle in widget coordinates."""

    x: float
    y: float
    w: float
    h: float

    def overlaps(self, other: LabelBox) -> bool:
        """Return ``True`` when the two boxes (with a small gap) intersect."""
        return not (
            self.x + self.w + LABEL_GAP <= other.x
            or other.x + other.w + LABEL_GAP <= self.x
            or self.y + self.h + LABEL_GAP <= other.y
            or other.y + other.h + LABEL_GAP <= self.y
        )


def _candidates(anchor_x: float, anchor_y: float, width: float) -> list[tuple[float, float]]:
    """Return candidate top-left positions around an anchor, nearest first."""
    positions = [(anchor_x, anchor_y - LABEL_HEIGHT / 2)]
    for ring in range(1, DEFAULT_MAX_RINGS + 1):
        dy = ring * (LABEL_HEIGHT + LABEL_GAP)
        positions.append((anchor_x, anchor_y - LABEL_HEIGHT / 2 - dy))
        positions.append((anchor_x, anchor_y - LABEL_HEIGHT / 2 + dy))
        positions.append((anchor_x + ring * 10.0, anchor_y - LABEL_HEIGHT / 2 - dy))
        positions.append((anchor_x - ring * 10.0 - width, anchor_y - LABEL_HEIGHT / 2 + dy))
    return positions


def layout_labels(
    requests: list[LabelRequest],
    bounds: tuple[float, float],
    advance: float,
    max_rings: int = DEFAULT_MAX_RINGS,
) -> dict[int, tuple[float, float]]:
    """
    Return ``{request_index: (x, y)}`` for the labels that fit.

    Labels are placed in ascending ``priority`` (lower first); a label that
    cannot be placed without overlapping an already placed one, or without
    leaving the ``(width, height)`` bounds, is omitted.
    """
    del max_rings  # ring count is fixed by _candidates; kept for API stability
    width, height = bounds
    placed_boxes: list[LabelBox] = []
    placed: dict[int, tuple[float, float]] = {}
    order = sorted(range(len(requests)), key=lambda index: requests[index].priority)
    for index in order:
        request = requests[index]
        label_width = len(request.text) * advance + LABEL_PADDING
        for x, y in _candidates(request.anchor_x, request.anchor_y, label_width):
            if x < 0 or y < 0 or x + label_width > width or y + LABEL_HEIGHT > height:
                continue
            box = LabelBox(x=x, y=y, w=label_width, h=LABEL_HEIGHT)
            if any(box.overlaps(existing) for existing in placed_boxes):
                continue
            placed_boxes.append(box)
            placed[index] = (x, y)
            break
    return placed
