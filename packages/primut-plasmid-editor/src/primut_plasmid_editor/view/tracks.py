"""
Pure hit-testing for the plasmid editor tracks.

No Qt is imported here: the functions take plain pixel coordinates and the
geometry objects from ``render.layout``, so the Qt views can reuse them and the
headless tests can exercise the same logic.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from primut_plasmid_editor.model.annotations import Annotation
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.render.layout import CircularGeometry, LinearGeometry

#: Default half-width of the radial hit band around the outer radius, in pixels.
CIRCULAR_HIT_BAND = 8.0


@dataclass(frozen=True)
class TrackVisibility:
    """Which annotation kinds a view currently shows."""

    features: bool = True
    primers: bool = True
    cds: bool = True
    cutsites: bool = False
    orfs: bool = False
    translations: bool = False
    notes: bool = False


#: Default track visibility for hit-testing: features, primers and CDS visible.
DEFAULT_VISIBILITY = TrackVisibility()


def _is_visible(annotation: Annotation, visibility: TrackVisibility) -> bool:
    """Return True if ``annotation``'s kind is shown by ``visibility``."""
    match annotation.kind:
        case "feature":
            return visibility.features
        case "primer":
            return visibility.primers
        case "cds":
            return visibility.cds
        case "orf":
            return visibility.orfs
        case _:
            return False


def _segment_contains_circular(position: float, start: float, end: float) -> bool:
    """Return True if ``position`` (in ``[0, 360)``) falls in the wrapping half-open range."""
    if start <= end:
        return start <= position < end
    return position >= start or position < end


def hit_test_linear(
    document: PlasmidDocument,
    x: float,
    geometry: LinearGeometry,
    visibility: TrackVisibility = DEFAULT_VISIBILITY,
) -> Annotation | None:
    """
    Return the first visible annotation covering pixel ``x``, or ``None``.

    Positions are compared half-open: a point exactly at the end of the last
    covered position is not inside.
    """
    if not document.sequence:
        return None
    position = geometry.position_for(x)
    for annotation in document.annotations:
        if not _is_visible(annotation, visibility):
            continue
        for segment in annotation.segments:
            if segment.start <= position < segment.end:
                return annotation
    return None


def hit_test_circular(
    document: PlasmidDocument,
    x: float,
    y: float,
    geometry: CircularGeometry,
    visibility: TrackVisibility = DEFAULT_VISIBILITY,
    hit_band: float = CIRCULAR_HIT_BAND,
) -> Annotation | None:
    """
    Return the first visible annotation under pixel ``(x, y)`` in the circular view, or ``None``.

    The point must lie within ``hit_band`` pixels of the outer radius; the
    centre of the circle never matches. The angle is converted to a normalized
    sequence position and compared against each segment, wrapping-aware.
    """
    if not document.sequence:
        return None
    dx = x - geometry.center_x
    dy = y - geometry.center_y
    distance = math.hypot(dx, dy)
    if not geometry.radius - hit_band <= distance <= geometry.radius + hit_band:
        return None
    # 0 at 12 o'clock, clockwise, in degrees; normalize into [0, 360).
    angle = math.degrees(math.atan2(dx, -dy)) % 360.0
    position = angle * len(document.sequence) / 360.0
    for annotation in document.annotations:
        if not _is_visible(annotation, visibility):
            continue
        for segment in annotation.segments:
            if _segment_contains_circular(position, segment.start, segment.end):
                return annotation
    return None
