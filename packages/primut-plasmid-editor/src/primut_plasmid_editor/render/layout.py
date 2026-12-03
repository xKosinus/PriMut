"""
Pure geometry for plasmid views.

No Qt is imported here: these classes work in plain pixel coordinates so that
the Qt views and the headless tests can share them. Angles are degrees with 0
at 12 o'clock, increasing clockwise (screen coordinates, y down).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.render.arc_viewport import AngularViewport
from primut_plasmid_editor.render.viewport import Viewport

#: The ring may grow to this multiple of the smaller widget dimension when zoomed.
MAX_RING_RADIUS_FACTOR = 1.5

#: Default pixel band around the ring that counts as a hit.
DEFAULT_HIT_BAND = 8.0


@dataclass(frozen=True)
class CircularGeometry:
    """Maps sequence positions to angles and points on a circle."""

    center_x: float
    center_y: float
    radius: float
    rotation: float = 0.0
    zoom: float = 1.0
    arc_viewport: AngularViewport | None = None

    def angle_for(self, position: float, length: float) -> float | None:
        """
        Return the on-screen angle (degrees, 0 at 12 o'clock, clockwise) of ``position``.

        With an :class:`AngularViewport`, positions outside the visible window
        return ``None``. ``rotation`` is applied afterwards and wrapped into
        ``[0, 360)``.
        """
        if self.arc_viewport is not None:
            angle = self.arc_viewport.angle_for(position, length)
            if angle is None:
                return None
        else:
            if length <= 0:
                return 0.0
            angle = 360.0 * position / length
        return (angle + self.rotation) % 360.0

    def point_for(self, position: float, length: float, radius: float | None = None) -> tuple[float, float] | None:
        """Return the ``(x, y)`` point for ``position`` at ``radius``, or ``None`` if hidden."""
        angle = self.angle_for(position, length)
        if angle is None:
            return None
        if radius is None:
            radius = self.radius
        radians = math.radians(angle)
        return (self.center_x + radius * math.sin(radians), self.center_y - radius * math.cos(radians))

    def point_for_angle(self, angle: float, radius: float | None = None) -> tuple[float, float]:
        """Return the ``(x, y)`` point at a raw screen ``angle`` (no rotation applied)."""
        if radius is None:
            radius = self.radius
        radians = math.radians(angle)
        return (self.center_x + radius * math.sin(radians), self.center_y - radius * math.cos(radians))

    def position_for_point(
        self,
        x: float,
        y: float,
        length: float,
        hit_band: float = DEFAULT_HIT_BAND,
    ) -> float | None:
        """
        Return the sequence position under ``(x, y)`` on the ring, or ``None``.

        The single angle→position path shared by painting and hit-testing, so
        rotation and angular zoom apply identically to both.
        """
        if length <= 0 or self.radius <= 0:
            return None
        dx = x - self.center_x
        dy = y - self.center_y
        distance = math.hypot(dx, dy)
        if not self.radius - hit_band <= distance <= self.radius + hit_band:
            return None
        screen_angle = math.degrees(math.atan2(dx, -dy)) % 360.0
        angle = (screen_angle - self.rotation) % 360.0
        if self.arc_viewport is not None:
            return self.arc_viewport.position_for_angle(angle, length)
        return angle * length / 360.0

    def arc_for(self, segment: Segment, length: float) -> tuple[float, float] | None:
        """
        Return the arc for one ``segment`` as ``(start_angle, span_angle)`` in degrees.

        The span covers clockwise to the segment's end, wrapping past 0 when the
        segment does. Returns ``None`` when either end is outside the window.
        """
        start_angle = self.angle_for(segment.start, length)
        end_angle = self.angle_for(segment.end, length)
        if start_angle is None or end_angle is None:
            return None
        span = end_angle - start_angle
        if span < 0:
            span += 360.0
        return (start_angle, span)

    def arcs_for(self, annotation: Annotation, length: float) -> list[tuple[float, float]]:
        """
        Return one ``(start_angle, span_angle)`` arc per *visible* segment, in order.

        Segments are clipped to the angular window first, so an annotation that
        is partly off-screen draws only its visible part and one that is wholly
        off-screen returns no arcs.
        """
        arcs: list[tuple[float, float]] = []
        for segment in annotation.segments:
            if self.arc_viewport is None:
                arc = self.arc_for(segment, length)
                if arc is not None:
                    arcs.append(arc)
                continue
            for first, last in self.arc_viewport.clip_positions(segment.start, segment.end, length):
                start_angle = self.angle_for(first, length)
                end_angle = self.angle_for(last, length)
                if start_angle is None or end_angle is None:
                    continue
                span = end_angle - start_angle
                if span < 0:
                    span += 360.0
                arcs.append((start_angle, span))
        return arcs


def widened_radius(
    base_radius: float, span_bp: float, length: int, width: float, height: float, pad: float = 0.06
) -> float:
    """
    Return the ring radius used while zoomed.

    An angular window always occupies the full 360-degree sweep, so the ring
    stays a closed circle: "widening" therefore means fitting it to the widget
    (the fitted view keeps the smaller default radius so the centre label has
    room). The result never shrinks below ``base_radius`` and is capped at
    :data:`MAX_RING_RADIUS_FACTOR` times the smaller widget dimension.
    """
    if width <= 0 or height <= 0 or span_bp <= 0 or length <= 0:
        return base_radius
    fitted = min(width, height) * (0.5 - pad / 2.0)
    cap = MAX_RING_RADIUS_FACTOR * min(width, height)
    return max(min(fitted, cap), base_radius)


@dataclass(frozen=True)
class LinearGeometry:
    """Maps sequence positions to x coordinates on a horizontal line."""

    left: float
    width: float
    length: float
    viewport: Viewport | None = None

    def x_for(self, position: float) -> float:
        """Return the x coordinate of ``position``."""
        if self.viewport is not None:
            return self.viewport.x_for(position, self.width, self.left)
        if not self.length:
            return self.left
        return self.left + self.width * (position / self.length)

    def position_for(self, x: float) -> float:
        """Return the sequence position at ``x``, clamped to ``[0, length]``."""
        if self.viewport is not None:
            return self.viewport.position_for(x, self.width, self.left)
        if not self.width:
            return 0.0
        position = (x - self.left) * self.length / self.width
        return min(max(position, 0.0), self.length)

    def range_for(self, start: float, end: float) -> tuple[float, float]:
        """Return the ``(x_start, x_end)`` pixel range of the given positions."""
        return (self.x_for(start), self.x_for(end))
