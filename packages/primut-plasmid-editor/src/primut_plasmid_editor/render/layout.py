"""
Pure geometry for plasmid views.

No Qt is imported here: these classes work in plain pixel coordinates so that
the Qt views and the headless tests can share them. Angles are degrees with 0
at 12 o'clock, increasing clockwise (screen coordinates, y down).
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from primut_plasmid_editor.model.annotations import Annotation


@dataclass(frozen=True)
class CircularGeometry:
    """Maps sequence positions to angles and points on a circle."""

    center_x: float
    center_y: float
    radius: float

    def angle_for(self, position: float, length: float) -> float:
        """
        Return the angle (degrees, 0 at 12 o'clock, clockwise) of ``position``.

        ``position`` must lie in ``[0, length]``; no wrapping is applied, so the
        result stays in ``[0, 360]``.
        """
        if length <= 0:
            return 0.0
        return 360.0 * position / length

    def point_for(self, position: float, length: float, radius: float | None = None) -> tuple[float, float]:
        """Return the ``(x, y)`` point for ``position`` at ``radius`` (default: this geometry's)."""
        if radius is None:
            radius = self.radius
        angle = math.radians(self.angle_for(position, length))
        return (self.center_x + radius * math.sin(angle), self.center_y - radius * math.cos(angle))

    def arc_for(self, annotation: Annotation, length: float) -> tuple[float, float]:
        """
        Return the arc for ``annotation`` as ``(start_angle, span_angle)`` in degrees.

        The start angle is the first segment's start; the span covers clockwise
        from the first segment's start to the last segment's end, wrapping past
        0 when the annotation does.
        """
        start_angle = self.angle_for(annotation.start, length)
        end_angle = self.angle_for(annotation.end, length)
        span = end_angle - start_angle
        if span < 0:
            span += 360.0
        return (start_angle, span)


@dataclass(frozen=True)
class LinearGeometry:
    """Maps sequence positions to x coordinates on a horizontal line."""

    left: float
    width: float
    length: float

    def x_for(self, position: float) -> float:
        """Return the x coordinate of ``position``."""
        if not self.length:
            return self.left
        return self.left + self.width * (position / self.length)

    def position_for(self, x: float) -> float:
        """Return the sequence position at ``x``, clamped to ``[0, length]``."""
        if not self.width:
            return 0.0
        position = (x - self.left) * self.length / self.width
        return min(max(position, 0.0), self.length)

    def range_for(self, start: float, end: float) -> tuple[float, float]:
        """Return the ``(x_start, x_end)`` pixel range of the given positions."""
        return (self.x_for(start), self.x_for(end))
