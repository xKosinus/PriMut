"""
Zoom/pan viewport for the linear map and sequence views.

A :class:`Viewport` is the visible window of a sequence: it starts at ``start``
and covers ``span`` positions, out of a document of ``length`` positions. It is
a frozen value object so views can diff it cheaply and tests can compare it.
When ``span == length`` the view is *fitted* (the whole sequence is visible),
which reproduces the pre-zoom rendering exactly.

No Qt is imported here: the viewport works in plain numbers.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

#: Smallest allowed span (one base). Zooming further would show less than a base.
MIN_SPAN = 1.0


@dataclass(frozen=True)
class Viewport:
    """The visible position window ``[start, start + span)`` of a sequence."""

    start: float
    span: float
    length: int

    @classmethod
    def fit(cls, length: int) -> Viewport:
        """Return a viewport showing the whole sequence."""
        span = float(max(length, 1))
        return cls(start=0.0, span=span, length=max(length, 1))

    # ------------------------------------------------------------ properties

    @property
    def is_fit(self) -> bool:
        """Return ``True`` when the whole sequence is visible."""
        return self.span >= self.length

    @property
    def zoom(self) -> float:
        """Return the zoom factor (``length / span``); ``1.0`` when fitted."""
        return self.length / self.span if self.span else 1.0

    def visible_range(self) -> tuple[float, float]:
        """Return the half-open ``(start, end)`` position range that is visible."""
        return (self.start, self.start + self.span)

    # -------------------------------------------------------------- mapping

    def x_for(self, position: float, width: float, left: float) -> float:
        """Return the x pixel for ``position`` within a plot of ``width`` starting at ``left``."""
        if self.span <= 0 or width <= 0:
            return left
        return left + width * ((position - self.start) / self.span)

    def position_for(self, x: float, width: float, left: float) -> float:
        """Return the sequence position at pixel ``x``, clamped to the visible window."""
        if width <= 0:
            return self.start
        position = self.start + (x - left) * self.span / width
        return min(max(position, self.start), self.start + self.span)

    # ------------------------------------------------------------- transform

    def clamp(self) -> Viewport:
        """
        Return a viewport with legal bounds.

        The span is limited to ``[MIN_SPAN, length]``; the start is kept inside
        ``[0, length - span]`` so the view never shows blank space past either end.
        """
        span = min(max(self.span, MIN_SPAN), float(self.length))
        max_start = max(self.length - span, 0.0)
        start = min(max(self.start, 0.0), max_start)
        return Viewport(start=start, span=span, length=self.length)

    def zoom_at(self, anchor_x: float, factor: float, width: float, left: float) -> Viewport:
        """
        Return a viewport zoomed by ``factor``, keeping the base under ``anchor_x`` fixed.

        ``factor > 1`` zooms in (shrinks the span). Zooming out past the fitted
        view returns the fitted viewport. The result is clamped.
        """
        if factor <= 0:
            msg = f"zoom factor must be positive, got {factor}"
            raise ValueError(msg)
        anchor_position = self.position_for(anchor_x, width, left)
        new_span = self.span / factor
        if new_span >= self.length or math.isclose(factor, 1.0):
            return Viewport.fit(self.length)
        offset_ratio = (anchor_x - left) / width if width > 0 else 0.0
        new_start = anchor_position - offset_ratio * new_span
        return Viewport(start=new_start, span=new_span, length=self.length).clamp()

    def pan(self, delta_positions: float) -> Viewport:
        """Return a viewport moved right by ``delta_positions`` (negative moves left)."""
        return Viewport(start=self.start + delta_positions, span=self.span, length=self.length).clamp()
