"""
Selection and caret value objects for the plasmid editor.

Coordinates are 0-based half-open. A ``Selection`` may be given in either
order (the user may drag in either direction); ``normalized`` re-orders the
bounds, and for circular documents a wrapping selection (``start > end``)
returns a range extended past the end of the sequence.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Selection:
    """A half-open selection of sequence positions, given in drag order."""

    start: int
    end: int

    def normalized(self, length: int, circular: bool = False) -> tuple[int, int]:
        """
        Return the selection as an ordered ``(start, end)`` pair.

        Non-circular selections are re-ordered when ``start > end``. Circular
        selections where ``start > end`` wrap the sequence and are returned
        as ``(start, end + length)``.
        """
        if self.start <= self.end:
            return (self.start, self.end)
        if circular:
            return (self.start, self.end + length)
        return (self.end, self.start)

    @property
    def length(self) -> int:
        """Return the number of covered positions, ignoring wrap-around."""
        return abs(self.end - self.start)

    def contains(self, position: int) -> bool:
        """Return ``True`` if ``position`` lies inside the half-open selection."""
        lo = min(self.start, self.end)
        hi = max(self.start, self.end)
        return lo <= position < hi


@dataclass(frozen=True)
class Caret:
    """A single cursor position in the sequence."""

    position: int
