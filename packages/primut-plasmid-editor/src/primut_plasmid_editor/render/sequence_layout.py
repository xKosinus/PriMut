"""
Pure row layout for the sequence text view.

The sequence is drawn as rows of bases (60, 120, or 240 per row) with optional
translation rows below each base row. :class:`SequenceLayout` owns that
arithmetic so the Qt view can paint only the rows that are actually visible.
No Qt is imported here.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

#: Supported bases-per-row densities, from densest to widest.
BASES_PER_ROW_CHOICES: tuple[int, ...] = (60, 120, 240)


@dataclass(frozen=True)
class SequenceLayout:
    """Row geometry for a sequence of a given length."""

    bases_per_row: int = 60
    row_height: int = 18
    translation_rows: int = 0
    translation_height: int = 14
    left: float = 8.0
    top: float = 4.0

    @property
    def row_pitch(self) -> int:
        """Vertical distance between the tops of consecutive base rows."""
        return self.row_height + self.translation_rows * self.translation_height

    def rows(self, length: int) -> int:
        """Return the number of base rows needed for ``length`` bases (at least one)."""
        return max(1, math.ceil(max(length, 0) / self.bases_per_row))

    def total_height(self, length: int) -> int:
        """Return the full content height for ``length`` bases."""
        return self.rows(length) * self.row_pitch

    def row_for_position(self, position: int) -> int:
        """Return the row containing ``position``."""
        return max(0, position) // self.bases_per_row

    def row_top(self, row: int) -> float:
        """Return the y coordinate of the top of ``row``."""
        return self.top + row * self.row_pitch

    def visible_rows(self, scroll_y: float, height: float, length: int) -> tuple[int, int]:
        """
        Return the half-open row range ``(first, last)`` visible in a window.

        Rows are measured in content space (the ``top`` padding only offsets
        painting). Partially visible rows at both edges are included and the
        range is clamped to the content.
        """
        row_count = self.rows(length)
        if height <= 0:
            return (0, 1)
        first = max(0, int(scroll_y // self.row_pitch))
        last = math.ceil((scroll_y + height) / self.row_pitch)
        first = min(first, row_count - 1)
        last = min(max(last, first + 1), row_count)
        return (first, last)

    def position_for(self, x: float, y: float, scroll_y: float, length: int, advance: float = 1.0) -> int:
        """
        Return the base index under ``(x, y)``, clamped to ``[0, length - 1]``.

        ``x`` selects the column using the monospace ``advance`` in pixels and
        ``y`` the row, accounting for ``scroll_y``.
        """
        if length <= 0:
            return 0
        row = max(0, int((y - self.top + scroll_y) // self.row_pitch))
        column = max(0, int((x - self.left) // max(advance, 1e-9)))
        column = min(column, self.bases_per_row - 1)
        position = row * self.bases_per_row + column
        return min(max(position, 0), length - 1)
