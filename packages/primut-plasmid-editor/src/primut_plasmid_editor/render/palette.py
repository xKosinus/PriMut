"""
Color palette for the plasmid editor.

A single frozen dataclass carries the colors both the linear and the circular
views draw with, so the two stay visually consistent. The defaults are the
dark PriMut theme.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from PySide6.QtGui import QColor

#: The dark PriMut palette as ``(red, green, blue)`` triples.
_DARK_RGB: dict[str, tuple[int, int, int]] = {
    "background": (26, 27, 33),
    "foreground": (230, 231, 235),
    "axis": (120, 122, 130),
    "feature": (86, 156, 214),
    "primer": (224, 138, 90),
    "cds": (106, 190, 124),
    "selection": (240, 200, 80),
    "mutation": (230, 90, 90),
}


def _color(name: str) -> QColor:
    """Return a fresh ``QColor`` for one entry of the dark palette."""
    return QColor(*_DARK_RGB[name])


@dataclass(frozen=True)
class EditorTheme:
    """The colors a plasmid editor view draws with (dark PriMut defaults)."""

    background: QColor = field(default_factory=lambda: _color("background"))
    foreground: QColor = field(default_factory=lambda: _color("foreground"))
    axis: QColor = field(default_factory=lambda: _color("axis"))
    feature: QColor = field(default_factory=lambda: _color("feature"))
    primer: QColor = field(default_factory=lambda: _color("primer"))
    cds: QColor = field(default_factory=lambda: _color("cds"))
    selection: QColor = field(default_factory=lambda: _color("selection"))
    mutation: QColor = field(default_factory=lambda: _color("mutation"))

    def color_for(self, kind: str) -> QColor:
        """
        Return the theme color for an annotation ``kind``.

        ``primer`` and ``cds`` use their own colors; any other kind falls back
        to the generic feature color.
        """
        match kind:
            case "primer":
                return self.primer
            case "cds":
                return self.cds
            case _:
                return self.feature
