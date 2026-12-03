"""
Shared selection gestures for the three editor views.

The mixin implements the interaction model from the specification: a click
selects a zero-length position, shift-click extends from the previous anchor,
dragging selects a range, and Escape clears. Views convert their own pixel
coordinates to sequence positions and delegate the selection arithmetic here,
so all three views behave identically.

The mixin is Qt-free: views override :meth:`_emit_gesture` and
:meth:`_emit_context` to emit their own Qt signals.
"""

from __future__ import annotations

from typing import Any

from primut_plasmid_editor.model.selection import Selection


class SelectionGestureMixin:
    """Selection gesture arithmetic shared by the editor views."""

    def __init__(self) -> None:
        """Initialise the gesture state (call from the view's ``__init__``)."""
        super().__init__()
        self._gesture_anchor: int | None = None
        self._gesture_press: int | None = None
        self.last_gesture: Selection | None = None
        self.last_context: tuple[int | None, Any] | None = None

    @property
    def anchor(self) -> int | None:
        """Return the current selection anchor position, if any."""
        return self._gesture_anchor

    def _emit_gesture(self, selection: Selection | None) -> None:
        """Record a gesture; views override this to emit ``selectionChanged``."""
        self.last_gesture = selection

    def _emit_context(self, position: int | None, point: Any) -> None:
        """Record a context request; views override this to emit ``contextRequested``."""
        self.last_context = (position, point)

    def press(self, position: int, anchor: int | None, shift: bool, extend: bool) -> Selection:
        """
        Record a press and return the resulting selection.

        A shift-click (``shift and anchor is not None``) selects from the
        anchor to ``position`` keeping drag order; otherwise the selection is a
        zero-length position and becomes the new anchor.
        """
        if shift and anchor is not None:
            start, end = anchor, position
        else:
            self._gesture_anchor = position
            start = end = position
        self._gesture_press = start
        selection = Selection(start, end)
        self._emit_gesture(selection)
        return selection

    def drag(self, position: int) -> Selection | None:
        """Extend the selection from the press anchor to ``position``."""
        if self._gesture_press is None:
            return None
        selection = Selection(self._gesture_press, position)
        self._emit_gesture(selection)
        return selection

    def release(self) -> None:
        """End a drag (the selection stays as emitted)."""
        self._gesture_press = None

    def clear(self) -> None:
        """Clear the anchor and emit ``None``."""
        self._gesture_anchor = None
        self._gesture_press = None
        self._emit_gesture(None)

    def request_context(self, position: int | None, point: Any) -> None:
        """Emit a context request with the hit position and widget point."""
        self._emit_context(position, point)
