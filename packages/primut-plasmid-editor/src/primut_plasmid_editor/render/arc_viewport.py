"""
Eccentric (angular) viewport for the circular map.

When the user zooms into a region of the plasmid ring, the visible *angular*
span shrinks while the ring stays on screen. :class:`AngularViewport` holds that
window as a sequence-position range and maps positions to on-screen angles
(``0`` at 12 o'clock, increasing clockwise). Positions outside the window map to
``None`` so the views can skip them.

The on-screen sweep is always ``360`` degrees once zoomed; the window is the
part of the sequence shown across it. No Qt is imported here.
"""

from __future__ import annotations

from dataclasses import dataclass

#: Deepest angular zoom: about one base per degree at full zoom.
MAX_ANGULAR_ZOOM = 360

#: Below this many visible bases the circular view switches to a straight band.
DETAIL_BAND_SPAN_BP = 100.0

#: Smallest allowed window, in bases.
MIN_SPAN_BP = 1.0

_EPS = 1e-9


@dataclass(frozen=True)
class AngularViewport:
    """The visible angular window ``[start, start + span)`` of a sequence."""

    start: float
    span: float
    length: int

    def __post_init__(self) -> None:
        """Normalise ``start`` into ``[0, length)`` and clamp ``span``."""
        length = max(self.length, 1)
        min_span = min(MIN_SPAN_BP, float(length))
        span = min(max(self.span, min_span), float(length))
        object.__setattr__(self, "length", length)
        object.__setattr__(self, "span", span)
        object.__setattr__(self, "start", self.start % length)

    @classmethod
    def fit(cls, length: int) -> AngularViewport:
        """Return a viewport showing the whole sequence as a closed ring."""
        length = max(length, 1)
        return cls(start=0.0, span=float(length), length=length)

    # ------------------------------------------------------------ properties

    @property
    def is_fit(self) -> bool:
        """Return ``True`` when the whole sequence is visible."""
        return self.span >= self.length

    @property
    def zoom(self) -> float:
        """Return the zoom factor (``length / span``)."""
        return self.length / self.span if self.span else 1.0

    def visible_positions(self) -> tuple[float, float]:
        """Return the ``(start, end)`` positions of the window (``end`` may exceed ``length``)."""
        return (self.start, self.start + self.span)

    def screen_span(self) -> float:
        """Return the on-screen sweep in degrees (always 360 once a window is set)."""
        return 360.0

    # -------------------------------------------------------------- mapping

    def angle_for(self, position: float, length: float) -> float | None:
        """
        Return the on-screen angle of ``position``, or ``None`` when outside the window.

        ``position == start`` maps to ``0``; the window's end maps to ``360``.
        """
        span_length = length or self.length
        offset = (position - self.start) % span_length
        if offset > self.span + _EPS:
            return None
        return min(offset / self.span * 360.0, 360.0)

    def position_for_angle(self, angle: float, length: float) -> float | None:
        """Return the sequence position at screen ``angle``, or ``None`` outside ``[0, 360]``."""
        if angle < -_EPS or angle > 360.0 + _EPS:
            return None
        span_length = length or self.length
        return (self.start + angle / 360.0 * self.span) % span_length

    # ------------------------------------------------------------- transform

    def zoom_at(self, angle: float, factor: float) -> AngularViewport:
        """Zoom by ``factor`` keeping the position under screen ``angle`` fixed."""
        if factor <= 0:
            msg = f"zoom factor must be positive, got {factor}"
            raise ValueError(msg)
        anchor = (self.start + angle / 360.0 * self.span) % self.length
        new_span = self.span / factor
        if new_span >= self.length:
            return AngularViewport.fit(self.length)
        min_span = min(MIN_SPAN_BP, float(self.length))
        new_span = max(new_span, min_span)
        return AngularViewport(start=anchor - angle / 360.0 * new_span, span=new_span, length=self.length)

    def pan_degrees(self, delta_degrees: float) -> AngularViewport:
        """Rotate the window by ``delta_degrees`` of on-screen sweep."""
        return AngularViewport(
            start=self.start + delta_degrees / 360.0 * self.span,
            span=self.span,
            length=self.length,
        )

    # ------------------------------------------------------------- clipping

    def clip_positions(self, start: float, end: float, length: float | None = None) -> list[tuple[float, float]]:
        """
        Return the parts of ``[start, end)`` inside the window, as unwrapped positions.

        A window that crosses the origin is handled by testing a second copy of
        the segment shifted by one sequence length; returned positions may
        therefore exceed ``length`` and must be normalised by the caller.
        """
        if self.is_fit:
            return [(start, end)] if end > start else []
        low = self.start
        high = self.start + self.span
        span_length = float(length or self.length)
        pieces: list[tuple[float, float]] = []
        for shift in (0.0, span_length):
            first = max(start + shift, low)
            last = min(end + shift, high)
            if last > first:
                pieces.append((first, last))
        return pieces

    def clip_arc(self, start_angle: float, span_angle: float) -> list[tuple[float, float]]:
        """
        Return the parts of a screen-angle arc inside the visible ``[0, 360]`` sweep.

        The input arc may start outside ``[0, 360]`` (for example an arc computed
        from unwrapped positions); only the overlapping pieces are returned.
        """
        if self.is_fit:
            return [(start_angle % 360.0, span_angle)] if span_angle > 0 else []
        low = start_angle % 360.0
        high = low + span_angle
        pieces: list[tuple[float, float]] = []
        for shift in (0.0, 360.0):
            first = max(low + shift, 0.0)
            last = min(high + shift, 360.0)
            if last > first:
                pieces.append((first, last - first))
        return pieces
