"""
Annotation value objects for the plasmid editor.

Coordinates are 0-based half-open: a segment covers positions
``start .. end - 1`` relative to the document sequence.
"""

from __future__ import annotations

from collections.abc import Mapping
from itertools import pairwise
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

AnnotationKind = Literal["feature", "primer", "cds", "orf", "part"]


def _validate_segment_order(segments: list[Segment]) -> None:
    """Raise ValueError unless ``segments`` is ordered by start and non-overlapping."""
    for prev, curr in pairwise(segments):
        if curr.start < prev.start:
            msg = f"segments must be ordered by start: {prev} before {curr}"
            raise ValueError(msg)
        if prev.overlaps(curr):
            msg = f"segments must not overlap: {prev} overlaps {curr}"
            raise ValueError(msg)


class Segment(BaseModel):
    """A contiguous 0-based half-open interval on the sequence."""

    start: int
    end: int

    def __init__(self, start: int | None = None, end: int | None = None) -> None:
        """
        Create a segment; ``start`` and ``end`` may be given positionally or by keyword.

        Both bounds are required: omitting either raises ``TypeError`` rather than
        silently defaulting a missing bound to 0.
        """
        if start is None or end is None:
            msg = "Segment requires both 'start' and 'end'"
            raise TypeError(msg)
        super().__init__(start=start, end=end)  # type: ignore[call-arg]

    @model_validator(mode="after")
    def _validate_bounds(self) -> Segment:
        """Reject empty or negative intervals."""
        if self.start < 0 or self.start >= self.end:
            msg = f"segment must satisfy 0 <= start < end, got start={self.start}, end={self.end}"
            raise ValueError(msg)
        return self

    def length(self) -> int:
        """Return the number of covered positions."""
        return self.end - self.start

    def overlaps(self, other: Segment) -> bool:
        """Return True if the half-open intervals intersect."""
        return self.start < other.end and other.start < self.end

    def shift(self, delta: int) -> Segment:
        """Return a new segment moved by ``delta`` positions."""
        return Segment(start=self.start + delta, end=self.end + delta)

    def contains(self, position: int) -> bool:
        """Return True if ``position`` lies inside the half-open interval."""
        return self.start <= position < self.end


class Annotation(BaseModel):
    """A named annotation spanning one or more ordered, non-overlapping segments."""

    model_config = ConfigDict(frozen=True)

    id: str = Field(min_length=1)
    name: str
    segments: list[Segment] = Field(min_length=1)
    strand: int = 1
    color: str | None = None
    notes: str = ""
    qualifiers: dict[str, str] = Field(default_factory=dict)
    kind: AnnotationKind = "feature"

    @field_validator("strand")
    @classmethod
    def _validate_strand(cls, value: int) -> int:
        """Restrict strand to +1 or -1."""
        if value not in (1, -1):
            msg = f"strand must be 1 or -1, got {value}"
            raise ValueError(msg)
        return value

    @model_validator(mode="after")
    def _validate_segments(self) -> Annotation:
        """Require segments to be ordered by start and non-overlapping."""
        _validate_segment_order(self.segments)
        return self

    @property
    def start(self) -> int:
        """Return the first covered position."""
        return self.segments[0].start

    @property
    def end(self) -> int:
        """Return one past the last covered position."""
        return self.segments[-1].end

    @property
    def length(self) -> int:
        """Return the total number of covered positions."""
        return sum(segment.length() for segment in self.segments)

    @property
    def is_multi_segment(self) -> bool:
        """Return True if the annotation spans more than one segment."""
        return len(self.segments) > 1


class PrimerAnnotation(Annotation):
    """A primer bound to a contiguous binding site on the sequence."""

    sequence: str
    binding_site: Segment
    tm: float | None = None
    gc: float | None = None
    kind: AnnotationKind = "primer"

    @model_validator(mode="before")
    @classmethod
    def _inject_segments(cls, data: Any) -> Any:  # type: ignore[operator]
        """Derive ``segments`` from ``binding_site`` and default ``kind`` to ``primer``."""
        if isinstance(data, Mapping):
            data = dict(data)
            if "binding_site" in data:
                data["segments"] = [data["binding_site"]]
            if "kind" not in data:
                data["kind"] = "primer"
            elif data["kind"] != "primer":
                msg = f"primer annotation kind must be 'primer', got {data['kind']!r}"
                raise ValueError(msg)
        return data

    @field_validator("sequence")
    @classmethod
    def _uppercase_sequence(cls, value: str) -> str:
        """Store the primer sequence uppercased."""
        return value.upper()

    @model_validator(mode="after")
    def _validate_binding_site_length(self) -> PrimerAnnotation:
        """Require the sequence length to match the binding site length."""
        if len(self.sequence) != self.binding_site.length():
            msg = (
                f"primer sequence length {len(self.sequence)} "
                f"does not match binding site length {self.binding_site.length()}"
            )
            raise ValueError(msg)
        return self


class CDSAnnotation(Annotation):
    """A coding feature with frame and (unvalidated) protein information."""

    frame: int = 0
    protein: str = ""
    start_codon: str = ""
    stop_codon: str = ""
    is_target: bool = False
    kind: AnnotationKind = "cds"

    @field_validator("frame")
    @classmethod
    def _validate_frame(cls, value: int) -> int:
        """Restrict frame to 0, 1, or 2."""
        if value not in (0, 1, 2):
            msg = f"frame must be 0, 1, or 2, got {value}"
            raise ValueError(msg)
        return value

    @model_validator(mode="before")
    @classmethod
    def _default_kind(cls, data: Any) -> Any:  # type: ignore[operator]
        """Default ``kind`` to ``cds`` and reject a contradictory explicit value."""
        if isinstance(data, Mapping):
            data = dict(data)
            if "kind" not in data:
                data["kind"] = "cds"
            elif data["kind"] != "cds":
                msg = f"CDS annotation kind must be 'cds', got {data['kind']!r}"
                raise ValueError(msg)
        return data
