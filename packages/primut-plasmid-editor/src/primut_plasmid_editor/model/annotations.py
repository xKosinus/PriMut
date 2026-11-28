"""
Annotation value objects for the plasmid editor.

Coordinates are 0-based half-open: a segment covers positions
``start .. end - 1`` relative to the document sequence.
"""

from __future__ import annotations

from itertools import pairwise
from typing import Literal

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
        """Create a segment; ``start`` and ``end`` may also be given positionally."""
        super().__init__(  # type: ignore[call-arg]
            start=start if start is not None else 0,
            end=end if end is not None else 0,
        )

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


class _SegmentStore:
    """Mixin providing a class-level slot for pending segment data during validation."""

    _pending_segments: list[Segment] | None = None


class Annotation(_SegmentStore, BaseModel):
    """A named annotation spanning one or more ordered, non-overlapping segments."""

    model_config = ConfigDict(frozen=True)

    id: str = Field(min_length=1)
    name: str
    strand: int = 1
    color: str | None = None
    notes: str = ""
    qualifiers: dict[str, str] = Field(default_factory=dict)
    kind: AnnotationKind = "feature"

    def __init__(
        self,
        id: str,
        name: str,
        segments: list[Segment] | None = None,
        strand: int = 1,
        color: str | None = None,
        notes: str = "",
        qualifiers: dict[str, str] | None = None,
        kind: AnnotationKind = "feature",
    ) -> None:
        """Create an annotation, accepting ``segments`` as the segment keyword."""
        type(self)._pending_segments = segments
        super().__init__(  # type: ignore[call-arg]
            id=id,
            name=name,
            strand=strand,
            color=color,
            notes=notes,
            qualifiers=qualifiers if qualifiers is not None else {},
            kind=kind,
        )
        if segments is not None:
            object.__setattr__(self, "_segment_list", segments)

    def model_post_init(self, __context: object) -> None:
        """Validate segments after the instance is fully initialised."""
        segments = type(self)._pending_segments
        if segments is not None:
            if not segments:
                msg = "segments must not be empty"
                raise ValueError(msg)
            _validate_segment_order(segments)

    @field_validator("strand")
    @classmethod
    def _validate_strand(cls, value: int) -> int:
        """Restrict strand to +1 or -1."""
        if value not in (1, -1):
            msg = f"strand must be 1 or -1, got {value}"
            raise ValueError(msg)
        return value

    @property
    def segments(self) -> list[Segment]:
        """Return the ordered, non-overlapping segments."""
        return list(self._segment_list)  # type: ignore[attr-defined]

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

    def __init__(
        self,
        id: str,
        name: str,
        sequence: str,
        binding_site: Segment,
        strand: int = 1,
        color: str | None = None,
        notes: str = "",
        qualifiers: dict[str, str] | None = None,
        tm: float | None = None,
        gc: float | None = None,
    ) -> None:
        """Create a primer; ``segments`` is ignored in favour of ``binding_site``."""
        type(self)._pending_segments = None
        BaseModel.__init__(  # type: ignore[call-arg]
            self,
            id=id,
            name=name,
            strand=strand,
            color=color,
            notes=notes,
            qualifiers=qualifiers if qualifiers is not None else {},
            kind="primer",
            sequence=sequence.upper(),
            binding_site=binding_site,
            tm=tm,
            gc=gc,
        )

    @model_validator(mode="after")
    def _validate_binding_site(self) -> PrimerAnnotation:
        """Require the sequence to match the binding site length."""
        if len(self.sequence) != self.binding_site.length():
            msg = (
                f"primer sequence length {len(self.sequence)} "
                f"does not match binding site length {self.binding_site.length()}"
            )
            raise ValueError(msg)
        return self

    @property
    def segments(self) -> list[Segment]:
        """Return the single binding-site segment."""
        return [self.binding_site]

    def model_post_init(self, __context: object) -> None:
        """Primer segments are derived from ``binding_site``; no extra validation needed."""


class CDSAnnotation(Annotation):
    """A coding feature with frame and (unvalidated) protein information."""

    frame: int = 0
    protein: str = ""
    start_codon: str = ""
    stop_codon: str = ""

    def __init__(
        self,
        id: str,
        name: str,
        segments: list[Segment] | None = None,
        strand: int = 1,
        color: str | None = None,
        notes: str = "",
        qualifiers: dict[str, str] | None = None,
        frame: int = 0,
        protein: str = "",
        start_codon: str = "",
        stop_codon: str = "",
    ) -> None:
        """Create a CDS annotation."""
        type(self)._pending_segments = segments
        BaseModel.__init__(  # type: ignore[call-arg]
            self,
            id=id,
            name=name,
            strand=strand,
            color=color,
            notes=notes,
            qualifiers=qualifiers if qualifiers is not None else {},
            kind="cds",
            frame=frame,
            protein=protein,
            start_codon=start_codon,
            stop_codon=stop_codon,
        )
        if segments is not None:
            object.__setattr__(self, "_segment_list", segments)

    @field_validator("frame")
    @classmethod
    def _validate_frame(cls, value: int) -> int:
        """Restrict frame to 0, 1, or 2."""
        if value not in (0, 1, 2):
            msg = f"frame must be 0, 1, or 2, got {value}"
            raise ValueError(msg)
        return value
