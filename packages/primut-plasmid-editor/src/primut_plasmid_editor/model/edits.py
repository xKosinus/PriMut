"""
Edit commands for the plasmid editor.

Each command is an immutable value object describing one edit and implements
``apply(document) -> PlasmidDocument``: it never mutates the input document and
returns a new one. Sequence edits keep annotation segments consistent with the
sequence: ``InsertBases`` shifts segments after the insertion point and extends
segments spanning it; ``DeleteRange`` splits segments that span the deleted
range into a left remainder (original coordinates) and a right remainder
(shifted left by the deleted length), shifts segments entirely after the range,
and drops annotations left without any segment. Primers whose binding site is
touched by an edit are dropped rather than altered. ``ReplaceRange`` composes a
delete followed by an insert and returns one new document.

Commands deliberately have no ``revert`` method in Phase 1: ``UndoStack``
stores document snapshots instead.
"""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from typing import Any

from primut_plasmid_editor.model.annotations import Annotation, PrimerAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument, Topology, _sequence_hash


class EditCommand(abc.ABC):
    """Base class for all document edit commands."""

    @abc.abstractmethod
    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with this edit applied to ``document``."""


def _validate_insert_position(position: int, length: int) -> None:
    """Raise ``ValueError`` unless ``position`` is a valid insertion point."""
    if position < 0 or position > length:
        msg = f"insert position {position} is out of range for sequence of length {length}"
        raise ValueError(msg)


def _validate_range(start: int, end: int, length: int) -> None:
    """
    Raise ``ValueError`` unless ``start .. end`` is a valid non-empty range.

    ``end`` is clamped to ``length`` for the purpose of validation, so a range
    extending past the sequence end deletes everything from ``start`` on.
    """
    if start < 0 or start > length or start >= end:
        msg = f"range {start}..{end} is out of bounds for sequence of length {length}"
        raise ValueError(msg)


def _insert_into_segment(segment: Segment, position: int, count: int) -> Segment:
    """Return ``segment`` shifted by an insertion of ``count`` bases at ``position``."""
    if position <= segment.start:
        return segment.shift(count)
    if position >= segment.end:
        return segment
    return Segment(start=segment.start, end=segment.end + count)


def _rebuild_annotation(annotation: Annotation, segments: list[Segment]) -> Annotation:
    """
    Return a copy of ``annotation`` with ``segments`` substituted.

    The concrete class is preserved via the tagged-dict machinery so that
    ``PrimerAnnotation``/``CDSAnnotation`` fields survive the edit. Callers are
    responsible for keeping a ``PrimerAnnotation`` valid: only a purely shifted
    binding site may be passed (the primer sequence is never altered).
    """
    data = annotation.model_dump()
    data["segments"] = [segment.model_dump() for segment in segments]
    if isinstance(annotation, PrimerAnnotation) and segments:
        data["binding_site"] = segments[0].model_dump()
    return type(annotation).model_validate(data)


def _insert_annotations(document: PlasmidDocument, position: int, count: int) -> list[Annotation]:
    """
    Return the document's annotations after an insertion of ``count`` bases at ``position``.

    A primer is dropped only when the insertion point lies strictly inside its
    binding site (``start < position < end``): that breaks the primer's
    binding. An insertion at or before the site's start shifts it (including
    exactly at ``start``, which moves the whole site right); one at or after
    the site's end leaves it unchanged.
    """
    result: list[Annotation] = []
    for annotation in document.annotations:
        if (
            isinstance(annotation, PrimerAnnotation)
            and annotation.binding_site.start < position < annotation.binding_site.end
        ):
            continue
        result.append(
            _rebuild_annotation(
                annotation, [_insert_into_segment(segment, position, count) for segment in annotation.segments]
            )
        )
    return result


def _coalesce_segments(segments: list[Segment]) -> list[Segment]:
    """
    Return ``segments`` sorted by start with adjacent pieces merged.

    Two pieces are adjacent when the next one starts exactly where the previous
    one ends (``next.start == prev.end``); they are merged into a single
    contiguous segment. This restores features whose middle gap was removed by
    a deletion, so the coverage is not inflated by a spurious boundary.
    """
    if not segments:
        return []
    ordered = sorted(segments, key=lambda segment: segment.start)
    coalesced: list[Segment] = [ordered[0]]
    for segment in ordered[1:]:
        previous = coalesced[-1]
        if segment.start <= previous.end:
            # Adjacent or overlapping: extend the previous piece.
            coalesced[-1] = Segment(start=previous.start, end=max(previous.end, segment.end))
        else:
            coalesced.append(segment)
    return coalesced


def _delete_from_segment(segment: Segment, del_start: int, del_end: int) -> list[Segment]:
    """
    Return the surviving parts of ``segment`` after deleting ``del_start .. del_end - 1``.

    A segment that spans the deleted range is split into a left remainder at
    its original coordinates and a right remainder shifted left by the deleted
    length. A segment entirely before the range is unchanged; one entirely
    after it shifts left. An empty list is returned when the segment is fully
    covered by the deletion.
    """
    s, e = segment.start, segment.end
    parts: list[Segment] = []
    if s < del_start:
        # Left remainder, kept at its original coordinates.
        parts.append(Segment(start=s, end=min(e, del_start)))
    if e > del_end:
        # Right remainder, shifted left by the deleted length.
        parts.append(Segment(start=max(s, del_end) - (del_end - del_start), end=e - (del_end - del_start)))
    return parts


def _delete_annotations(document: PlasmidDocument, start: int, end: int) -> list[Annotation]:
    """
    Return the document's annotations after deleting ``start .. end - 1``.

    Surviving segment parts are flattened and coalesced, so a feature spanning
    the deleted range becomes multi-segment, and pieces that become adjacent
    when a middle gap is removed merge back into one segment. Primers whose
    binding site is touched are dropped.
    """
    result: list[Annotation] = []
    for annotation in document.annotations:
        if isinstance(annotation, PrimerAnnotation) and annotation.binding_site.overlaps(Segment(start, end)):
            # The binding site is touched: the primer no longer binds.
            continue
        segments: list[Segment] = []
        for segment in annotation.segments:
            segments.extend(_delete_from_segment(segment, start, end))
        segments = _coalesce_segments(segments)
        if segments:
            result.append(_rebuild_annotation(annotation, segments))
    return result


def _replace_fields(
    document: PlasmidDocument,
    *,
    sequence: str,
    annotations: list[Annotation],
) -> PlasmidDocument:
    """
    Return a copy of ``document`` with ``sequence`` and ``annotations`` substituted.

    The sequence hash is recomputed from the new sequence; concrete annotation
    types are preserved via the same tagged-dict machinery the document itself
    uses, so ``PrimerAnnotation``/``CDSAnnotation`` fields survive.
    """
    data = document.model_dump()
    data["sequence"] = sequence
    # Keep the invariant: an empty sequence (placeholder) carries an empty hash.
    data["sequence_hash"] = _sequence_hash(sequence) if sequence else ""
    data["annotations"] = [
        {**annotation.model_dump(), "__type__": type(annotation).__name__} for annotation in annotations
    ]
    return type(document).model_validate(data)


@dataclass(frozen=True)
class InsertBases(EditCommand):
    """Insert ``bases`` at ``position`` (0-based, may equal the sequence length)."""

    position: int
    bases: str

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with ``bases`` inserted at ``position``."""
        _validate_insert_position(self.position, len(document.sequence))
        if not self.bases:
            # A zero-length insertion is a no-op: return the document unchanged.
            return document
        sequence = document.sequence[: self.position] + self.bases + document.sequence[self.position :]
        annotations = _insert_annotations(document, self.position, len(self.bases))
        return _replace_fields(document, sequence=sequence, annotations=annotations)


@dataclass(frozen=True)
class DeleteRange(EditCommand):
    """Delete the half-open range ``start .. end - 1``."""

    start: int
    end: int

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with the range ``start .. end - 1`` removed."""
        _validate_range(self.start, self.end, len(document.sequence))
        end = min(self.end, len(document.sequence))
        sequence = document.sequence[: self.start] + document.sequence[end:]
        annotations = _delete_annotations(document, self.start, end)
        return _replace_fields(document, sequence=sequence, annotations=annotations)


@dataclass(frozen=True)
class ReplaceRange(EditCommand):
    """Replace the half-open range ``start .. end - 1`` with ``bases``."""

    start: int
    end: int
    bases: str

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with ``start .. end - 1`` replaced by ``bases``."""
        # A zero-length range is a pure insertion.
        if self.start == self.end:
            return InsertBases(self.start, self.bases).apply(document)
        # Compose a delete followed by an insert; inserting after the delete
        # keeps every intermediate coordinate valid and keeps annotation
        # positions consistent.
        deleted = DeleteRange(self.start, self.end).apply(document)
        return InsertBases(self.start, self.bases).apply(deleted)


@dataclass(frozen=True)
class AddAnnotation(EditCommand):
    """Append ``annotation`` to the document."""

    annotation: Annotation

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with ``annotation`` appended."""
        return document.add_annotation(self.annotation)


@dataclass(frozen=True)
class AddAnnotations(EditCommand):
    """Append several annotations to the document in one undoable step."""

    annotations: list[Annotation]

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with every annotation appended in order."""
        updated = document
        for annotation in self.annotations:
            updated = updated.add_annotation(annotation)
        return updated


@dataclass(frozen=True)
class UpdateAnnotation(EditCommand):
    """Update the fields of the annotation ``annotation_id`` given in ``changes``."""

    annotation_id: str
    changes: dict[str, Any] = field(default_factory=dict)

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with the target annotation updated."""
        return document.update_annotation(self.annotation_id, self.changes)


@dataclass(frozen=True)
class DeleteAnnotation(EditCommand):
    """Remove the annotation ``annotation_id`` from the document."""

    annotation_id: str

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document without the target annotation."""
        return document.delete_annotation(self.annotation_id)


@dataclass(frozen=True)
class SetTopology(EditCommand):
    """Set the document's topology."""

    topology: Topology

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document with ``topology`` set."""
        return document.model_copy(update={"topology": self.topology})


@dataclass(frozen=True)
class Rename(EditCommand):
    """Rename the document to ``name``."""

    name: str

    def apply(self, document: PlasmidDocument) -> PlasmidDocument:
        """Return a new document named ``name``."""
        return document.model_copy(update={"name": self.name})
