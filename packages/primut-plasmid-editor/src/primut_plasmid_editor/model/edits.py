"""
Edit commands for the plasmid editor.

Each command is an immutable value object describing one edit and implements
``apply(document) -> PlasmidDocument``: it never mutates the input document and
returns a new one. Sequence edits keep annotation segments consistent with the
sequence: ``InsertBases`` shifts segments after the insertion point and extends
segments spanning it; ``DeleteRange`` trims partially overlapping segments to
their left part (original coordinates), shifts segments entirely after the
deletion left by the deleted length, and drops annotations left without any
segment; ``ReplaceRange`` composes a delete followed by an insert and returns
one new document.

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
    ``PrimerAnnotation``/``CDSAnnotation`` fields survive the edit. For a
    ``PrimerAnnotation`` the contiguous ``binding_site`` is kept in sync with
    the first (and only) surviving segment, and the primer sequence is
    padded or truncated with ``N`` bases so the length invariant holds.
    """
    data = annotation.model_dump()
    data["segments"] = [segment.model_dump() for segment in segments]
    if isinstance(annotation, PrimerAnnotation) and segments:
        binding_site = segments[0]
        data["binding_site"] = binding_site.model_dump()
        site_len = binding_site.length()
        primer_seq = annotation.sequence
        if len(primer_seq) < site_len:
            primer_seq = primer_seq + "N" * (site_len - len(primer_seq))
        elif len(primer_seq) > site_len:
            primer_seq = primer_seq[:site_len]
        data["sequence"] = primer_seq
    return type(annotation).model_validate(data)


def _insert_annotations(document: PlasmidDocument, position: int, count: int) -> list[Annotation]:
    """Return the document's annotations after an insertion of ``count`` bases at ``position``."""
    return [
        _rebuild_annotation(
            annotation, [_insert_into_segment(segment, position, count) for segment in annotation.segments]
        )
        for annotation in document.annotations
    ]


def _delete_from_segment(segment: Segment, del_start: int, del_end: int) -> Segment | None:
    """Return ``segment`` adjusted for deleting ``del_start .. del_end - 1``, or ``None`` if fully covered."""
    if del_end <= segment.start:
        # Entirely after the deleted range: shift left by the deleted length.
        return segment.shift(del_start - del_end)
    if del_start >= segment.end:
        # Entirely before the deleted range: unchanged.
        return segment
    # Overlaps: trim at the deletion bounds and keep the left part at its
    # original coordinates (the right part is covered by the deletion).
    new_end = min(segment.end, del_start)
    if new_end <= segment.start:
        return None
    return Segment(start=segment.start, end=new_end)


def _delete_annotations(document: PlasmidDocument, start: int, end: int) -> list[Annotation]:
    """Return the document's annotations after deleting ``start .. end - 1``."""
    result: list[Annotation] = []
    for annotation in document.annotations:
        segments = [
            segment
            for segment in (_delete_from_segment(segment, start, end) for segment in annotation.segments)
            if segment is not None
        ]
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
