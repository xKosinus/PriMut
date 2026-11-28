"""
The plasmid document: an immutable, hashable record of one plasmid.

Coordinates are 0-based half-open, relative to ``sequence``. Document methods
never mutate the instance: each edit returns a *new* ``PlasmidDocument``.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from typing import Any, Literal, Self

from pydantic import BaseModel, Field, model_serializer, model_validator

from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation

Topology = Literal["circular", "linear"]

#: Allowed IUPAC DNA characters (degenerate codes included).
IUPAC_DNA = "ACGTRYSWKMBDHVN"

#: Maps the concrete annotation class name (the ``__type__`` tag) to its class.
ANNOTATION_CLASSES: dict[str, type[Annotation]] = {
    "PrimerAnnotation": PrimerAnnotation,
    "CDSAnnotation": CDSAnnotation,
    "Annotation": Annotation,
}


def _validate_sequence(value: str) -> str:
    """Raise ``ValueError`` unless ``value`` contains only IUPAC DNA characters."""
    invalid = set(value) - set(IUPAC_DNA)
    if invalid:
        msg = f"sequence contains invalid characters: {''.join(sorted(invalid))}"
        raise ValueError(msg)
    return value


def _sequence_hash(sequence: str) -> str:
    """Return the SHA-256 hex digest of ``sequence``."""
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _validate_annotation_fits(annotation: Annotation, sequence: str) -> None:
    """Raise ``ValueError`` unless ``annotation`` fits within ``sequence``."""
    if annotation.end > len(sequence):
        msg = f"annotation {annotation.id!r} extends past the sequence (end {annotation.end} > length {len(sequence)})"
        raise ValueError(msg)


class PlasmidDocument(BaseModel):
    """
    An immutable plasmid: an IUPAC DNA sequence with named annotations.

    A document created with ``sequence=""`` is a placeholder (e.g. a
    migration stub) and is marked by an empty ``sequence_hash``; every other
    document carries a non-empty hash of its sequence.
    """

    model_config = {"frozen": True}

    id: str
    name: str
    sequence: str = Field(default="", description="Uppercase IUPAC DNA sequence.")
    topology: Topology = "circular"
    annotations: list[Annotation] = Field(default_factory=list)
    description: str = ""
    source: str = ""
    revision: int = 1
    sequence_hash: str = ""

    @model_validator(mode="before")
    @classmethod
    def _resolve_annotation_types(cls, data: Any) -> Any:  # type: ignore[operator]
        """Dispatch tagged annotation dicts to their concrete class before validation."""
        if isinstance(data, Mapping):
            data = dict(data)
            annotations = data.get("annotations")
            if isinstance(annotations, list):
                data["annotations"] = [cls._annotation_for(annotation) for annotation in annotations]
        return data

    @classmethod
    def _annotation_for(cls, annotation: Any) -> Any:
        """Return the concrete annotation (or a class-tagged dict) for one entry."""
        if isinstance(annotation, Annotation):
            return annotation
        if isinstance(annotation, Mapping):
            annotation = dict(annotation)
            name = annotation.pop("__type__", "Annotation")
            cls_ = ANNOTATION_CLASSES.get(name)
            if cls_ is None:
                msg = f"unknown annotation type {name!r}; expected one of {sorted(ANNOTATION_CLASSES)}"
                raise ValueError(msg)
            return cls_.model_validate(annotation)
        return annotation

    def _to_data(self, annotations: list[Annotation]) -> dict[str, Any]:
        """
        Build a tagged constructor dict for this document with ``annotations``.

        The tag is needed because the ``annotations`` field is typed as the base
        ``Annotation``: without it, round-tripping through ``model_validate``
        would downgrade ``PrimerAnnotation``/``CDSAnnotation`` instances to
        ``Annotation`` and lose their fields.
        """
        return {
            "id": self.id,
            "name": self.name,
            "sequence": self.sequence,
            "topology": self.topology,
            "annotations": [
                {**annotation.model_dump(), "__type__": type(annotation).__name__} for annotation in annotations
            ],
            "description": self.description,
            "source": self.source,
            "revision": self.revision,
            "sequence_hash": self.sequence_hash,
        }

    @model_serializer
    def _serialize(self) -> dict[str, Any]:
        """Serialize the document, tagging annotations with their concrete type."""
        return self._to_data(self.annotations)

    @model_validator(mode="after")
    def _validate_document(self) -> Self:
        """Validate the sequence and keep ``sequence_hash`` in sync with it."""
        if self.sequence:
            _validate_sequence(self.sequence)
            expected = _sequence_hash(self.sequence)
            if self.sequence_hash != expected:
                msg = f"sequence_hash {self.sequence_hash!r} does not match sequence"
                raise ValueError(msg)
        elif self.sequence_hash:
            msg = "placeholder documents (empty sequence) must have an empty sequence_hash"
            raise ValueError(msg)
        for annotation in self.annotations:
            _validate_annotation_fits(annotation, self.sequence)
        return self

    @classmethod
    def from_sequence(
        cls,
        name: str,
        sequence: str,
        *,
        topology: Topology = "circular",
        **kwargs: Any,
    ) -> Self:
        """
        Create a new document from a raw sequence.

        The sequence is uppercased and validated against IUPAC DNA; an empty
        sequence is rejected. Any further ``kwargs`` are forwarded to the
        constructor.
        """
        if not sequence:
            msg = "sequence must not be empty"
            raise ValueError(msg)
        return cls(
            id=name,
            name=name,
            sequence=sequence.upper(),
            topology=topology,
            sequence_hash=_sequence_hash(sequence.upper()),
            **kwargs,
        )

    @property
    def features(self) -> list[Annotation]:
        """Return the general-purpose (``feature``) annotations."""
        return [
            annotation
            for annotation in self.annotations
            if annotation.kind == "feature" and not isinstance(annotation, CDSAnnotation)
        ]

    @property
    def primers(self) -> list[Annotation]:
        """Return the annotations whose kind is ``primer``."""
        return [annotation for annotation in self.annotations if annotation.kind == "primer"]

    @property
    def cds_annotations(self) -> list[CDSAnnotation]:
        """Return the CDS annotations."""
        return [annotation for annotation in self.annotations if isinstance(annotation, CDSAnnotation)]

    @property
    def target_cds(self) -> CDSAnnotation | None:
        """Return the first CDS annotation marked as the target, if any."""
        for annotation in self.cds_annotations:
            if annotation.is_target:
                return annotation
        return None

    def add_annotation(self, annotation: Annotation) -> Self:
        """
        Return a new document with ``annotation`` appended.

        The annotation must fit the sequence and its ID must be unique among
        the existing annotations; otherwise a ``ValueError`` is raised.
        The original document is not modified.
        """
        if any(existing.id == annotation.id for existing in self.annotations):
            msg = f"annotation ID {annotation.id!r} is already in use"
            raise ValueError(msg)
        return self._replace_annotations([*self.annotations, annotation])

    def update_annotation(self, annotation_id: str, changes: Mapping[str, Any]) -> Self:
        """
        Return a new document with the annotation ``annotation_id`` updated.

        Only the fields present in ``changes`` are replaced; the result is
        re-validated against the sequence. Changing ``id`` is allowed only to
        an id not used by another annotation (a unique rename); reusing one
        raises ``ValueError``.
        """
        existing = self.get_annotation(annotation_id)
        if existing is None:
            msg = f"no annotation with ID {annotation_id!r}"
            raise KeyError(msg)
        new_id = changes.get("id", annotation_id)
        if new_id != annotation_id and any(
            annotation.id == new_id for annotation in self.annotations if annotation.id != annotation_id
        ):
            msg = f"annotation ID {new_id!r} is already in use"
            raise ValueError(msg)
        updated = type(existing).model_validate({**existing.model_dump(), **changes})
        return self._replace_annotations(
            [updated if annotation.id == annotation_id else annotation for annotation in self.annotations]
        )

    def delete_annotation(self, annotation_id: str) -> Self:
        """Return a new document without the annotation ``annotation_id``."""
        if self.get_annotation(annotation_id) is None:
            msg = f"no annotation with ID {annotation_id!r}"
            raise KeyError(msg)
        return self._replace_annotations(
            [annotation for annotation in self.annotations if annotation.id != annotation_id]
        )

    def get_annotation(self, annotation_id: str) -> Annotation | None:
        """Return the annotation with ``annotation_id``, or ``None`` if absent."""
        for annotation in self.annotations:
            if annotation.id == annotation_id:
                return annotation
        return None

    def sequence_slice(self, start: int, end: int, *, circular: bool = False) -> str:
        """
        Return the sequence covering ``start .. end - 1``.

        A zero-length selection (``start == end``) returns ``""`` for both
        topologies, including an empty placeholder. With ``circular=True`` a
        wrapping range (``start > end``) may cross the end of the sequence;
        non-wrapping ranges must lie inside the sequence.
        """
        length = len(self.sequence)
        if start == end:
            if start < 0 or start > length:
                msg = f"slice bounds {start}..{end} are out of range for sequence of length {length}"
                raise ValueError(msg)
            return ""
        if start < 0 or start >= length or end < 0 or end > length:
            msg = f"slice bounds {start}..{end} are out of range for sequence of length {length}"
            raise ValueError(msg)
        if start < end:
            return self.sequence[start:end]
        if circular:
            return self.sequence[start:] + self.sequence[:end]
        msg = f"slice {start}..{end} wraps the sequence but circular=True was not given"
        raise ValueError(msg)

    def validate_annotations(self) -> None:
        """Re-check that every annotation fits the sequence; raise ``ValueError`` otherwise."""
        for annotation in self.annotations:
            _validate_annotation_fits(annotation, self.sequence)

    def recompute_hash(self) -> str:
        """
        Return the SHA-256 hash of the sequence, or ``""`` for a placeholder.

        This is a pure function: it never mutates the document (the document is
        frozen) and does not alter the stored ``sequence_hash`` field.
        """
        return _sequence_hash(self.sequence) if self.sequence else ""

    def _replace_annotations(self, annotations: list[Annotation]) -> Self:
        """
        Return a copy of this document with ``annotations`` substituted.

        Uses the tagged dict so concrete annotation types survive the
        ``model_validate`` round trip.
        """
        return type(self).model_validate(self._to_data(annotations))
