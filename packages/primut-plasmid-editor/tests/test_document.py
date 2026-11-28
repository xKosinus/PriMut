"""Tests for the plasmid document model."""

from __future__ import annotations

import hashlib

import pytest
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from pydantic import ValidationError


def _doc() -> PlasmidDocument:
    return PlasmidDocument.from_sequence("pET", "ATGAAATAG", topology="circular")


def test_from_sequence_normalizes_and_hashes() -> None:
    doc = _doc()
    assert doc.sequence == "ATGAAATAG"
    assert doc.sequence_hash
    assert doc.sequence_hash == _doc().sequence_hash
    assert doc.topology == "circular"


def test_invalid_sequence_is_rejected() -> None:
    with pytest.raises(ValidationError):
        PlasmidDocument.from_sequence("bad", "ATG-XX")


def test_from_sequence_rejects_empty_sequence_explicitly() -> None:
    with pytest.raises(ValueError, match="empty"):
        PlasmidDocument.from_sequence("p", "")


def test_add_update_delete_annotation_returns_new_document() -> None:
    doc = _doc()
    annotation = Annotation(id="f1", name="GFP", kind="feature", segments=[Segment(0, 9)])
    updated = doc.add_annotation(annotation)
    assert doc.annotations == []
    assert updated.get_annotation("f1") is not None
    renamed = updated.update_annotation("f1", {"name": "GFP2"})
    assert renamed.get_annotation("f1").name == "GFP2"  # type: ignore[union-attr]
    removed = renamed.delete_annotation("f1")
    assert removed.get_annotation("f1") is None


def test_annotations_must_fit_the_sequence() -> None:
    with pytest.raises(ValidationError):
        _doc().add_annotation(Annotation(id="bad", name="bad", kind="feature", segments=[Segment(0, 20)]))


def test_properties_and_target_cds() -> None:
    doc = _doc().add_annotation(
        CDSAnnotation(
            id="c1",
            name="cds",
            segments=[Segment(0, 9)],
            protein="MK*",
            is_target=True,  # type: ignore[call-arg]
        )
    )
    assert len(doc.cds_annotations) == 1
    assert doc.target_cds is not None
    assert doc.target_cds.id == "c1"


def test_sequence_slice_circular_wraps() -> None:
    doc = _doc()
    assert doc.sequence_slice(7, 2, circular=True) == "AGAT"
    assert doc.sequence_slice(0, 3) == "ATG"


def test_recompute_hash_is_pure_and_matches_sequence() -> None:
    doc = _doc()
    assert doc.recompute_hash() == hashlib.sha256(b"ATGAAATAG").hexdigest()
    assert doc.recompute_hash() == doc.sequence_hash
    # calling it must not mutate the stored hash
    assert doc.sequence_hash == _doc().sequence_hash


def test_sequence_slice_zero_length_returns_empty() -> None:
    doc = _doc()
    assert doc.sequence_slice(0, 0) == ""
    assert doc.sequence_slice(3, 3) == ""
    assert doc.sequence_slice(0, 0, circular=True) == ""
    assert doc.sequence_slice(3, 3, circular=True) == ""
    # a zero-length selection at the end boundary is allowed
    assert doc.sequence_slice(9, 9) == ""


def test_sequence_slice_zero_length_on_empty_placeholder() -> None:
    placeholder = PlasmidDocument(id="stub", name="stub")
    assert placeholder.sequence_slice(0, 0) == ""
    assert placeholder.sequence_slice(0, 0, circular=True) == ""


def test_json_round_trip_preserves_concrete_annotation_types() -> None:
    doc = (
        _doc()
        .add_annotation(PrimerAnnotation(id="p1", name="fwd", sequence="ATG", binding_site=Segment(0, 3)))  # type: ignore[call-arg]
        .add_annotation(
            CDSAnnotation(
                id="c1",
                name="cds",
                segments=[Segment(0, 9)],
                protein="MK*",
                is_target=True,  # type: ignore[call-arg]
            )
        )
    )
    restored = PlasmidDocument.model_validate_json(doc.model_dump_json())

    primer = restored.get_annotation("p1")
    cds = restored.get_annotation("c1")
    assert isinstance(primer, PrimerAnnotation)
    assert isinstance(cds, CDSAnnotation)
    assert cds.is_target is True  # type: ignore[union-attr]
    assert cds.protein == "MK*"  # type: ignore[union-attr]
    assert restored.revision == doc.revision
    assert restored.sequence_hash == doc.sequence_hash
    assert restored == doc


def test_unknown_annotation_type_tag_is_rejected() -> None:
    doc = _doc()
    data = doc._to_data(doc.annotations)
    data["annotations"] = [
        {"id": "x", "name": "x", "segments": [{"start": 0, "end": 3}], "__type__": "NotARealAnnotation"}
    ]
    with pytest.raises(ValueError, match="unknown annotation type 'NotARealAnnotation'"):
        PlasmidDocument.model_validate(data)


def test_update_annotation_unique_rename_is_allowed() -> None:
    doc = _doc().add_annotation(Annotation(id="f1", name="a", kind="feature", segments=[Segment(0, 3)]))
    renamed = doc.update_annotation("f1", {"id": "f1-renamed"})
    assert renamed.get_annotation("f1-renamed") is not None
    assert renamed.get_annotation("f1") is None


def test_update_annotation_rejects_duplicate_id() -> None:
    doc = (
        _doc()
        .add_annotation(Annotation(id="f1", name="a", kind="feature", segments=[Segment(0, 3)]))
        .add_annotation(Annotation(id="f2", name="b", kind="feature", segments=[Segment(3, 6)]))
    )
    with pytest.raises(ValueError, match="annotation ID 'f2' is already in use"):
        doc.update_annotation("f1", {"id": "f2"})
    # A non-id change on the same annotation still works.
    assert doc.update_annotation("f1", {"name": "c"}).get_annotation("f1").name == "c"  # type: ignore[union-attr]
