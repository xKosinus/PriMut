"""Tests for the plasmid document model."""

from __future__ import annotations

import pytest
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, Segment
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
