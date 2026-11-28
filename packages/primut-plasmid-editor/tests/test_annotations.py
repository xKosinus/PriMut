"""Tests for the annotation value objects."""

from __future__ import annotations

import pytest
from primut_plasmid_editor.model.annotations import (
    Annotation,
    CDSAnnotation,
    PrimerAnnotation,
    Segment,
)
from pydantic import ValidationError


def test_segment_geometry_and_shift() -> None:
    segment = Segment(start=10, end=20)
    assert segment.length() == 10
    assert segment.contains(10) is True
    assert segment.contains(20) is False
    assert segment.overlaps(Segment(start=19, end=25)) is True
    assert segment.shift(5) == Segment(start=15, end=25)


def test_segment_rejects_empty_or_negative() -> None:
    with pytest.raises(ValidationError):
        Segment(start=5, end=5)
    with pytest.raises(ValidationError):
        Segment(start=-1, end=5)


def test_segment_requires_both_bounds() -> None:
    with pytest.raises(TypeError):
        Segment()
    with pytest.raises(TypeError):
        Segment(end=5)
    with pytest.raises(TypeError):
        Segment(start=5)
    segment = Segment(start=5, end=10)
    assert (segment.start, segment.end) == (5, 10)


def test_annotation_derives_start_and_end() -> None:
    annotation = Annotation(
        id="f1",
        name="GFP",
        kind="feature",
        segments=[Segment(start=10, end=20), Segment(start=30, end=35)],
        strand=-1,
    )
    assert annotation.start == 10
    assert annotation.end == 35
    assert annotation.length == 15
    assert annotation.is_multi_segment is True


def test_annotation_requires_ordered_non_overlapping_segments() -> None:
    with pytest.raises(ValidationError):
        Annotation(id="bad", name="bad", kind="feature", segments=[Segment(10, 20), Segment(5, 8)])


def test_primer_requires_matching_binding_site_length() -> None:
    with pytest.raises(ValidationError):
        PrimerAnnotation(  # type: ignore[call-arg]
            id="p1",
            name="fwd",
            sequence="ATGC",
            binding_site=Segment(start=0, end=6),
        )
    primer = PrimerAnnotation(  # type: ignore[call-arg]
        id="p1",
        name="fwd",
        sequence="ATGC",
        binding_site=Segment(start=0, end=4),
    )
    assert primer.kind == "primer"


def test_cds_fields() -> None:
    cds = CDSAnnotation(
        id="c1",
        name="3FCR",
        segments=[Segment(start=0, end=9)],
        frame=0,
        protein="MK*",
        start_codon="ATG",
        stop_codon="TAA",
    )
    assert cds.kind == "cds"
    assert cds.protein == "MK*"


def test_annotation_model_dump_includes_segments_and_round_trips() -> None:
    annotation = Annotation(
        id="f1",
        name="GFP",
        kind="feature",
        segments=[Segment(start=10, end=20), Segment(start=30, end=35)],
        strand=-1,
    )
    dumped = annotation.model_dump()
    assert dumped["segments"] == [
        {"start": 10, "end": 20},
        {"start": 30, "end": 35},
    ]
    assert Annotation.model_validate(dumped) == annotation


def test_primer_model_dump_includes_segments_and_round_trips() -> None:
    primer = PrimerAnnotation(  # type: ignore[call-arg]
        id="p1",
        name="fwd",
        sequence="ATGC",
        binding_site=Segment(start=0, end=4),
        tm=60.0,
        gc=0.75,
    )
    dumped = primer.model_dump()
    assert dumped["segments"] == [{"start": 0, "end": 4}]
    assert dumped["segments"] == [dumped["binding_site"]]
    assert dumped["kind"] == "primer"
    assert PrimerAnnotation.model_validate(dumped) == primer


def test_cds_model_dump_includes_segments_and_round_trips() -> None:
    cds = CDSAnnotation(
        id="c1",
        name="3FCR",
        segments=[Segment(start=0, end=9)],
        frame=0,
        protein="MK*",
        start_codon="ATG",
        stop_codon="TAA",
    )
    dumped = cds.model_dump()
    assert dumped["segments"] == [{"start": 0, "end": 9}]
    assert dumped["kind"] == "cds"
    assert CDSAnnotation.model_validate(dumped) == cds


def test_primer_defaults_kind_and_rejects_contradictory() -> None:
    primer = PrimerAnnotation(id="p1", name="fwd", sequence="ATGC", binding_site=Segment(start=0, end=4))  # type: ignore[call-arg]
    assert primer.kind == "primer"
    with pytest.raises(ValidationError):
        PrimerAnnotation(  # type: ignore[call-arg]
            id="p1",
            name="fwd",
            kind="cds",
            sequence="ATGC",
            binding_site=Segment(start=0, end=4),
        )


def test_cds_defaults_kind_and_rejects_contradictory() -> None:
    cds = CDSAnnotation(id="c1", name="3FCR", segments=[Segment(start=0, end=9)])
    assert cds.kind == "cds"
    with pytest.raises(ValidationError):
        CDSAnnotation(id="c1", name="3FCR", kind="primer", segments=[Segment(start=0, end=9)])
