"""Tests for edits and undo."""

from __future__ import annotations

from primut_plasmid_editor.commands.undo import UndoStack
from primut_plasmid_editor.model.annotations import Annotation, PrimerAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.edits import (
    AddAnnotations,
    DeleteRange,
    InsertBases,
    ReplaceRange,
)
from primut_plasmid_editor.model.selection import Selection


def _doc() -> PlasmidDocument:
    return PlasmidDocument.from_sequence("p", "ATGAAATAG")


def test_selection_normalizes() -> None:
    assert Selection(5, 2).normalized(10) == (2, 5)
    assert Selection(8, 2).normalized(10, circular=True) == (8, 12)


def _primer() -> PrimerAnnotation:
    return PrimerAnnotation(id="pr", name="pr", sequence="ATG", segments=[Segment(4, 7)], binding_site=Segment(4, 7))


def test_insert_shifts_annotations() -> None:
    doc = _doc().add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(5, 9)]))
    result = InsertBases(2, "CCC").apply(doc)
    assert result.sequence == "ATCCCGAAATAG"
    assert result.get_annotation("f").segments[0].start == 8  # type: ignore[union-attr]


def test_delete_trims_and_drops_annotations() -> None:
    doc = _doc().add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 6)]))
    result = DeleteRange(4, 8).apply(doc)
    assert result.sequence == "ATGAG"
    assert result.get_annotation("f").segments[0].end == 4  # type: ignore[union-attr]
    dropped = DeleteRange(0, 9).apply(result)
    assert dropped.get_annotation("f") is None


def test_replace_is_delete_plus_insert() -> None:
    doc = _doc()
    result = ReplaceRange(3, 6, "CCC").apply(doc)
    assert result.sequence == "ATGCCCTAG"


def test_add_annotations_applies_as_one_step() -> None:
    batch = [
        Annotation(id="a", name="a", segments=[Segment(1, 4)]),
        Annotation(id="b", name="b", segments=[Segment(5, 8)]),
    ]
    stack = UndoStack(_doc())
    stack.execute(AddAnnotations(batch))
    assert {a.id for a in stack.document.annotations} == {"a", "b"}
    assert stack.undo().annotations == []
    # A duplicate id inside the batch must fail atomically.
    stack = UndoStack(_doc())
    duplicate = [
        Annotation(id="a", name="a", segments=[Segment(1, 4)]),
        Annotation(id="a", name="b", segments=[Segment(5, 8)]),
    ]
    try:
        stack.execute(AddAnnotations(duplicate))
    except ValueError:
        pass
    assert stack.document.annotations == []


def test_undo_redo_round_trip() -> None:
    stack = UndoStack(_doc())
    original = stack.document
    stack.execute(InsertBases(1, "G"))
    assert stack.document.sequence != original.sequence
    assert stack.can_undo is True
    assert stack.undo().sequence == original.sequence
    assert stack.can_redo is True
    assert stack.redo().sequence != original.sequence


def test_delete_splits_spanning_segment() -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAGAAATAG").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 10)])
    )
    result = DeleteRange(5, 7).apply(doc)
    assert result.sequence == "ATGAAAGAAATAG"
    # Left [2,5) and right [5,8) are adjacent after the shift, so they coalesce
    # to a single segment [2,8) preserving the original 8-base coverage.
    assert [
        (segment.start, segment.end)
        for segment in result.get_annotation("f").segments  # type: ignore[union-attr]
    ] == [(2, 8)]


def test_primer_insertion_before_binding_site_shifts() -> None:
    doc = _doc().add_annotation(_primer())
    result = InsertBases(1, "G").apply(doc)
    primer = result.get_annotation("pr")
    assert isinstance(primer, PrimerAnnotation)
    assert primer.binding_site == Segment(5, 8)
    assert primer.sequence == "ATG"


def test_primer_insertion_inside_binding_site_drops() -> None:
    doc = _doc().add_annotation(_primer())
    result = InsertBases(5, "G").apply(doc)
    assert result.get_annotation("pr") is None


def test_primer_deletion_overlapping_binding_site_drops() -> None:
    doc = _doc().add_annotation(_primer())
    result = DeleteRange(3, 5).apply(doc)
    assert result.get_annotation("pr") is None


def test_primer_deletion_before_binding_site_shifts() -> None:
    doc = _doc().add_annotation(_primer())
    result = DeleteRange(0, 2).apply(doc)
    primer = result.get_annotation("pr")
    assert isinstance(primer, PrimerAnnotation)
    assert primer.binding_site == Segment(2, 5)
    assert primer.sequence == "ATG"


def test_delete_multi_segment_gap_coalesces() -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAGAAATAG").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 5), Segment(6, 10)])
    )
    result = DeleteRange(4, 7).apply(doc)
    assert result.sequence == "ATGAAGAAATAG"
    # Segment [2,5) loses [4,5) -> [2,4); segment [6,10) is entirely after the
    # delete and shifts left by 3 -> [3,7). The survivors [2,4) and [3,7) are
    # adjacent/overlapping after the shift and coalesce to [2,7).
    assert [
        (segment.start, segment.end)
        for segment in result.get_annotation("f").segments  # type: ignore[union-attr]
    ] == [(2, 7)]


def test_zero_length_insert_leaves_document_unchanged() -> None:
    doc = _doc().add_annotation(_primer())
    result = InsertBases(4, "").apply(doc)
    assert result is doc
    assert result.get_annotation("pr") is doc.get_annotation("pr")


def test_insert_at_primer_left_edge_shifts() -> None:
    doc = _doc().add_annotation(_primer())
    result = InsertBases(4, "G").apply(doc)
    primer = result.get_annotation("pr")
    assert isinstance(primer, PrimerAnnotation)
    assert primer.binding_site == Segment(5, 8)
    assert primer.sequence == "ATG"


def test_insert_at_primer_right_edge_unchanged() -> None:
    doc = _doc().add_annotation(_primer())
    result = InsertBases(7, "G").apply(doc)
    primer = result.get_annotation("pr")
    assert isinstance(primer, PrimerAnnotation)
    assert primer.binding_site == Segment(4, 7)
    assert primer.sequence == "ATG"


def test_replace_across_a_join_rebuilds_multi_segment_annotation() -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAGAAATAG").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 5), Segment(8, 12)])
    )
    # Replace across the gap [5,8): both parts survive [2,5) and [6,9), become
    # adjacent after the right part shifts left by 3 (5 bases in, 2 out), and
    # coalesce into the single segment [2,9) covering the original 7 bp.
    result = ReplaceRange(4, 9, "GG").apply(doc)
    assert result.sequence == "ATGAGGAAATAG"
    annotation = result.get_annotation("f")
    assert annotation is not None
    assert [(segment.start, segment.end) for segment in annotation.segments] == [(2, 9)]


def test_undo_after_replace_restores_annotations() -> None:
    doc = (
        PlasmidDocument.from_sequence("p", "ATGAAATAGAAATAG")
        .add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(2, 6)]))
        .add_annotation(_primer())
    )
    stack = UndoStack(doc)
    stack.execute(ReplaceRange(3, 5, "TTT"))
    assert stack.document.sequence != doc.sequence
    restored = stack.undo()
    assert restored.sequence == doc.sequence
    assert restored.annotations == doc.annotations
    assert restored.get_annotation("f").segments == [Segment(2, 6)]  # type: ignore[union-attr]
    primer = restored.get_annotation("pr")
    assert isinstance(primer, PrimerAnnotation)
    assert primer.binding_site == Segment(4, 7)
