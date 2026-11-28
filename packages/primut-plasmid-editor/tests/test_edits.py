"""Tests for edits and undo."""

from __future__ import annotations

from primut_plasmid_editor.commands.undo import UndoStack
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.edits import (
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


def test_undo_redo_round_trip() -> None:
    stack = UndoStack(_doc())
    original = stack.document
    stack.execute(InsertBases(1, "G"))
    assert stack.document.sequence != original.sequence
    assert stack.can_undo is True
    assert stack.undo().sequence == original.sequence
    assert stack.can_redo is True
    assert stack.redo().sequence != original.sequence
