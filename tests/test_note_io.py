"""Tests for the note repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import note_io


def test_add_and_list_notes_for_integer_and_uuid_subjects(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="42", body="clone 5")
    note_io.add_note(engine, subject_type="annotation", subject_id="ann-123e4567", body="primer note")
    assert [n.body for n in note_io.list_notes(engine, "variant", "42")] == ["clone 5"]
    assert [n.body for n in note_io.list_notes(engine, "annotation", "ann-123e4567")] == ["primer note"]


def test_unknown_subject_type_is_rejected(engine: Engine) -> None:
    with pytest.raises(ValueError, match="subject"):
        note_io.add_note(engine, subject_type="unknown", subject_id="1", body="x")


def test_pinned_notes_come_first(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="normal")
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="pinned", pinned=True)
    assert [n.body for n in note_io.list_notes(engine, "variant", "1")] == ["pinned", "normal"]


def test_archive_hides_note(engine: Engine) -> None:
    note = note_io.add_note(engine, subject_type="variant", subject_id="1", body="x")
    note_io.archive_note(engine, note.id or 0)
    assert note_io.list_notes(engine, "variant", "1") == []
    archived = note_io.list_notes(engine, "variant", "1", include_archived=True)
    assert [n.body for n in archived] == ["x"]
    assert archived[0].archived is True


def test_update_note_only_changes_supplied_fields(engine: Engine) -> None:
    note = note_io.add_note(engine, subject_type="variant", subject_id="1", body="original", tags="a,b", pinned=True)
    updated = note_io.update_note(engine, note.id or 0, body="changed")
    assert updated is not None
    assert updated.body == "changed"
    assert updated.tags == "a,b"
    assert updated.pinned is True
    assert updated.modified_at is not None


def test_int_subject_id_is_stored_as_string(engine: Engine) -> None:
    note = note_io.add_note(engine, subject_type="variant", subject_id=42, body="clone 5")
    assert note.subject_id == "42"
    assert [n.body for n in note_io.list_notes(engine, "variant", "42")] == ["clone 5"]


def test_search_in_body_and_tags(engine: Engine) -> None:
    note_io.add_note(engine, subject_type="variant", subject_id="1", body="sequencing failed", tags="failed,sequencing")
    note_io.add_note(engine, subject_type="variant", subject_id="2", body="expression ok", tags="expression")
    assert [n.subject_id for n in note_io.search_notes(engine, "sequencing")] == ["1"]
    assert [n.subject_id for n in note_io.search_notes(engine, "expression", subject_type="variant")] == ["2"]
