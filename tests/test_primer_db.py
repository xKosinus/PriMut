"""Tests for the primer library repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import primer_db


def test_add_get_list_update_delete(engine: Engine) -> None:
    primer = primer_db.add_primer(engine, name="fwd", sequence="ATGAAATAG", tm=60.0, gc=33.3)
    assert primer.id is not None
    assert primer_db.get_primer(engine, primer.id or 0) == primer
    assert [p.name for p in primer_db.list_primers(engine, "fwd")] == ["fwd"]
    updated = primer_db.update_primer(engine, primer.id or 0, name="fwd2", tm=61.0)
    assert updated is not None and updated.name == "fwd2" and updated.tm == 61.0
    assert primer_db.delete_primer(engine, primer.id or 0) is True
    assert primer_db.get_primer(engine, primer.id or 0) is None


def test_add_primer_validates_name_and_sequence(engine: Engine) -> None:
    with pytest.raises(ValueError, match="name"):
        primer_db.add_primer(engine, name="  ", sequence="ATG")
    with pytest.raises(ValueError, match="sequence"):
        primer_db.add_primer(engine, name="fwd", sequence="")


def test_add_primer_normalizes_sequence(engine: Engine) -> None:
    primer = primer_db.add_primer(engine, name="fwd", sequence="  atgaaatag  ")
    assert primer.sequence == "ATGAAATAG"
    assert primer.source == "manual"
    assert primer.notes == ""


def test_list_primers_filters_name_and_sequence(engine: Engine) -> None:
    primer_db.add_primer(engine, name="forward_a", sequence="ATGAAATAG")
    primer_db.add_primer(engine, name="reverse_b", sequence="CTTAAAATT")
    assert [p.name for p in primer_db.list_primers(engine)] == ["forward_a", "reverse_b"]
    assert [p.name for p in primer_db.list_primers(engine, "FORWARD")] == ["forward_a"]
    assert [p.name for p in primer_db.list_primers(engine, "aaa")] == ["forward_a", "reverse_b"]
    assert primer_db.list_primers(engine, "zzz") == []


def test_update_primer_uppercases_sequence_and_sets_modified(engine: Engine) -> None:
    primer = primer_db.add_primer(engine, name="fwd", sequence="ATGAAATAG", notes="old")
    updated = primer_db.update_primer(engine, primer.id or 0, sequence="atgaaaata", notes="new")
    assert updated is not None
    assert updated.sequence == "ATGAAAATA"
    assert updated.notes == "new"
    assert updated.modified_at is not None
    assert updated.tm is None


def test_update_primer_missing_returns_none(engine: Engine) -> None:
    assert primer_db.update_primer(engine, 9999, name="x") is None


def test_delete_primer_missing_returns_false(engine: Engine) -> None:
    assert primer_db.delete_primer(engine, 9999) is False
