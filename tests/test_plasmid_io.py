"""Tests for the plasmid/CDS repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io
from primut.io.db import Variant, get_session

EMPTY_HASH = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"


def plasmid_id(plasmid: object) -> int:
    """Return the plasmid's database id (never ``None`` in these tests)."""
    assert plasmid.id is not None
    return plasmid.id


def _add_variant_with_plasmid(engine: Engine, label: str, plasmid_id: int | None) -> Variant:
    """
    Insert a variant row with an explicit plasmid reference (v2 style).

    The full v2 ``variant_io`` repository (Task 5) does not exist yet, so the
    brief's ``variant_io.add_variant(engine, "V1", "K2N", plasmid_id=...)`` call
    is emulated with a direct model insert, which exercises the same
    ``Variant.plasmid_id`` column that ``is_referenced`` must see.
    """
    with get_session(engine) as session:
        variant = Variant(label=label, mutations="K2N", plasmid_id=plasmid_id)
        session.add(variant)
        session.flush()
        return variant


def test_create_and_get_plasmid(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG", topology="circular", source="test")
    assert plasmid.id is not None
    assert plasmid.sequence_hash == plasmid_io.sequence_hash("ATGAAATAG")
    assert plasmid_io.get_plasmid(engine, plasmid.id or 0) == plasmid
    assert plasmid_io.get_plasmid_by_hash(engine, plasmid.sequence_hash) == plasmid


def test_sequence_hash_is_case_insensitive(engine: Engine) -> None:
    assert plasmid_io.sequence_hash("atgaaa") == plasmid_io.sequence_hash("ATGAAA")


def test_create_revision_copies_and_links(engine: Engine) -> None:
    original = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA", annotations_json="[]")
    revision = plasmid_io.create_revision(engine, original.id or 0, sequence="ATGAAATAG")
    assert revision.id != original.id
    assert revision.revision == original.revision + 1
    assert revision.parent_plasmid_id == original.id
    assert revision.sequence == "ATGAAATAG"
    assert plasmid_io.get_plasmid(engine, original.id or 0).sequence == "ATGAAA"


def test_referenced_plasmid_cannot_be_deleted(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    _add_variant_with_plasmid(engine, "V1", plasmid.id)
    assert plasmid_io.is_referenced(engine, plasmid.id or 0) is True
    with pytest.raises(ValueError, match="referenced"):
        plasmid_io.delete_plasmid(engine, plasmid.id or 0)


def test_unreferenced_plasmid_can_be_deleted(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    assert plasmid_io.delete_plasmid(engine, plasmid.id or 0) is True
    assert plasmid_io.get_plasmid(engine, plasmid.id or 0) is None


def test_cds_target_and_deactivation(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    first = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds1", start=0, end=9, is_target=True)
    second = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds2", start=0, end=6)
    assert plasmid_io.get_target_cds(engine, plasmid.id or 0) == first  # type: ignore[comparison-overlap]
    # NOTE: the brief's `set_target_cds(...) == second` cannot pass because
    # `second` is a stale in-memory object (is_target=False) while the returned
    # row has is_target=True; SQLModel.__eq__ compares full __dict__ including
    # is_target.  Compare against the re-fetched row instead.
    new_target = plasmid_io.set_target_cds(engine, plasmid.id or 0, second.id or 0)
    assert new_target is not None and new_target.id == second.id
    assert plasmid_io.get_target_cds(engine, plasmid.id or 0) == new_target  # type: ignore[comparison-overlap]
    assert plasmid_io.deactivate_cds(engine, first.id or 0).is_active is False


def test_cds_coordinates_are_validated(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    with pytest.raises(ValueError, match="coordinates"):
        plasmid_io.add_cds(engine, plasmid.id or 0, name="bad", start=4, end=99)


def test_empty_sequence_hash_is_sha256_of_empty(engine: Engine) -> None:
    assert plasmid_io.sequence_hash("") == EMPTY_HASH


def test_create_plasmid_rejects_empty_name(engine: Engine) -> None:
    with pytest.raises(ValueError, match="name"):
        plasmid_io.create_plasmid(engine, name="", sequence="ATGAAA")


def test_create_plasmid_rejects_invalid_topology(engine: Engine) -> None:
    with pytest.raises(ValueError, match="topology"):
        plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA", topology="weird")


def test_list_plasmids_filters_by_query(engine: Engine) -> None:
    plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    plasmid_io.create_plasmid(engine, name="pUC", sequence="ATGAAATAG")
    assert len(plasmid_io.list_plasmids(engine)) == 2
    assert [p.name for p in plasmid_io.list_plasmids(engine, query="pet")] == ["pET"]
    assert plasmid_io.list_plasmids(engine, query="nomatch") == []


def test_get_plasmid_by_hash_is_case_insensitive(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="atgaaa")
    assert plasmid_io.get_plasmid_by_hash(engine, plasmid.sequence_hash) == plasmid
    assert plasmid_io.get_plasmid_by_hash(engine, plasmid_io.sequence_hash("ATGAAA")) == plasmid
    assert plasmid_io.get_plasmid_by_hash(engine, EMPTY_HASH) is None


def test_revision_keeps_unchanged_field_hash(engine: Engine) -> None:
    original = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA", source="lab")
    revision = plasmid_io.create_revision(engine, original.id or 0, annotations_json="[1]")
    assert revision.sequence == original.sequence
    assert revision.sequence_hash == original.sequence_hash
    assert revision.annotations_json == "[1]"
    assert revision.topology == original.topology
    assert revision.source == "lab"


def test_create_revision_recomputes_hash_on_sequence_change(engine: Engine) -> None:
    original = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    revision = plasmid_io.create_revision(engine, original.id or 0, sequence="atgaatag")
    assert revision.sequence_hash == plasmid_io.sequence_hash("ATGAATAG")
    assert revision.sequence_hash != original.sequence_hash


def test_update_plasmid_metadata(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA", description="old")
    updated = plasmid_io.update_plasmid_metadata(engine, plasmid.id or 0, name="pET2", description="new")
    assert updated is not None
    assert updated.name == "pET2"
    assert updated.description == "new"
    assert plasmid_io.update_plasmid_metadata(engine, 99999) is None


def test_plasmid_with_cds_cannot_be_deleted(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    plasmid_io.add_cds(engine, plasmid.id or 0, name="cds1", start=0, end=9)
    with pytest.raises(ValueError, match="referenced"):
        plasmid_io.delete_plasmid(engine, plasmid.id or 0)
    assert plasmid_io.get_plasmid(engine, plasmid.id or 0) is not None


def test_plasmid_referenced_by_plan_cannot_be_deleted(engine: Engine) -> None:
    from primut.io.db import MutagenesisPlan

    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds1", start=0, end=9)
    with get_session(engine) as session:
        session.add(MutagenesisPlan(name="plan", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0))
    assert plasmid_io.is_referenced(engine, plasmid.id or 0) is True
    with pytest.raises(ValueError, match="referenced"):
        plasmid_io.delete_plasmid(engine, plasmid.id or 0)


def test_delete_missing_plasmid_returns_false(engine: Engine) -> None:
    assert plasmid_io.delete_plasmid(engine, 99999) is False


def test_set_target_cds_foreign_plasmid_returns_none(engine: Engine) -> None:
    first = plasmid_io.create_plasmid(engine, name="pA", sequence="ATGAAATAG")
    other = plasmid_io.create_plasmid(engine, name="pB", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, other.id or 0, name="cds", start=0, end=9)
    assert plasmid_io.set_target_cds(engine, first.id or 0, cds.id or 0) is None
    assert plasmid_io.set_target_cds(engine, first.id or 0, 99999) is None
    with get_session(engine) as session:
        row = session.get(type(cds), cds.id or 0)
        assert row is not None and row.is_target is False


def test_add_cds_rejects_invalid_coordinates(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    with pytest.raises(ValueError, match="coordinates"):
        plasmid_io.add_cds(engine, plasmid.id or 0, name="neg", start=-1, end=3)
    with pytest.raises(ValueError, match="coordinates"):
        plasmid_io.add_cds(engine, plasmid.id or 0, name="equal", start=3, end=3)


def test_cds_fields_and_listing(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds1", start=3, end=9, strand=-1, frame=1, protein="MKL")
    assert cds.plasmid_id == plasmid_id(plasmid)
    assert (cds.start, cds.end, cds.strand, cds.frame) == (3, 9, -1, 1)
    assert cds.protein == "MKL"
    assert cds.is_active is True
    assert plasmid_io.list_cds(engine, plasmid.id or 0) == [cds]
    assert plasmid_io.list_cds(engine, 99999) == []


def test_deactivate_missing_cds_returns_none(engine: Engine) -> None:
    assert plasmid_io.deactivate_cds(engine, 99999) is None
