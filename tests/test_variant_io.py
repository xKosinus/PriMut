"""Tests for the v2 variant repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io, variant_io
from primut.io.db import Plasmid


def test_canonical_mutations_sorts_by_position() -> None:
    assert variant_io.canonical_mutations("N123G,L58A,K2N") == "K2N,L58A,N123G"
    assert variant_io.canonical_mutations(["N123G", "K2N"]) == "K2N,N123G"
    assert variant_io.canonical_mutations("") == ""


def test_add_variant_without_plasmid_uses_imported_placeholder(engine: Engine) -> None:
    variant = variant_io.add_variant(engine, "V1", "K2N")
    assert variant.plasmid_id is not None
    from primut.io.db import get_session

    with get_session(engine) as session:
        imported = session.get(Plasmid, variant.plasmid_id)
        assert imported is not None
        assert imported.name == "Imported constructs"


def test_add_variant_with_explicit_plasmid(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id, status="achieved")
    assert variant.plasmid_id == plasmid.id
    assert variant.status == "achieved"


def test_search_filters(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant_io.add_variant(engine, "3FCR-01", "K2N", plasmid_id=plasmid.id, status="achieved")
    variant_io.add_variant(engine, "3FCR-02", "K2N,L58A", plasmid_id=plasmid.id, status="planned")
    variant_io.add_variant(engine, "other-01", "K2N", plasmid_id=plasmid.id, status="achieved")
    assert [v.label for v in variant_io.search_variants(engine, "3FCR", status="achieved")] == ["3FCR-01"]
    assert [v.label for v in variant_io.search_variants(engine, "", mutation_count=2)] == ["3FCR-02"]


def test_delete_referenced_variant_is_blocked(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    from primut.io.db import CodingSequence, MutagenesisPlan, PlanTarget, get_session

    with get_session(engine) as session:
        cds = CodingSequence(plasmid_id=plasmid.id or 0, name="cds", start=0, end=6)
        session.add(cds)
        session.flush()
        plan = MutagenesisPlan(name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
        session.add(plan)
        session.flush()
        session.add(PlanTarget(plan_id=plan.id or 0, variant_id=variant.id or 0))
    with pytest.raises(ValueError, match="referenced"):
        variant_io.delete_variants(engine, ["V1"])


def test_archive_variant(engine: Engine) -> None:
    variant_io.add_variant(engine, "V1", "K2N")
    assert variant_io.archive_variants(engine, ["V1"]) == 1
    assert variant_io.get_variant(engine, "V1").status == "abandoned"  # type: ignore[union-attr]


def test_databank_wrapper_still_works(engine: Engine) -> None:
    from primut.io import databank_io

    databank_io.add_variant(engine, "legacy", "K2N")
    assert databank_io.load_databank(engine)["legacy"] == "K2N"
    assert databank_io.get_variant(engine, "legacy") is not None
