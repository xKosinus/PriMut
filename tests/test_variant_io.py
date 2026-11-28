"""Tests for the v2 variant repository."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plasmid_io, variant_io
from primut.io.db import Plasmid, get_session


def test_canonical_mutations_sorts_by_position() -> None:
    assert variant_io.canonical_mutations("N123G,L58A,K2N") == "K2N,L58A,N123G"
    assert variant_io.canonical_mutations(["N123G", "K2N"]) == "K2N,N123G"
    assert variant_io.canonical_mutations("") == ""


def test_canonical_mutations_dedupes() -> None:
    # K2N has position 2, L58A has position 58; K2N sorts first.
    assert variant_io.canonical_mutations("K2N,K2N,L58A") == "K2N,L58A"
    assert variant_io.canonical_mutations(["K2N", "K2N"]) == "K2N"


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


def _add_plan_with_cds(engine: Engine, plasmid: Plasmid) -> tuple[int, int]:
    """Create a plan and target CDS, returning ``(plan_id, cds_id)``."""
    from primut.io.db import CodingSequence, MutagenesisPlan

    with get_session(engine) as session:
        cds = CodingSequence(plasmid_id=plasmid.id or 0, name="cds", start=0, end=6)
        session.add(cds)
        session.flush()
        plan = MutagenesisPlan(name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
        session.add(plan)
        session.flush()
        return plan.id or 0, cds.id or 0


@pytest.mark.parametrize(
    "refer",
    [
        "plan_step_parent",
        "plan_step_child",
        "plan_target",
        "plan_fork",
        "amendment_restart",
        "unreferenced",
    ],
)
def test_delete_reference_guard(engine: Engine, refer: str) -> None:
    from primut.io.db import (
        Amendment,
        MutagenesisPlan,
        PlanStep,
        PlanTarget,
        PlanVersion,
    )

    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAA")
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    variant_id = variant.id or 0
    plan_id, cds_id = _add_plan_with_cds(engine, plasmid)
    if refer != "unreferenced":
        with get_session(engine) as session:
            if refer in ("plan_step_parent", "plan_step_child"):
                version = PlanVersion(plan_id=plan_id, version=1)
                session.add(version)
                session.flush()
                parent_id = variant_id if refer == "plan_step_parent" else None
                child_id = variant_id if refer == "plan_step_child" else 0
                session.add(
                    PlanStep(
                        plan_version_id=version.id or 0,
                        parent_variant_id=parent_id,
                        child_variant_id=child_id,
                    )
                )
            elif refer == "plan_target":
                session.add(PlanTarget(plan_id=plan_id, variant_id=variant_id))
            elif refer == "plan_fork":
                session.add(
                    MutagenesisPlan(
                        name="fork",
                        base_plasmid_id=plasmid.id or 0,
                        target_cds_id=cds_id,
                        fork_variant_id=variant_id,
                    )
                )
            elif refer == "amendment_restart":
                version = PlanVersion(plan_id=plan_id, version=1)
                new_version = PlanVersion(plan_id=plan_id, version=2)
                session.add_all([version, new_version])
                session.flush()
                session.add(
                    Amendment(
                        plan_id=plan_id,
                        base_version_id=version.id or 0,
                        new_version_id=new_version.id or 0,
                        restart_variant_id=variant_id,
                    )
                )
    if refer == "unreferenced":
        assert variant_io.delete_variants(engine, ["V1"]) == 1
        assert variant_io.get_variant(engine, "V1") is None
    else:
        with pytest.raises(ValueError, match="referenced"):
            variant_io.delete_variants(engine, ["V1"])
        assert variant_io.get_variant(engine, "V1") is not None


def test_delete_unknown_label_returns_zero(engine: Engine) -> None:
    assert variant_io.delete_variants(engine, ["missing"]) == 0


def test_delete_mixed_labels_counts_existing_only(engine: Engine) -> None:
    variant_io.add_variant(engine, "V1", "K2N")
    assert variant_io.delete_variants(engine, ["V1", "missing"]) == 1
    assert variant_io.get_variant(engine, "V1") is None


def test_archive_variant(engine: Engine) -> None:
    variant_io.add_variant(engine, "V1", "K2N")
    assert variant_io.archive_variants(engine, ["V1"]) == 1
    assert variant_io.get_variant(engine, "V1").status == "abandoned"  # type: ignore[union-attr]


def test_databank_wrapper_still_works(engine: Engine) -> None:
    from primut.io import databank_io

    databank_io.add_variant(engine, "legacy", "K2N")
    assert databank_io.load_databank(engine)["legacy"] == "K2N"
    assert databank_io.get_variant(engine, "legacy") is not None
