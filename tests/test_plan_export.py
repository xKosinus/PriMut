"""Tests for building the protocol model from plan rows."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import note_io, plan_io, variant_io
from primut.io.db import get_session
from primut.io.models import Variant

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid_ref():
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, sequence_hash(PLASMID_SEQ))


def _cds_ref():
    from primut.planning.model import CDSRef

    return CDSRef("gfp", 30, 30 + len(CDS), 1, 2)


def _planned(engine: Engine):
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid_ref(),
            target_cds=_cds_ref(),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
        )
    )
    plan_row = plan_io.create_planned_draft(
        engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
    )
    plan_io.update_plan_status(engine, plan_row.id, "active")
    return plan_row


def _steps(engine: Engine, plan_id: int):
    steps = plan_io.current_version_steps(engine, plan_id)
    by_mut = {}
    for step in steps:
        child = variant_io.get_variant_by_id(engine, step.child_variant_id)
        if child is not None:
            by_mut[child.mutations] = step
    return by_mut


def _with_outcomes(engine: Engine):
    plan_row = _planned(engine)
    steps = _steps(engine, plan_row.id)
    plan_io.record_outcome_and_apply(
        engine, steps["K2N"].id, outcome="achieved", observed_mutations="K2N", clone_label="c1"
    )
    plan_io.record_outcome_and_apply(
        engine,
        steps["K2N,M4G"].id,
        outcome="partial",
        observed_mutations="K2N",
        sequence_verified=True,
        create_salvage=True,
        salvage_label="K2N-salvage",
    )
    note_io.add_note(engine, subject_type="plan", subject_id=str(plan_row.id), body="campaign note", author="tess")
    return plan_row


def test_build_protocol_header_and_steps(engine: Engine) -> None:
    from primut.plan_export import build_protocol

    plan_row = _with_outcomes(engine)
    protocol = build_protocol(engine, plan_row.id)
    assert protocol.title == "Draft"
    assert protocol.plan_id == plan_row.id
    assert protocol.plan_version == 1
    assert protocol.status == "active"
    assert protocol.base_plasmid_name == "pET"
    assert protocol.target_cds_name == "gfp"
    steps = [step for rnd in protocol.rounds for step in rnd.steps]
    assert len(steps) == len(plan_io.current_version_steps(engine, plan_row.id))
    assert {step.new_variant for step in steps} >= {"K2N", "K2N,M4G"}
    achieved = next(step for step in steps if step.new_variant == "K2N")
    assert achieved.outcome == "achieved"
    assert achieved.clone_label == "c1"
    assert achieved.status == "achieved"
    assert any(step.primers for step in steps)
    assert protocol.final_variants and {v.label for v in protocol.final_variants} == {"K2N", "K2N,M4G"}
    assert any(n.body == "campaign note" and n.author == "tess" for n in protocol.notes)
    assert protocol.generated_at


def test_build_protocol_after_amendment(engine: Engine) -> None:
    from primut.plan_export import build_protocol
    from primut.planning.amend import AmendInput, amend
    from primut.planning.model import TargetVariant, VariantRef

    plan_row = _with_outcomes(engine)
    steps = _steps(engine, plan_row.id)
    _orders = sorted(steps)
    with get_session(engine) as session:
        # The partial clone equals the parent K2N, which already exists: no duplicate is created.
        k2n = session.exec(select(Variant).where(Variant.mutations == "K2N")).first()
    assert k2n is not None
    failed_step = steps["K2N,M4G"]
    version = plan_io.get_version(engine, plan_row.id, 1)
    assert version is not None
    result = amend(
        AmendInput(
            plan_ref=str(plan_row.id),
            plasmid=_plasmid_ref(),
            cds=_cds_ref(),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
            base_version_id=version.id or 0,
            failed_step_key="K2N,M4G",
            failed_step_parent_key="K2N",
            failed_step_mutations=("M4G",),
            restart=VariantRef("K2N", k2n.label, ("K2N",), "salvage", "salvage"),
        )
    )
    version2, _amendment = plan_io.apply_amendment(
        engine,
        plan_id=plan_row.id,
        base_version_id=version.id or 0,
        failed_step_id=failed_step.id or 0,
        restart_variant_id=k2n.id,
        result=result,
        reason="L58A failed",
    )
    protocol = build_protocol(engine, plan_row.id)
    assert protocol.plan_version == 2
    assert len(protocol.amendments) == 1
    info = protocol.amendments[0]
    assert info.version == 2 and info.base_version == 1
    assert info.reason == "L58A failed"
    assert any(n.body.startswith("Amended from v1") for n in protocol.notes)
    v1_protocol = build_protocol(engine, plan_row.id, version=1)
    assert v1_protocol.plan_version == 1
    assert len(v1_protocol.amendments) == 1  # plan-level amendments list


def test_protocol_slug() -> None:
    from primut.plan_export import protocol_slug

    assert protocol_slug("My Plan!") == "my-plan"
    assert protocol_slug("  A__B  ") == "a__b"


def test_build_protocol_unknown_plan_raises(engine: Engine) -> None:
    from primut.plan_export import build_protocol

    with pytest.raises(ValueError, match="not found"):
        build_protocol(engine, 9999)


def test_build_protocol_archived_and_outcomes_info(engine: Engine) -> None:
    from primut.plan_export import build_protocol

    plan_row = _planned(engine)
    protocol = build_protocol(engine, plan_row.id)
    assert protocol.outcomes == []
    assert protocol.reuse == []
