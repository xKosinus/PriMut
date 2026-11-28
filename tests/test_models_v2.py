"""Tests for the v2 SQLModel tables."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine
from sqlalchemy.exc import IntegrityError
from sqlmodel import select

from primut.io.db import (
    Amendment,
    CodingSequence,
    MutagenesisPlan,
    Note,
    PlanStep,
    PlanTarget,
    PlanVersion,
    Plasmid,
    Primer,
    StepOutcome,
    Variant,
    WildtypeSequence,
    get_session,
)


def test_v2_models_can_be_persisted(engine: Engine) -> None:
    with get_session(engine) as session:
        plasmid = Plasmid(
            name="pET-3FCR",
            sequence="ATGAAATAG",
            topology="circular",
            annotations_json="[]",
            source="test",
            sequence_hash="abc123",
        )
        session.add(plasmid)
        session.flush()

        cds = CodingSequence(
            plasmid_id=plasmid.id or 0,
            name="3FCR",
            start=0,
            end=9,
            strand=1,
            frame=0,
            protein="MK*",
            is_target=True,
        )
        session.add(cds)
        session.flush()

        variant = Variant(
            label="V1",
            plasmid_id=plasmid.id or 0,
            cds_id=cds.id,
            mutations="K2N",
            dna="ATGAAATAG",
            status="planned",
        )
        session.add(variant)
        session.flush()

        primer = Primer(name="fwd", sequence="ATGAAATAG", tm=60.0)
        note = Note(subject_type="variant", subject_id=str(variant.id), body="clone 1")
        session.add(primer)
        session.add(note)
        session.flush()

        plan = MutagenesisPlan(
            name="3FCR round 1",
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
        )
        session.add(plan)
        session.flush()

        version = PlanVersion(plan_id=plan.id or 0, version=1, reason="initial")
        session.add(version)
        session.flush()

        target = PlanTarget(plan_id=plan.id or 0, variant_id=variant.id or 0)
        step = PlanStep(
            plan_version_id=version.id or 0,
            round_number=1,
            parent_variant_id=None,
            child_variant_id=variant.id or 0,
            mutations_added="K2N",
        )
        session.add(target)
        session.add(step)
        session.flush()

        outcome = StepOutcome(step_id=step.id or 0, outcome="achieved")
        amendment = Amendment(
            plan_id=plan.id or 0,
            base_version_id=version.id or 0,
            new_version_id=version.id or 0,
            reason="test",
        )
        session.add(outcome)
        session.add(amendment)

    with get_session(engine) as session:
        assert session.exec(select(Plasmid)).one().name == "pET-3FCR"
        assert session.exec(select(CodingSequence)).one().is_target is True
        assert session.exec(select(Variant)).one().status == "planned"
        assert session.exec(select(PlanVersion)).one().version == 1
        assert session.exec(select(PlanStep)).one().mutations_added == "K2N"
        assert session.exec(select(StepOutcome)).one().outcome == "achieved"
        assert session.exec(select(Note)).one().subject_id == "1"


def test_note_subject_id_accepts_annotation_uuid(engine: Engine) -> None:
    with get_session(engine) as session:
        session.add(Note(subject_type="annotation", subject_id="ann-123e4567", body="primer note"))
    with get_session(engine) as session:
        note = session.exec(select(Note).where(Note.subject_type == "annotation")).one()
        assert note.subject_id == "ann-123e4567"


def test_variant_label_is_unique(engine: Engine) -> None:
    with get_session(engine) as session:
        plasmid = Plasmid(name="p", sequence="ATG", sequence_hash="h")
        session.add(plasmid)
        session.flush()
        session.add(Variant(label="dup", plasmid_id=plasmid.id or 0, mutations="K2N"))
        session.add(Variant(label="dup", plasmid_id=plasmid.id or 0, mutations="L58A"))
        with pytest.raises(IntegrityError):
            session.flush()
        # Unwind the failed flush so the session context can close cleanly.
        session.rollback()


def test_legacy_models_are_still_importable_and_persisted(engine: Engine) -> None:
    with get_session(engine) as session:
        session.add(WildtypeSequence(name="legacy_wt", dna="ATGAAATAG", protein="MK*"))
    with get_session(engine) as session:
        assert session.exec(select(WildtypeSequence)).one().name == "legacy_wt"
