"""Tests for outcome application, salvage persistence, completion, and restart candidates."""

from __future__ import annotations

import json

import pytest
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.core.mutation import apply_mutations_in_cds, parse_mutation
from primut.io import note_io, plan_io, variant_io
from primut.io.db import get_session
from primut.io.models import MutagenesisPlan, StepOutcome, Variant

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _graph(targets=(("K2N",), ("K2N", "M4G")), **kwargs):
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, PrimerSettings, TargetVariant
    from primut.planning.planner import plan

    inp = PlannerInput(
        base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
        target_cds=CDSRef("gfp", 30, 30 + len(CDS), 1, 2),
        targets=tuple(TargetVariant("", t) for t in targets),
        primer_settings=PrimerSettings(),
        **kwargs,
    )
    return plan(inp)


def _planned(engine: Engine, targets=(("K2N",), ("K2N", "M4G"))):
    return plan_io.create_planned_draft(
        engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=_graph(targets),
    )


def _steps(engine: Engine, plan_id: int):
    version = plan_io.get_version(engine, plan_id, 1)
    assert version is not None
    return {s.child_variant_id: s for s in plan_io.list_steps(engine, version.id)}


def _by_mutations(engine: Engine, mutations: str) -> Variant:
    from primut.io.variant_io import canonical_mutations

    canonical = canonical_mutations(mutations)
    with get_session(engine) as session:
        row = session.exec(select(Variant).where(Variant.mutations == canonical)).first()
    assert row is not None
    return row


def test_record_achieved_updates_step_and_child(engine: Engine) -> None:
    plan = _planned(engine)
    child = _by_mutations(engine, "K2N")
    step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == child.id)
    outcome, result, salvage = plan_io.record_outcome_and_apply(
        engine, step.id, outcome="achieved", observed_mutations="K2N"
    )
    assert result.step_status == "achieved"
    assert salvage is None
    assert plan_io.get_step(engine, step.id).status == "achieved"
    refreshed = variant_io.get_variant_by_id(engine, child.id)
    assert refreshed is not None and refreshed.status == "achieved"


def test_rerecord_partial_reverts_child_and_creates_salvage(engine: Engine) -> None:
    plan = _planned(engine)
    target = _by_mutations(engine, "K2N,M4G")
    step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == target.id)
    plan_io.record_outcome_and_apply(engine, step.id, outcome="achieved", observed_mutations="K2N,M4G")
    outcome, result, salvage = plan_io.record_outcome_and_apply(
        engine,
        step.id,
        outcome="partial",
        observed_mutations="K2N",
        sequence_verified=True,
        create_salvage=True,
        salvage_label="K2N-salvage",
        clone_label="c5",
    )
    assert result.step_status == "partial"
    assert salvage is not None
    assert salvage.label == "K2N-salvage"
    assert salvage.mutations == "K2N"
    assert salvage.status == "salvage"
    assert salvage.verification == "sequenced"
    assert salvage.origin == "salvage"
    assert salvage.dna == apply_mutations_in_cds(PLASMID_SEQ, [parse_mutation("K2N")], 30, 30 + len(CDS))
    with get_session(engine) as session:
        outcomes = session.exec(select(StepOutcome).where(StepOutcome.step_id == step.id)).all()
    assert len(outcomes) == 2
    assert plan_io.get_step(engine, step.id).status == "partial"
    refreshed = variant_io.get_variant_by_id(engine, target.id)
    assert refreshed is not None and refreshed.status == "planned" and refreshed.verification == "none"
    notes = note_io.list_notes(engine, "variant", salvage.id)
    assert notes and f"step {step.id}" in notes[0].body


def test_salvage_failure_rolls_back_outcome(engine: Engine, monkeypatch) -> None:
    plan = _planned(engine)
    target = _by_mutations(engine, "K2N,M4G")
    step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == target.id)

    def boom(*_args, **_kwargs):
        msg = "disk full"
        raise RuntimeError(msg)

    monkeypatch.setattr(plan_io, "_derive_salvage_dna", boom)
    with pytest.raises(RuntimeError):
        plan_io.record_outcome_and_apply(
            engine,
            step.id,
            outcome="partial",
            observed_mutations="K2N",
            sequence_verified=True,
            create_salvage=True,
        )
    assert plan_io.get_step(engine, step.id).status == "planned"
    with get_session(engine) as session:
        assert session.exec(select(StepOutcome).where(StepOutcome.step_id == step.id)).all() == []


def test_completion_and_revert(engine: Engine) -> None:
    plan = _planned(engine)
    steps = _steps(engine, plan.id)
    k2n_child = _by_mutations(engine, "K2N").id
    first = next(s for s in steps.values() if s.child_variant_id == k2n_child)
    second = next(s for s in steps.values() if s.child_variant_id != k2n_child)
    plan_io.activate_plan(engine, plan.id)
    plan_io.record_outcome_and_apply(engine, first.id, outcome="achieved", observed_mutations="K2N")
    plan_io.record_outcome_and_apply(engine, second.id, outcome="achieved", observed_mutations="K2N,M4G")
    assert plan_io.get_plan(engine, plan.id).status == "completed"
    plan_io.record_outcome_and_apply(engine, first.id, outcome="failed", observed_mutations="")
    assert plan_io.get_plan(engine, plan.id).status == "active"


def test_old_version_step_is_not_writable(engine: Engine) -> None:
    plan = _planned(engine)
    plan_io.update_plan_status(engine, plan.id, "active")
    plan_io.create_version(engine, plan.id, reason="replan")
    step = next(iter(_steps(engine, plan.id).values()))
    with pytest.raises(ValueError, match="older plan version"):
        plan_io.record_outcome_and_apply(engine, step.id, outcome="achieved", observed_mutations="K2N")


def test_step_note_and_list_step_outcomes(engine: Engine) -> None:
    plan = _planned(engine)
    step = next(iter(_steps(engine, plan.id).values()))
    plan_io.record_outcome_and_apply(engine, step.id, outcome="achieved", note="clone 5")
    notes = note_io.list_notes(engine, "step", step.id)
    assert [n.body for n in notes] == ["clone 5"]
    version = plan_io.get_version(engine, plan.id, 1)
    assert version is not None
    outcomes = plan_io.list_step_outcomes(engine, version.id)
    assert set(outcomes) == {step.id}
    assert outcomes[step.id].outcome == "achieved"


def test_create_salvage_standalone_unique_labels(engine: Engine) -> None:
    plan = _planned(engine)
    parent = _by_mutations(engine, "K2N")
    first = plan_io.create_salvage(engine, plan_id=plan.id, parent_variant_id=parent.id, mutations=["K2N", "M4G"])
    assert first.status == "salvage"
    assert first.mutations == "K2N,M4G"
    assert first.dna == apply_mutations_in_cds(
        PLASMID_SEQ, [parse_mutation("K2N"), parse_mutation("M4G")], 30, 30 + len(CDS)
    )
    second = plan_io.create_salvage(engine, plan_id=plan.id, parent_variant_id=parent.id, mutations="R5A")
    assert second.label != first.label
    with pytest.raises(ValueError, match="mutations"):
        plan_io.create_salvage(engine, plan_id=plan.id, parent_variant_id=parent.id, mutations=[])


def test_restart_candidates_include_observed_and_subset_only(engine: Engine) -> None:
    plan = _planned(engine, targets=(("K2N", "M4G"),))
    target = _by_mutations(engine, "K2N,M4G")
    step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == target.id)
    plan_io.record_outcome_and_apply(
        engine, step.id, outcome="partial", observed_mutations="K2N", sequence_verified=True
    )
    candidates = plan_io.restart_candidates(engine, plan.id, step.id)
    keys = {c.key for c in candidates}
    assert "" in keys  # base plasmid WT
    from primut.core.mutation import variant_key

    observed = next(c for c in candidates if c.from_observed)
    assert observed.key == variant_key(["K2N"])
    assert observed.status == "salvage"
    assert observed.verification == "sequenced"
    # planned variants are not candidates
    assert all(c.label != target.label for c in candidates)
    with get_session(engine) as session:
        plan_row = session.get(MutagenesisPlan, plan.id)
        assert plan_row is not None
        assert json.loads(plan_row.settings_json or "{}") is not None


def test_restart_candidates_exclude_other_plasmid_same_cds(engine: Engine) -> None:
    from primut.io import plasmid_io, variant_io

    plan = _planned(engine, targets=(("K2N", "M4G"),))
    other = plasmid_io.create_plasmid(engine, name="pOther", sequence=PLASMID_SEQ)
    other_cds = plasmid_io.add_cds(engine, other.id, name="gfp", start=30, end=30 + len(CDS), is_target=True)
    variant_io.add_variant(
        engine, "OtherPlasmid", "K2N", plasmid_id=other.id, cds_id=plan.target_cds_id, status="achieved"
    )
    _ = other_cds
    step = plan_io.current_version_steps(engine, plan.id)[0]
    plan_io.record_outcome_and_apply(engine, step.id, outcome="failed")
    candidates = plan_io.restart_candidates(engine, plan.id, step.id)
    assert all(c.label != "OtherPlasmid" for c in candidates)
