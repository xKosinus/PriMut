"""Tests for applying amendments and creating branch plans."""

from __future__ import annotations

import json

import pytest
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import note_io, plan_io
from primut.io.db import get_session
from primut.io.models import Amendment, MutagenesisPlan, PlanStep, PlanTarget, PlanVersion, Variant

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


def _graph(targets=(("K2N",), ("K2N", "M4G")), **kwargs):
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    inp = PlannerInput(
        base_plasmid=_plasmid_ref(),
        target_cds=_cds_ref(),
        targets=tuple(TargetVariant("", t) for t in targets),
        **kwargs,
    )
    return plan(inp)


def _planned(engine: Engine):
    return plan_io.create_planned_draft(
        engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=_graph(),
    )


def _variant_by_mutations(engine: Engine, mutations: str) -> Variant:
    from primut.io.variant_io import canonical_mutations

    value = canonical_mutations(mutations)
    with get_session(engine) as session:
        row = session.exec(select(Variant).where(Variant.mutations == value)).first()
    assert row is not None
    return row


def _amend_result(engine: Engine, plan_id: int, restart_key: str = "K2N"):
    from primut.planning.amend import AmendInput, amend
    from primut.planning.model import TargetVariant, VariantRef

    step_target = _variant_by_mutations(engine, "K2N,M4G")
    version = plan_io.get_version(engine, plan_id, 1)
    assert version is not None
    failed = next(s for s in plan_io.list_steps(engine, version.id) if s.child_variant_id == step_target.id)
    k2n = _variant_by_mutations(engine, "K2N")
    restart = VariantRef(restart_key, k2n.label, ("K2N",), "achieved", "restart")
    inp = AmendInput(
        plan_ref=str(plan_id),
        plasmid=_plasmid_ref(),
        cds=_cds_ref(),
        targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
        base_version_id=version.id or 0,
        failed_step_key="K2N,M4G",
        failed_step_parent_key="K2N",
        failed_step_mutations=("M4G",),
        restart=restart,
        known_descendant_keys=("K2N,M4G",),
    )
    return failed, amend(inp)


def test_amend_version_note_round_trip() -> None:
    note = plan_io.amend_version_note(1, "K2N,M4G", ("K2N,M4G",), ("K2N",), ("M4G",))
    parsed = plan_io.parse_version_note(note)
    assert parsed is not None
    assert parsed["amend"]["base_version"] == 1
    assert parsed["amend"]["superseded_keys"] == ["K2N,M4G"]
    assert plan_io.parse_version_note("plain text") is None


def test_apply_amendment_creates_new_version_and_keeps_old(engine: Engine) -> None:
    plan = _planned(engine)
    plan_io.activate_plan(engine, plan.id)
    version1 = plan_io.get_version(engine, plan.id, 1)
    assert version1 is not None
    steps_v1 = {s.child_variant_id: s for s in plan_io.list_steps(engine, version1.id)}
    k2n = _variant_by_mutations(engine, "K2N")
    step_k2n = next(s for s in steps_v1.values() if s.child_variant_id == k2n.id)
    plan_io.record_outcome_and_apply(engine, step_k2n.id, outcome="achieved", observed_mutations="K2N")
    statuses_before = {s.child_variant_id: s.status for s in plan_io.list_steps(engine, version1.id)}
    failed, result = _amend_result(engine, plan.id)
    restart_id = _variant_by_mutations(engine, "K2N").id
    version2, amendment = plan_io.apply_amendment(
        engine,
        plan_id=plan.id,
        base_version_id=version1.id or 0,
        failed_step_id=failed.id or 0,
        restart_variant_id=restart_id,
        result=result,
        reason="K2N clone partial",
        plan_note="extra note",
    )
    assert version2.version == 2
    assert version2.reason == "amend"
    assert version2.parent_version_id == version1.id
    refreshed = plan_io.get_plan(engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 2 and refreshed.status == "active"
    # Amendment row linked.
    assert amendment.failed_step_id == failed.id
    assert amendment.restart_variant_id == restart_id
    assert amendment.retained_mutations == ""
    assert amendment.abandoned_mutations == "M4G"
    # Old version's step statuses unchanged (achieved for K2N, partial for target).
    for step in plan_io.list_steps(engine, version1.id):
        assert step.status == statuses_before[step.child_variant_id]
    assert statuses_before[k2n.id] == "achieved"
    # New version steps = result graph steps.
    new_steps = plan_io.list_steps(engine, version2.id)
    assert len(new_steps) == len(result.graph.steps)
    # Auto note + extra note.
    bodies = [n.body for n in note_io.list_notes(engine, "plan", plan.id)]
    assert any(b.startswith("Amended from v1") for b in bodies)
    assert "extra note" in bodies
    # Note envelope.
    parsed = plan_io.parse_version_note(version2.note)
    assert parsed is not None and parsed["amend"]["failed_step_key"] == "K2N,M4G"


def test_apply_amendment_rejects_draft(engine: Engine) -> None:
    plan = _planned(engine)
    version1 = plan_io.get_version(engine, plan.id, 1)
    assert version1 is not None
    step = plan_io.list_steps(engine, version1.id)[0]
    _failed, result = _amend_result(engine, plan.id)
    with pytest.raises(ValueError, match="draft"):
        plan_io.apply_amendment(
            engine,
            plan_id=plan.id,
            base_version_id=version1.id or 0,
            failed_step_id=step.id or 0,
            restart_variant_id=None,
            result=result,
        )


def test_apply_amendment_rejects_target_change(engine: Engine) -> None:
    plan = _planned(engine)
    plan_io.activate_plan(engine, plan.id)
    version1 = plan_io.get_version(engine, plan.id, 1)
    assert version1 is not None
    failed, result = _amend_result(engine, plan.id)
    from primut.planning.amend import AmendInput, amend
    from primut.planning.model import TargetVariant, VariantRef

    changed = amend(
        AmendInput(
            plan_ref=str(plan.id),
            plasmid=_plasmid_ref(),
            cds=_cds_ref(),
            targets=(TargetVariant("", ("R5A",)),),
            base_version_id=version1.id or 0,
            failed_step_key="R5A",
            failed_step_parent_key=None,
            failed_step_mutations=("R5A",),
            restart=VariantRef("", "WT", (), "achieved", "root"),
        )
    )
    with pytest.raises(ValueError, match="target"):
        plan_io.apply_amendment(
            engine,
            plan_id=plan.id,
            base_version_id=version1.id or 0,
            failed_step_id=failed.id or 0,
            restart_variant_id=None,
            result=changed,
        )
    _ = result


def test_apply_amendment_rolls_back_on_failure(engine: Engine, monkeypatch) -> None:
    plan = _planned(engine)
    plan_io.activate_plan(engine, plan.id)
    version1 = plan_io.get_version(engine, plan.id, 1)
    assert version1 is not None
    failed, result = _amend_result(engine, plan.id)

    def boom(*_args, **_kwargs):
        msg = "disk full"
        raise RuntimeError(msg)

    monkeypatch.setattr(plan_io, "_apply_amendment_rows", boom)
    with pytest.raises(RuntimeError):
        plan_io.apply_amendment(
            engine,
            plan_id=plan.id,
            base_version_id=version1.id or 0,
            failed_step_id=failed.id or 0,
            restart_variant_id=None,
            result=result,
        )
    with get_session(engine) as session:
        assert len(session.exec(select(PlanVersion).where(PlanVersion.plan_id == plan.id)).all()) == 1
        assert session.exec(select(Amendment).where(Amendment.plan_id == plan.id)).all() == []
    bodies = [n.body for n in note_io.list_notes(engine, "plan", plan.id)]
    assert not any(b.startswith("Amended from") for b in bodies)


def test_create_branch_plan_provenance(engine: Engine) -> None:
    from primut.planning.branch import BranchInput, branch
    from primut.planning.model import TargetVariant, VariantRef

    parent = _planned(engine)
    k2n = _variant_by_mutations(engine, "K2N")
    graph = branch(
        BranchInput(
            plasmid=_plasmid_ref(),
            cds=_cds_ref(),
            fork=VariantRef("K2N", k2n.label, ("K2N",), "achieved", "databank"),
            targets=(TargetVariant("", ("K2N", "M4G")),),
        )
    )
    parent_version = plan_io.get_version(engine, parent.id, 1)
    assert parent_version is not None
    parent_steps_before = len(plan_io.list_steps(engine, parent_version.id))
    parent_targets_before = len(plan_io.list_targets(engine, parent.id))
    child = plan_io.create_branch_plan(
        engine,
        parent_plan_id=parent.id,
        fork_variant_id=k2n.id,
        name="Draft branch",
        graph=graph,
        plan_note="branch note",
    )
    assert child.id != parent.id
    assert child.parent_plan_id == parent.id
    assert child.fork_variant_id == k2n.id
    assert child.base_plasmid_id == parent.base_plasmid_id
    assert child.target_cds_id == parent.target_cds_id
    assert child.status == "draft"
    assert child.current_version == 1
    child_version = plan_io.get_version(engine, child.id, 1)
    assert child_version is not None
    assert len(plan_io.list_steps(engine, child_version.id)) == len(graph.steps)
    target_rows = plan_io.list_targets(engine, child.id)
    assert len(target_rows) == 1
    target_variant = _variant_by_mutations(engine, "K2N,M4G")
    assert target_rows[0].variant_id == target_variant.id
    assert [n.body for n in note_io.list_notes(engine, "plan", child.id)] == ["branch note"]
    # Parent untouched.
    assert len(plan_io.list_steps(engine, parent_version.id)) == parent_steps_before
    assert len(plan_io.list_targets(engine, parent.id)) == parent_targets_before
    assert plan_io.list_branch_plans(engine, parent.id) == [child]


def test_create_branch_plan_without_fork_variant(engine: Engine) -> None:
    parent = _planned(engine)
    graph = _graph(targets=(("R5A",),))
    child = plan_io.create_branch_plan(
        engine, parent_plan_id=parent.id, fork_variant_id=None, name="From WT", graph=graph
    )
    assert child.fork_variant_id is None
    assert child.parent_plan_id == parent.id


def test_current_version_steps(engine: Engine) -> None:
    plan = _planned(engine)
    version = plan_io.get_version(engine, plan.id, 1)
    assert version is not None
    steps = plan_io.current_version_steps(engine, plan.id)
    assert [s.id for s in steps] == [s.id for s in plan_io.list_steps(engine, version.id)]
    with get_session(engine) as session:
        row = session.get(MutagenesisPlan, plan.id)
        assert row is not None
        assert json.loads(row.settings_json or "{}") is not None
    _ = PlanStep, PlanTarget
