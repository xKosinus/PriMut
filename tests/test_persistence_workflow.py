"""End-to-end persistence for a plan, outcome, salvage, amendment, and note."""

from __future__ import annotations

from sqlalchemy.engine import Engine

from primut.io import note_io, plan_io, plasmid_io, variant_io


def test_plan_workflow_persists(engine: Engine) -> None:
    plasmid = plasmid_io.create_plasmid(engine, name="pET-3FCR", sequence="ATGAAATAG" * 6)
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="3FCR", start=0, end=54, is_target=True)
    base = variant_io.add_variant(engine, "WT", "", plasmid_id=plasmid.id, status="verified")
    target = variant_io.add_variant(engine, "V3", "N123G,L58A,K2N", plasmid_id=plasmid.id)
    salvage = variant_io.add_variant(engine, "V3s", "N123G,K2N", plasmid_id=plasmid.id, status="salvage")

    plan = plan_io.create_plan(engine, name="round 1", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    plan_io.add_target(engine, plan.id or 0, target.id or 0)
    version1 = plan_io.get_version(engine, plan.id or 0, 1)
    step = plan_io.add_step(
        engine,
        version1.id or 0,
        round_number=3,
        parent_variant_id=base.id,
        child_variant_id=target.id or 0,
        mutations_added="N123G,L58A,K2N",
    )
    outcome = plan_io.record_outcome(
        engine,
        step.id or 0,
        outcome="partial",
        observed_mutations="N123G,K2N",
        sequence_verified=True,
        clone_label="clone-5",
    )
    assert outcome.outcome == "partial"
    assert plan_io.get_step(engine, step.id or 0).status == "partial"  # type: ignore[union-attr]
    reloaded_outcome = plan_io.get_outcome(engine, step.id or 0)
    assert reloaded_outcome is not None
    assert reloaded_outcome.observed_mutations == "K2N,N123G"

    version2 = plan_io.create_version(engine, plan.id or 0, reason="amend", note="L58A failed")
    plan_io.create_amendment(
        engine,
        plan_id=plan.id or 0,
        base_version_id=version1.id or 0,
        new_version_id=version2.id or 0,
        failed_step_id=step.id,
        restart_variant_id=salvage.id,
        retained_mutations="N123G,K2N",
        abandoned_mutations="L58A",
        reason="L58A not present",
    )
    plan_io.add_step(
        engine,
        version2.id or 0,
        round_number=1,
        parent_variant_id=salvage.id,
        child_variant_id=target.id or 0,
        mutations_added="L58A",
    )
    note = note_io.add_note(
        engine,
        subject_type="variant",
        subject_id=str(salvage.id),
        body="Clone 5; N123G and K2N confirmed.",
        tags="sequencing",
    )

    loaded = plan_io.get_plan(engine, plan.id or 0)
    assert loaded is not None and loaded.current_version == 2
    assert len(plan_io.list_targets(engine, plan.id or 0)) == 1
    amendments = plan_io.list_amendments(engine, plan.id or 0)
    assert len(amendments) == 1
    amendment = amendments[0]
    assert amendment.failed_step_id == step.id
    assert amendment.restart_variant_id == salvage.id
    assert amendment.retained_mutations == "K2N,N123G"
    assert amendment.abandoned_mutations == "L58A"
    assert [n.id for n in note_io.list_notes(engine, "variant", str(salvage.id))] == [note.id]
    assert plan_io.list_steps(engine, version2.id or 0)[0].mutations_added == "L58A"
