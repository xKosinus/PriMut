"""Tests for plan, version, and target persistence."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plan_io, plasmid_io, variant_io
from primut.io.db import MutagenesisPlan, get_session


def _setup(engine: Engine):
    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id or 0, name="cds", start=0, end=9, is_target=True)
    return plasmid, cds


def test_create_plan_creates_version_one(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="round 1", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    assert plan.id is not None
    assert plan.current_version == 1
    version = plan_io.get_version(engine, plan.id or 0, 1)
    assert version is not None
    assert version.reason == "initial"


def test_create_draft_plan_creates_plasmid_cds_plan_and_version(engine: Engine) -> None:
    plan = plan_io.create_draft_plan(
        engine,
        name="Draft",
        plasmid_name="pET-GFP",
        sequence="ATGAAGTAA",
        topology="linear",
        cds_name="gfp",
        cds_start=0,
        cds_end=9,
        description="N1G",
    )
    assert plan.id is not None
    assert plan.status == "draft"
    assert plan.current_version == 1
    assert plan.description == "N1G"
    plasmids = plasmid_io.list_plasmids(engine)
    assert [p.name for p in plasmids] == ["pET-GFP"]
    assert plasmids[0].topology == "linear"
    assert plasmids[0].id == plan.base_plasmid_id
    cds = plasmid_io.list_cds(engine, plasmids[0].id or 0)
    assert len(cds) == 1
    assert cds[0].id == plan.target_cds_id
    assert cds[0].is_target is True
    assert (cds[0].start, cds[0].end) == (0, 9)
    assert plan_io.get_version(engine, plan.id, 1) is not None


@pytest.mark.parametrize(
    ("kwargs", "match"),
    [
        ({"name": ""}, "plan name"),
        ({"plasmid_name": ""}, "plasmid name"),
        ({"topology": "lasso"}, "topology"),
        ({"cds_start": 5, "cds_end": 99}, "coordinates"),
        ({"cds_start": 0, "cds_end": 0}, "coordinates"),
    ],
)
def test_create_draft_plan_rejects_invalid_input_atomically(engine: Engine, kwargs: dict, match: str) -> None:
    base = {
        "name": "Draft",
        "plasmid_name": "pET-GFP",
        "sequence": "ATGAAGTAA",
        "topology": "circular",
        "cds_name": "gfp",
        "cds_start": 0,
        "cds_end": 9,
    }
    with pytest.raises(ValueError, match=match):
        plan_io.create_draft_plan(engine, **{**base, **kwargs})
    assert plan_io.list_plans(engine) == []
    assert plasmid_io.list_plasmids(engine) == []


def test_create_version_increments_and_sets_current(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.create_version(engine, plan.id or 0, reason="amend", note="failed step")
    assert version.version == 2
    assert version.parent_version_id is not None
    assert plan_io.get_plan(engine, plan.id or 0).current_version == 2  # type: ignore[union-attr]


def test_create_version_twice_increments(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    first = plan_io.create_version(engine, plan.id or 0, reason="amend")
    second = plan_io.create_version(engine, plan.id or 0, reason="amend")
    assert (first.version, second.version) == (2, 3)
    assert second.parent_version_id == first.id


def test_recent_plans_are_sorted_by_update(engine: Engine) -> None:
    import time

    plasmid, cds = _setup(engine)
    first = plan_io.create_plan(engine, name="first", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    time.sleep(0.01)
    plan_io.create_plan(engine, name="second", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    time.sleep(0.01)
    plan_io.update_plan_status(engine, first.id or 0, "active")
    assert [p.name for p in plan_io.recent_plans(engine, limit=1)] == ["first"]


def test_adding_the_same_target_is_idempotent(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    first = plan_io.add_target(engine, plan.id or 0, variant.id or 0)
    second = plan_io.add_target(engine, plan.id or 0, variant.id or 0)
    assert first.id == second.id
    assert len(plan_io.list_targets(engine, plan.id or 0)) == 1


def test_invalid_plan_reference_rolls_back(engine: Engine) -> None:
    with pytest.raises(ValueError, match="plasmid"):
        plan_io.create_plan(engine, name="bad", base_plasmid_id=9999, target_cds_id=9999)
    assert plan_io.list_plans(engine) == []


def test_create_plan_with_missing_parent_plan_raises(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    with pytest.raises(ValueError, match="parent plan"):
        plan_io.create_plan(
            engine,
            name="fork",
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
            parent_plan_id=9999,
        )
    assert plan_io.list_plans(engine) == []


def test_create_plan_with_missing_fork_variant_raises(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    with pytest.raises(ValueError, match="fork variant"):
        plan_io.create_plan(
            engine,
            name="fork",
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
            fork_variant_id=9999,
        )
    assert plan_io.list_plans(engine) == []


def test_create_version_with_missing_parent_version_raises(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    with pytest.raises(ValueError, match="parent version"):
        plan_io.create_version(engine, plan.id or 0, reason="amend", parent_version_id=9999)
    assert plan_io.list_versions(engine, plan.id or 0)[0].version == 1


def test_add_and_list_steps(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    step = plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N",
    )
    assert step.mutations_added == "K2N"
    assert len(plan_io.list_steps(engine, version.id or 0)) == 1


def test_duplicate_child_in_one_version_is_rejected(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N",
    )
    with pytest.raises(ValueError, match="child"):
        plan_io.add_step(
            engine,
            version.id or 0,
            round_number=1,
            parent_variant_id=None,
            child_variant_id=child.id or 0,
            mutations_added="K2N",
        )


def test_record_partial_outcome_updates_step(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N,L58A", plasmid_id=plasmid.id)
    step = plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N,L58A",
    )
    outcome = plan_io.record_outcome(
        engine,
        step.id or 0,
        outcome="partial",
        observed_mutations="K2N",
        sequence_verified=True,
        clone_label="clone-5",
    )
    assert outcome.outcome == "partial"
    assert outcome.observed_mutations == "K2N"
    assert plan_io.get_step(engine, step.id or 0).status == "partial"  # type: ignore[union-attr]


def test_create_version_without_current_version_row_raises(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    # Point current_version at a version row that does not exist.
    with get_session(engine) as session:
        row = session.get(MutagenesisPlan, plan.id or 0)
        row.current_version = 42
        session.add(row)
    with pytest.raises(ValueError, match="plan"):
        plan_io.create_version(engine, plan.id or 0, reason="amend")


def test_create_amendment_links_versions(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    base = plan_io.get_version(engine, plan.id or 0, 1)
    new = plan_io.create_version(engine, plan.id or 0, reason="amend")
    amendment = plan_io.create_amendment(
        engine,
        plan_id=plan.id or 0,
        base_version_id=base.id or 0,
        new_version_id=new.id or 0,
        retained_mutations="K2N",
        abandoned_mutations="L58A",
        reason="L58A not present",
    )
    assert amendment.new_version_id == new.id
    assert plan_io.list_amendments(engine, plan.id or 0) == [amendment]


def test_amendment_rejects_version_from_other_plan(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    first = plan_io.create_plan(engine, name="a", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    second = plan_io.create_plan(engine, name="b", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    other_version = plan_io.get_version(engine, second.id or 0, 1)
    with pytest.raises(ValueError, match="plan"):
        plan_io.create_amendment(
            engine,
            plan_id=first.id or 0,
            base_version_id=other_version.id or 0,
            new_version_id=other_version.id or 0,
        )


def _plan_with_step(engine: Engine, *, status: str = "planned"):
    """Create a plan, its version-1 step, and return ``(plan, version, step, child)``."""
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    version = plan_io.get_version(engine, plan.id or 0, 1)
    child = variant_io.add_variant(engine, "V1", "K2N,L58A", plasmid_id=plasmid.id)
    step = plan_io.add_step(
        engine,
        version.id or 0,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id or 0,
        mutations_added="K2N,L58A",
        status=status,
    )
    assert version is not None
    return plan, version, step, child


def test_record_outcome_rejects_superseded_step(engine: Engine) -> None:
    _, _, step, _ = _plan_with_step(engine, status="superseded")
    with pytest.raises(ValueError, match="superseded"):
        plan_io.record_outcome(engine, step.id or 0, outcome="achieved")
    assert plan_io.get_step(engine, step.id or 0).status == "superseded"  # type: ignore[union-attr]
    assert plan_io.get_outcome(engine, step.id or 0) is None


def test_record_outcome_rejects_satisfied_step(engine: Engine) -> None:
    _, _, step, _ = _plan_with_step(engine, status="satisfied")
    with pytest.raises(ValueError, match="satisfied"):
        plan_io.record_outcome(engine, step.id or 0, outcome="partial")
    assert plan_io.get_step(engine, step.id or 0).status == "satisfied"  # type: ignore[union-attr]


@pytest.mark.parametrize("status", ["achieved", "partial", "failed"])
def test_record_outcome_corrects_recorded_step(engine: Engine, status: str) -> None:
    _, _, step, _ = _plan_with_step(engine, status=status)
    outcome = plan_io.record_outcome(engine, step.id or 0, outcome="failed", observed_mutations="")
    assert outcome.outcome == "failed"
    assert plan_io.get_step(engine, step.id or 0).status == "failed"  # type: ignore[union-attr]


def test_set_current_version_and_missing_version(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    plan_io.create_version(engine, plan.id or 0, reason="amend")
    updated = plan_io.set_current_version(engine, plan.id or 0, 1)
    assert updated is not None
    assert plan_io.get_plan(engine, plan.id or 0).current_version == 1  # type: ignore[union-attr]
    assert plan_io.set_current_version(engine, plan.id or 0, 99) is None
    assert plan_io.get_plan(engine, plan.id or 0).current_version == 1  # type: ignore[union-attr]


def test_remove_target_returns_true_then_false(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    plan = plan_io.create_plan(engine, name="p", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    variant = variant_io.add_variant(engine, "V1", "K2N", plasmid_id=plasmid.id)
    plan_io.add_target(engine, plan.id or 0, variant.id or 0)
    assert plan_io.remove_target(engine, plan.id or 0, variant.id or 0) is True
    assert plan_io.list_targets(engine, plan.id or 0) == []
    assert plan_io.remove_target(engine, plan.id or 0, variant.id or 0) is False


def test_amendment_rejects_failed_step_from_wrong_version(engine: Engine) -> None:
    plan, version1, step, _ = _plan_with_step(engine)
    version2 = plan_io.create_version(engine, plan.id or 0, reason="amend")
    # Re-record the same step as belonging to version 2, then amend from v1.
    with get_session(engine) as session:
        from primut.io.db import PlanStep

        row = session.get(PlanStep, step.id or 0)
        assert row is not None
        row.plan_version_id = version2.id or 0
        session.add(row)
    version3 = plan_io.create_version(engine, plan.id or 0, reason="amend")
    with pytest.raises(ValueError, match="failed step"):
        plan_io.create_amendment(
            engine,
            plan_id=plan.id or 0,
            base_version_id=version1.id or 0,
            new_version_id=version3.id or 0,
            failed_step_id=step.id,
        )


def test_amendment_rejects_missing_restart_variant(engine: Engine) -> None:
    plan, version1, _, _ = _plan_with_step(engine)
    version2 = plan_io.create_version(engine, plan.id or 0, reason="amend")
    with pytest.raises(ValueError, match="restart variant"):
        plan_io.create_amendment(
            engine,
            plan_id=plan.id or 0,
            base_version_id=version1.id or 0,
            new_version_id=version2.id or 0,
            restart_variant_id=9999,
        )


def test_amendment_canonicalises_mutations(engine: Engine) -> None:
    plan, version1, _, _ = _plan_with_step(engine)
    version2 = plan_io.create_version(engine, plan.id or 0, reason="amend")
    amendment = plan_io.create_amendment(
        engine,
        plan_id=plan.id or 0,
        base_version_id=version1.id or 0,
        new_version_id=version2.id or 0,
        retained_mutations="N123G, K2N,K2N",
        abandoned_mutations="L58A,N123G",
    )
    assert amendment.retained_mutations == "K2N,N123G"
    assert amendment.abandoned_mutations == "L58A,N123G"


def test_amendment_rejects_new_version_from_other_plan(engine: Engine) -> None:
    plasmid, cds = _setup(engine)
    first = plan_io.create_plan(engine, name="a", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    second = plan_io.create_plan(engine, name="b", base_plasmid_id=plasmid.id or 0, target_cds_id=cds.id or 0)
    base = plan_io.get_version(engine, first.id or 0, 1)
    foreign = plan_io.get_version(engine, second.id or 0, 1)
    assert base is not None
    assert foreign is not None
    # Use a different id from the base so the "versions must differ" check is
    # not the one that fires.
    with pytest.raises(ValueError, match="new version"):
        plan_io.create_amendment(
            engine,
            plan_id=first.id or 0,
            base_version_id=base.id or 0,
            new_version_id=foreign.id or 0,
        )
