"""Tests for plan, version, and target persistence."""

from __future__ import annotations

import pytest
from sqlalchemy.engine import Engine

from primut.io import plan_io, plasmid_io, variant_io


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
