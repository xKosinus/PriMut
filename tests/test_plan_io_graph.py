"""Tests for plan graph persistence, loading, available constructs, and target progress."""

from __future__ import annotations

import json

import pytest
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import plan_io, plasmid_io, variant_io
from primut.io.db import get_session
from primut.io.models import PlanStep, PlanTarget, Variant

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid_ref():
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash")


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


def _create_planned(engine: Engine, graph=None, **kwargs):
    graph = graph or _graph()
    return plan_io.create_planned_draft(
        engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
        **kwargs,
    )


def test_create_planned_draft_writes_all_rows(engine: Engine) -> None:
    graph = _graph()
    plan = _create_planned(engine, graph, plan_note="first note", settings_json='{"mode": "standard"}')
    assert plan.status == "draft"
    assert plan.current_version == 1
    assert plasmid_io.list_plasmids(engine)
    cds = plasmid_io.list_cds(engine, plan.base_plasmid_id)
    assert cds and cds[0].is_target
    targets = plan_io.list_targets(engine, plan.id)
    assert len(targets) == 2
    version = plan_io.get_version(engine, plan.id, 1)
    assert version is not None
    steps = plan_io.list_steps(engine, version.id)
    assert len(steps) == len(graph.steps)
    for step in steps:
        assert step.primer_set_json != "{}"
    # Target node variants exist.
    with get_session(engine) as session:
        labels = {v.label for v in session.exec(select(Variant)).all()}
    assert {"K2N", "K2N,M4G"} <= labels
    from primut.io import note_io

    assert [n.body for n in note_io.list_notes(engine, "plan", plan.id)] == ["first note"]


def test_load_plan_graph_equals_saved_graph(engine: Engine) -> None:
    graph = _graph()
    plan = _create_planned(engine, graph)
    loaded = plan_io.load_plan_graph(engine, plan.id)
    assert loaded is not None
    # The graph is rebuilt from rows: compare the row-derivable fields.
    assert [
        (s.round_number, s.order_in_round, s.parent_key, s.child_key, s.mutations_added, s.mode, s.status, s.primers)
        for s in loaded.steps
    ] == [
        (s.round_number, s.order_in_round, s.parent_key, s.child_key, s.mutations_added, s.mode, s.status, s.primers)
        for s in graph.steps
    ]
    assert [(t.key, t.label, t.mutations) for t in loaded.targets] == [
        (t.key, t.label, t.mutations) for t in graph.targets
    ]
    assert [(r.round_number, r.step_keys) for r in loaded.rounds] == [
        (r.round_number, r.step_keys) for r in graph.rounds
    ]
    assert [(n.node_id, n.kind, n.label, n.mutations, n.round_number) for n in loaded.nodes] == [
        (n.node_id, n.kind, n.label, n.mutations, n.round_number) for n in graph.nodes
    ]
    assert loaded.estimated_reactions == graph.estimated_reactions
    assert loaded.estimated_rounds == graph.estimated_rounds
    assert loaded.base_plasmid_name == graph.base_plasmid_name == "pET"
    assert loaded.target_cds_name == graph.target_cds_name == "gfp"


def test_load_plan_graph_none_for_legacy_plan(engine: Engine) -> None:
    plan = plan_io.create_draft_plan(
        engine,
        name="Legacy",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
    )
    assert plan_io.load_plan_graph(engine, plan.id) is None


def test_load_plan_graph_unknown_plan_raises(engine: Engine) -> None:
    with pytest.raises(ValueError, match="not found"):
        plan_io.load_plan_graph(engine, 9999)


def test_save_plan_graph_on_draft_replaces_rows(engine: Engine) -> None:
    plan = _create_planned(engine)
    version = plan_io.get_version(engine, plan.id, 1)
    assert version is not None
    # Add a stale extra step/target directly to the version.
    from primut.io.models import Variant as V

    with get_session(engine) as session:
        stale = V(label="STALE", mutations="R5A", plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id)
        session.add(stale)
        session.flush()
        stale_id = stale.id
    plan_io.add_step(
        engine,
        version.id,
        round_number=9,
        parent_variant_id=None,
        child_variant_id=stale_id,
        mutations_added="R5A",
    )
    new_graph = _graph(targets=(("R5A",),))
    updated = plan_io.save_plan_graph(engine, plan.id, new_graph, settings_json='{"k": 1}')
    assert updated.id == version.id
    steps = plan_io.list_steps(engine, version.id)
    assert len(steps) == len(new_graph.steps)
    assert all(s.round_number != 9 for s in steps)
    targets = plan_io.list_targets(engine, plan.id)
    assert len(targets) == 1
    reloaded = plan_io.load_plan_graph(engine, plan.id)
    assert reloaded is not None
    assert [(s.parent_key, s.child_key, s.mutations_added) for s in reloaded.steps] == [
        (s.parent_key, s.child_key, s.mutations_added) for s in new_graph.steps
    ]
    assert [t.key for t in reloaded.targets] == [t.key for t in new_graph.targets]
    refreshed_plan = plan_io.get_plan(engine, plan.id)
    assert refreshed_plan is not None
    stored = json.loads(refreshed_plan.settings_json or "{}")
    assert stored.get("k") == 1 and "graph" not in stored


def test_save_plan_graph_on_active_plan_creates_new_version(engine: Engine) -> None:
    plan = _create_planned(engine)
    plan_io.update_plan_status(engine, plan.id, "active")
    v1 = plan_io.get_version(engine, plan.id, 1)
    assert v1 is not None
    v1_steps = plan_io.list_steps(engine, v1.id)
    from primut.planning.model import ProtocolMode

    new_graph = _graph(mode=ProtocolMode.COLONY_BASED)
    v2 = plan_io.save_plan_graph(engine, plan.id, new_graph)
    assert v2.version == 2
    assert v2.reason == "replan"
    assert v2.parent_version_id == v1.id
    refreshed = plan_io.get_plan(engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 2
    assert len(plan_io.list_steps(engine, v1.id)) == len(v1_steps)
    v2_steps = plan_io.list_steps(engine, v2.id)
    assert len(v2_steps) == len(new_graph.steps)
    assert all(step.mode == "colony_based" for step in v2_steps)


def test_save_plan_graph_rolls_back_on_failure(engine: Engine, monkeypatch) -> None:
    plan = _create_planned(engine)
    before_plan = plan_io.get_plan(engine, plan.id)
    before_settings = before_plan.settings_json if before_plan is not None else None
    with get_session(engine) as session:
        before_steps = len(session.exec(select(PlanStep)).all())
        before_targets = len(session.exec(select(PlanTarget)).all())
        before_variants = len(session.exec(select(Variant)).all())

    def boom(*_args, **_kwargs):
        msg = "disk full"
        raise RuntimeError(msg)

    monkeypatch.setattr(plan_io, "_write_graph_rows", boom)
    with pytest.raises(RuntimeError):
        plan_io.save_plan_graph(engine, plan.id, _graph(targets=(("R5A",),)))
    after = plan_io.get_plan(engine, plan.id)
    assert after is not None and after.settings_json == before_settings
    with get_session(engine) as session:
        assert len(session.exec(select(PlanStep)).all()) == before_steps
        assert len(session.exec(select(PlanTarget)).all()) == before_targets
        assert len(session.exec(select(Variant)).all()) == before_variants


def test_list_available_constructs_filters_status_and_verification(engine: Engine) -> None:
    from primut.planning.model import AvailableConstruct

    plasmid = plasmid_io.create_plasmid(engine, name="pET", sequence=PLASMID_SEQ)
    cds = plasmid_io.add_cds(engine, plasmid.id, name="gfp", start=30, end=30 + len(CDS), is_target=True)
    variant_io.add_variant(engine, "Ach", "K2N", plasmid_id=plasmid.id, cds_id=cds.id, status="achieved")
    variant_io.add_variant(engine, "Seq", "M4G", plasmid_id=plasmid.id, cds_id=cds.id, verification="sequenced")
    variant_io.add_variant(engine, "Plan", "R5A", plasmid_id=plasmid.id, cds_id=cds.id, status="planned")
    variant_io.add_variant(engine, "Other", "V6A", plasmid_id=None, cds_id=None, status="achieved")
    constructs = plan_io.list_available_constructs(engine, base_plasmid_id=plasmid.id, cds_id=cds.id)
    assert all(isinstance(c, AvailableConstruct) for c in constructs)
    labels = {c.variant.label for c in constructs}
    assert "Ach" in labels and "Seq" in labels
    assert "Plan" not in labels
    # Different plasmid/CDS variant excluded.
    assert "Other" not in labels
    ach = next(c for c in constructs if c.variant.label == "Ach")
    assert ach.variant.status == "achieved"
    assert ach.origin == "databank"


def test_plan_targets_progress_counts_achieved_or_verified(engine: Engine) -> None:
    plan = _create_planned(engine)
    assert plan_io.plan_targets_progress(engine, plan.id) == (0, 2)
    variant_io.update_variant(engine, "K2N", status="achieved")
    variant_io.update_variant(engine, "K2N,M4G", verification="sequenced")
    assert plan_io.plan_targets_progress(engine, plan.id) == (2, 2)
    legacy = plan_io.create_draft_plan(
        engine,
        name="Legacy",
        plasmid_name="p2",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
    )
    assert plan_io.plan_targets_progress(engine, legacy.id) == (0, 0)


def test_save_plan_graph_active_plan_keeps_targets(engine: Engine) -> None:
    plan = _create_planned(engine)
    plan_io.update_plan_status(engine, plan.id, "active")
    before_v1 = plan_io.load_plan_graph(engine, plan.id, version=1)
    plan_io.save_plan_graph(engine, plan.id, _graph())
    after_v1 = plan_io.load_plan_graph(engine, plan.id, version=1)
    assert before_v1 is not None and after_v1 is not None
    assert {t.key for t in after_v1.targets} == {t.key for t in before_v1.targets}


def test_save_plan_graph_active_plan_rejects_target_change(engine: Engine) -> None:
    plan = _create_planned(engine)
    plan_io.update_plan_status(engine, plan.id, "active")
    with pytest.raises(ValueError, match="branch"):
        plan_io.save_plan_graph(engine, plan.id, _graph(targets=(("R5A",),)))


def test_save_plan_graph_mid_write_failure_rolls_back(engine: Engine, monkeypatch) -> None:
    plan = _create_planned(engine)
    import primut.io.plan_io as plan_io_module

    calls = {"n": 0}
    original = plan_io_module._upsert_variant

    def flaky(*args, **kwargs):
        calls["n"] += 1
        if calls["n"] >= 2:
            msg = "disk full"
            raise RuntimeError(msg)
        return original(*args, **kwargs)

    monkeypatch.setattr(plan_io_module, "_upsert_variant", flaky)
    from sqlmodel import select

    with get_session(engine) as session:
        before_variants = len(session.exec(select(Variant)).all())
    with pytest.raises(RuntimeError):
        plan_io.save_plan_graph(engine, plan.id, _graph())
    with get_session(engine) as session:
        assert len(session.exec(select(Variant)).all()) == before_variants
