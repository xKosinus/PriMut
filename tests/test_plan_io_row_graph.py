"""Tests that plan graphs are rebuilt from relational rows only (no graph JSON)."""

from __future__ import annotations

import json

from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io import plan_io, variant_io
from primut.io.db import get_session
from primut.io.models import MutagenesisPlan, Variant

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


def _graph(targets, **kwargs):
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    inp = PlannerInput(
        base_plasmid=_plasmid_ref(),
        target_cds=_cds_ref(),
        targets=tuple(TargetVariant("", t) for t in targets),
        **kwargs,
    )
    return plan(inp)


def _planned(engine: Engine, targets=(("K2N",), ("K2N", "M4G")), **kwargs):
    graph = _graph(targets, **kwargs)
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
        settings_json=json.dumps({"max_primer_groups_per_step": 1, "mode": "standard", "label_prefix": ""}),
    )


def test_no_graph_key_in_settings_json(engine: Engine) -> None:
    plan = _planned(engine)
    stored = json.loads(plan.settings_json or "{}")
    assert "graph" not in stored
    assert stored.get("max_primer_groups_per_step") == 1


def test_row_graph_round_trip_with_intermediate(engine: Engine) -> None:
    targets = (("K2N", "M4G"), ("K2N", "R5A"))
    graph = _graph(targets)
    plan = _planned(engine, targets)
    loaded = plan_io.load_plan_graph(engine, plan.id)
    assert loaded is not None
    assert [(s.round_number, s.parent_key, s.child_key, s.mutations_added) for s in loaded.steps] == [
        (s.round_number, s.parent_key, s.child_key, s.mutations_added) for s in graph.steps
    ]
    assert loaded.estimated_reactions == graph.estimated_reactions
    assert loaded.estimated_rounds == graph.estimated_rounds
    assert [t.key for t in loaded.targets] == [t.key for t in graph.targets]
    assert [t.label for t in loaded.targets] == [t.label for t in graph.targets]
    assert [(r.round_number, r.step_keys) for r in loaded.rounds] == [
        (r.round_number, r.step_keys) for r in graph.rounds
    ]
    kinds = {n.node_id: n.kind for n in loaded.nodes}
    assert kinds[""] == "root"
    assert kinds["K2N"] == "intermediate"
    assert kinds["K2N,M4G"] == "target"
    assert kinds["K2N,R5A"] == "target"
    # Primers survive via primer_set_json.
    for loaded_step, planned_step in zip(loaded.steps, graph.steps, strict=True):
        assert loaded_step.primers == planned_step.primers
        assert loaded_step.mode == planned_step.mode
        assert loaded_step.status == planned_step.status
    assert loaded.settings.max_nt_changes == graph.settings.max_nt_changes
    assert loaded.base_plasmid_name == "pET"
    assert loaded.target_cds_name == "gfp"


def test_row_graph_has_reuse_record(engine: Engine) -> None:
    plan = _planned(engine, targets=(("K2N",), ("K2N", "M4G")))
    # Make the planned K2N variant achieved, then re-plan with it available for reuse.
    updated = variant_io.update_variant(engine, "K2N", status="achieved")
    assert updated is not None
    from primut.planning.model import AvailableConstruct, VariantRef

    available = (AvailableConstruct(VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank"), "databank"),)
    graph = _graph((("K2N",), ("K2N", "M4G")), available_constructs=available)
    plan_io.save_plan_graph(engine, plan.id, graph)
    loaded = plan_io.load_plan_graph(engine, plan.id)
    assert loaded is not None
    assert [s.child_key for s in loaded.steps] == ["K2N,M4G"]
    assert loaded.steps[0].parent_key == "K2N"
    kinds = {n.node_id: n.kind for n in loaded.nodes}
    assert kinds["K2N"] == "target"
    reuse = {r.construct_key: r for r in loaded.reuse}
    assert "K2N" in reuse
    assert reuse["K2N"].reactions_saved >= 1
    assert "K2N,M4G" in reuse["K2N"].reused_by


def test_legacy_graph_json_key_is_ignored(engine: Engine) -> None:
    plan = _planned(engine)
    graph = _graph((("K2N",), ("K2N", "M4G")))
    tampered = graph.to_dict()
    tampered["estimated_reactions"] = 999
    with get_session(engine) as session:
        row = session.get(MutagenesisPlan, plan.id)
        assert row is not None
        stored = json.loads(row.settings_json or "{}")
        stored["graph"] = tampered
        row.settings_json = json.dumps(stored)
        session.add(row)
    version = plan_io.get_version(engine, plan.id, 1)
    assert version is not None
    loaded = plan_io.load_plan_graph(engine, plan.id)
    assert loaded is not None
    assert loaded.estimated_reactions == len(plan_io.list_steps(engine, version.id))
    assert loaded.estimated_reactions != 999


def test_amend_version_graph_has_superseded_node_and_fork_root(engine: Engine) -> None:
    from primut.planning.amend import AmendInput, amend
    from primut.planning.model import TargetVariant, VariantRef

    plan = _planned(engine, targets=(("K2N",), ("K2N", "M4G")))
    plan_io.activate_plan(engine, plan.id)
    version1 = plan_io.get_version(engine, plan.id, 1)
    assert version1 is not None
    with get_session(engine) as session:
        k2n_variant = session.exec(select(Variant).where(Variant.mutations == "K2N")).first()
        target_variant = session.exec(select(Variant).where(Variant.mutations == "K2N,M4G")).first()
    assert k2n_variant is not None and target_variant is not None
    steps = plan_io.list_steps(engine, version1.id)
    failed = next(s for s in steps if s.child_variant_id == target_variant.id)
    restart = VariantRef("K2N", k2n_variant.label, ("K2N",), "achieved", "databank")
    result = amend(
        AmendInput(
            plan_ref=str(plan.id),
            plasmid=_plasmid_ref(),
            cds=_cds_ref(),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
            base_version_id=version1.id or 0,
            failed_step_key="K2N,M4G",
            failed_step_parent_key="K2N",
            failed_step_mutations=("M4G",),
            restart=restart,
            known_descendant_keys=("K2N,M4G", "R5A"),
        )
    )
    version2, _amendment = plan_io.apply_amendment(
        engine,
        plan_id=plan.id,
        base_version_id=version1.id or 0,
        failed_step_id=failed.id or 0,
        restart_variant_id=k2n_variant.id,
        result=result,
    )
    loaded2 = plan_io.load_plan_graph(engine, plan.id, version=2)
    assert loaded2 is not None
    assert loaded2.root.key == "K2N"
    superseded = [n for n in loaded2.nodes if n.status == "superseded"]
    assert any(n.node_id == "R5A" for n in superseded)
    # Version 1 still loads its own steps.
    loaded1 = plan_io.load_plan_graph(engine, plan.id, version=1)
    assert loaded1 is not None
    assert {s.child_key for s in loaded1.steps} == {s.child_key for s in loaded1.steps}
    assert len(loaded1.steps) == len(steps)
    assert version2.version == 2


def test_legacy_draft_without_targets_returns_none(engine: Engine) -> None:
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


def test_zero_step_branch_with_target_loads_graph(engine: Engine) -> None:
    from primut.planning.branch import BranchInput, branch
    from primut.planning.model import TargetVariant, VariantRef

    plan = _planned(engine, targets=(("K2N", "M4G"),))
    # Branch from a fork equal to its only target: 0 steps, target satisfied by the fork.
    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    graph = branch(
        BranchInput(plasmid=_plasmid_ref(), cds=_cds_ref(), fork=k2n, targets=(TargetVariant("", ("K2N",)),))
    )
    assert graph.steps == ()
    k2n_variant = variant_io.add_variant(
        engine, "K2N-fork", "K2N", plasmid_id=plan.base_plasmid_id, cds_id=plan.target_cds_id, status="achieved"
    )
    assert k2n_variant.id is not None
    branch_plan = plan_io.create_branch_plan(
        engine, parent_plan_id=plan.id, fork_variant_id=k2n_variant.id, name="Zero step", graph=graph
    )
    loaded = plan_io.load_plan_graph(engine, branch_plan.id)
    assert loaded is not None
    assert loaded.steps == ()
    assert any(t.key == "K2N" for t in loaded.targets)
    assert loaded.root.key == "K2N"


def test_row_graph_node_status_reflects_step_partial_outcome(engine: Engine) -> None:
    from primut.io import variant_io

    plan = _planned(engine, targets=(("K2N", "M4G"),))
    step = plan_io.current_version_steps(engine, plan.id)[0]
    plan_io.activate_plan(engine, plan.id)
    plan_io.record_outcome_and_apply(
        engine, step.id, outcome="partial", observed_mutations="K2N", sequence_verified=True
    )
    loaded = plan_io.load_plan_graph(engine, plan.id)
    assert loaded is not None
    node = next(n for n in loaded.nodes if n.node_id != "")
    assert node.status == "partial"
    _ = variant_io
