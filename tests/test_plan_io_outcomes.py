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


def _replan_with_history(engine: Engine, plan, targets):
    from primut.io import plan_io as io

    p = io.get_plan(engine, plan.id)
    available = tuple(io.list_available_constructs(engine, base_plasmid_id=p.base_plasmid_id, cds_id=p.target_cds_id))
    graph = _graph(targets, available_constructs=available, document_history=True)
    return io.save_plan_graph(engine, plan.id, graph, allow_target_change=True)


def test_replan_lists_every_round_with_achieved_status(engine: Engine) -> None:
    plan = _planned(engine)
    plan_io.activate_plan(engine, plan.id)
    k2n = _by_mutations(engine, "K2N")
    k2n_step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == k2n.id)
    plan_io.record_outcome_and_apply(
        engine, k2n_step.id, outcome="achieved", observed_mutations="K2N", sequence_verified=True, clone_label="c7"
    )

    # A forgotten variant is added: K2N+M4G stays, K2N+R5A is new.
    version = _replan_with_history(engine, plan, (("K2N",), ("K2N", "M4G"), ("K2N", "R5A")))

    steps = plan_io.list_steps(engine, version.id)
    by_child = {_label(engine, s.child_variant_id): s for s in steps}
    assert set(by_child) == {"K2N", "K2N,M4G", "K2N,R5A"}
    assert by_child["K2N"].status == "achieved"  # round 0 is documented, not dropped
    assert by_child["K2N"].round_number == 0
    assert by_child["K2N,M4G"].status == "planned" and by_child["K2N,M4G"].round_number == 1
    assert by_child["K2N,R5A"].status == "planned"
    # The recorded outcome (clone, sequencing) travels with the documented step.
    carried = plan_io.get_outcome(engine, by_child["K2N"].id)
    assert carried is not None and carried.clone_label == "c7" and carried.sequence_verified
    # Planning never creates achieved databank rows: only the real clone is achieved.
    achieved = {v.mutations for v in variant_io.search_variants(engine, status="achieved")} | {
        v.mutations for v in variant_io.search_variants(engine, status="verified")
    }
    assert achieved == {"K2N"}


def _label(engine: Engine, variant_id: int) -> str:
    variant = variant_io.get_variant_by_id(engine, variant_id)
    assert variant is not None
    return variant.mutations


def _planned_two_rounds(engine: Engine):
    return _planned(engine, targets=(("K2N",), ("K2N", "M4G", "R5A")))


def _record_k2n(engine: Engine, plan) -> None:
    k2n = _by_mutations(engine, "K2N")
    step = next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == k2n.id)
    plan_io.record_outcome_and_apply(engine, step.id, outcome="achieved", observed_mutations="K2N")


def _second_step(engine: Engine, plan):
    target = _by_mutations(engine, "K2N,M4G,R5A")
    return next(s for s in _steps(engine, plan.id).values() if s.child_variant_id == target.id)


def test_failed_mutation_is_removed_and_the_clone_goes_into_the_databank(engine: Engine) -> None:
    from primut.io import databank_io

    plan = _planned_two_rounds(engine)
    _record_k2n(engine, plan)
    step = _second_step(engine, plan)
    # M4G worked, R5A failed (no sequencing needed: the clone exists physically).
    _row, _result, salvage = plan_io.record_outcome_and_apply(
        engine, step.id, outcome="partial", observed_mutations="M4G"
    )
    assert salvage is not None
    assert salvage.status == "salvage"
    assert salvage.mutations == "K2N,M4G"  # parent mutations plus what worked; R5A is gone
    assert salvage.verification == "none"
    assert salvage.dna == apply_mutations_in_cds(
        PLASMID_SEQ, [parse_mutation("K2N"), parse_mutation("M4G")], 30, 30 + len(CDS)
    )
    listed = {v.mutations for v in databank_io.search_variants(engine)}
    assert "K2N,M4G" in listed  # real clone
    assert "K2N,M4G,R5A" not in listed  # the failed target never enters the databank


def test_salvage_can_be_opted_out_and_all_failed_creates_nothing(engine: Engine) -> None:
    plan = _planned_two_rounds(engine)
    _record_k2n(engine, plan)
    step = _second_step(engine, plan)
    _row, _result, salvage = plan_io.record_outcome_and_apply(
        engine, step.id, outcome="partial", observed_mutations="M4G", create_salvage=False
    )
    assert salvage is None
    assert not [v for v in variant_io.search_variants(engine) if v.status == "salvage"]


def test_failed_step_adds_nothing_to_the_databank(engine: Engine) -> None:
    from primut.io import databank_io

    plan = _planned_two_rounds(engine)
    _record_k2n(engine, plan)
    step = _second_step(engine, plan)
    _row, _result, salvage = plan_io.record_outcome_and_apply(engine, step.id, outcome="failed")
    assert salvage is None
    assert {v.mutations for v in databank_io.search_variants(engine)} == {"K2N"}


def test_repeated_partial_does_not_duplicate_the_construct(engine: Engine) -> None:
    plan = _planned_two_rounds(engine)
    _record_k2n(engine, plan)
    step = _second_step(engine, plan)
    first = plan_io.record_outcome_and_apply(engine, step.id, outcome="partial", observed_mutations="M4G")[2]
    second = plan_io.record_outcome_and_apply(engine, step.id, outcome="partial", observed_mutations="M4G")[2]
    assert first is not None and second is not None and first.id == second.id


def test_databank_hides_planned_variants_but_not_hand_added_ones(engine: Engine) -> None:
    from primut.io import databank_io

    _planned_two_rounds(engine)
    assert databank_io.search_variants(engine) == []  # nothing was built yet
    assert len(variant_io.search_variants(engine)) == 2  # the plan still has its planned variants
    variant_io.add_variant(engine, "manual", "K2N")  # a variant the user added themselves stays visible
    assert [v.label for v in databank_io.search_variants(engine)] == ["manual"]


def test_salvage_is_reusable_by_the_next_plan(engine: Engine) -> None:
    plan = _planned_two_rounds(engine)
    _record_k2n(engine, plan)
    plan_io.record_outcome_and_apply(engine, _second_step(engine, plan).id, outcome="partial", observed_mutations="M4G")
    p = plan_io.get_plan(engine, plan.id)
    keys = {
        c.variant.key
        for c in plan_io.list_available_constructs(engine, base_plasmid_id=p.base_plasmid_id, cds_id=p.target_cds_id)
    }
    assert "K2N,M4G" in keys


# --- signing the final variant: achieved / failed / skipped, traced back through the graph ---------


def _chain(engine: Engine):
    """Plan a chain WT -> M4G -> K2N,M4G -> K2N,M4G,R5A (the sequenced final variant) plus the target K2N."""
    plan = _planned(engine, targets=(("K2N",), ("K2N", "M4G"), ("K2N", "M4G", "R5A")))
    plan_io.activate_plan(engine, plan.id)
    steps = {_label(engine, s.child_variant_id): s for s in _steps(engine, plan.id).values()}
    return plan, steps


def _databank(engine: Engine) -> dict[str, str]:
    from primut.io import databank_io

    return {v.mutations: v.status for v in databank_io.search_variants(engine)}


def _status(engine: Engine, plan, label: str) -> str:
    return {_label(engine, s.child_variant_id): s.status for s in _steps(engine, plan.id).values()}[label]


FINAL = "K2N,M4G,R5A"


def test_final_variant_achieved_marks_the_whole_path(engine: Engine) -> None:
    plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(engine, steps[FINAL].id, outcome="achieved", clone_label="c1")
    assert [status for _id, status in result.steps] == ["achieved"] * 3
    assert result.actual == ("K2N", "M4G", "R5A")
    # The final variant is sequenced; the intermediates are derived (achieved, not sequenced).
    assert _databank(engine) == {"M4G": "achieved", "K2N,M4G": "achieved", FINAL: "verified"}
    assert plan_io.get_plan(engine, plan.id).status == "active"  # target K2N is still open
    plan_io.record_variant_outcome(engine, steps["K2N"].id, outcome="achieved")
    assert plan_io.get_plan(engine, plan.id).status == "completed"


def test_failed_mutation_is_traced_to_the_intermediates(engine: Engine) -> None:
    plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(
        engine, steps[FINAL].id, outcome="failed", failed_mutations=["M4G"], clone_label="c9"
    )
    # M4G (step 1) gained nothing; K2N and R5A still worked on top of it.
    assert [status for _id, status in result.steps] == ["failed", "partial", "partial"]
    assert result.actual == ("K2N", "R5A")
    assert result.clone is not None and result.clone.status == "salvage"
    assert result.clone.verification == "sequenced"
    assert result.clone.mutations == "K2N,R5A"
    assert result.clone.dna == apply_mutations_in_cds(
        PLASMID_SEQ, [parse_mutation("K2N"), parse_mutation("R5A")], 30, 30 + len(CDS)
    )
    # The derived intermediate clone K2N is exactly the plan's own target K2N: it counts as achieved.
    assert _databank(engine) == {"K2N": "achieved", "K2N,R5A": "salvage"}
    assert _status(engine, plan, "K2N") == "achieved"
    assert plan_io.get_plan(engine, plan.id).status == "active"
    outcomes = plan_io.list_step_outcomes(engine, steps[FINAL].plan_version_id)
    final = outcomes[steps[FINAL].id]
    assert final.outcome == "partial" and final.observed_mutations == "K2N,R5A" and final.clone_label == "c9"


def test_failed_late_mutation_keeps_the_earlier_clones(engine: Engine) -> None:
    _plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(engine, steps[FINAL].id, outcome="failed", failed_mutations=["K2N"])
    # M4G worked, K2N gained nothing, R5A worked.
    assert [status for _id, status in result.steps] == ["achieved", "partial", "partial"]
    assert result.actual == ("M4G", "R5A")
    assert _databank(engine) == {"M4G": "achieved", "M4G,R5A": "salvage"}
    sequenced = {v.mutations for v in variant_io.search_variants(engine) if v.verification == "sequenced"}
    assert sequenced == {"M4G,R5A"}  # only the signed variant was sequenced


def test_everything_failed_adds_nothing(engine: Engine) -> None:
    _plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(
        engine, steps[FINAL].id, outcome="failed", failed_mutations=["K2N", "M4G", "R5A"]
    )
    assert [status for _id, status in result.steps] == ["failed"] * 3
    assert result.clone is None and result.actual == ()
    assert _databank(engine) == {}


def test_signing_validates_the_selection(engine: Engine) -> None:
    import pytest

    _plan, steps = _chain(engine)
    step = steps[FINAL].id
    with pytest.raises(ValueError, match="at least one failed mutation"):
        plan_io.record_variant_outcome(engine, step, outcome="failed")
    with pytest.raises(ValueError, match="not introduced"):
        plan_io.record_variant_outcome(engine, step, outcome="failed", failed_mutations=["T9S"])
    with pytest.raises(ValueError, match="invalid outcome"):
        plan_io.record_variant_outcome(engine, step, outcome="partial")


def test_skipped_only_touches_the_signed_step(engine: Engine) -> None:
    plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(engine, steps[FINAL].id, outcome="skipped")
    assert result.steps == ((steps[FINAL].id, "skipped"),)
    statuses = {_label(engine, s.child_variant_id): s.status for s in _steps(engine, plan.id).values()}
    assert statuses == {"K2N": "planned", "M4G": "planned", "K2N,M4G": "planned", FINAL: "skipped"}
    assert _databank(engine) == {}


def test_resigning_replaces_the_earlier_result_and_warns_on_conflicts(engine: Engine) -> None:
    _plan, steps = _chain(engine)
    final = steps[FINAL].id
    plan_io.record_variant_outcome(engine, final, outcome="failed", failed_mutations=["M4G"])
    again = plan_io.record_variant_outcome(engine, final, outcome="achieved")
    assert [status for _id, status in again.steps] == ["achieved"] * 3
    assert again.warnings  # the step to M4G was recorded as failed before
    assert {v.mutations: v.status for v in variant_io.search_variants(engine)}[FINAL] == "verified"


def test_failed_final_offers_the_real_clone_as_restart_point(engine: Engine) -> None:
    plan, steps = _chain(engine)
    final = steps[FINAL].id
    plan_io.record_variant_outcome(engine, final, outcome="failed", failed_mutations=["M4G"])
    candidates = plan_io.restart_candidates(engine, plan.id, final)
    assert ("K2N", "R5A") in {c.mutations for c in candidates}


def test_failed_mutations_can_be_prefilled(engine: Engine) -> None:
    _plan, steps = _chain(engine)
    final = steps[FINAL].id
    assert plan_io.recorded_failed_mutations(engine, final) == []
    plan_io.record_variant_outcome(engine, final, outcome="failed", failed_mutations=["K2N", "R5A"])
    assert plan_io.recorded_failed_mutations(engine, final) == ["K2N", "R5A"]


def test_only_the_last_mutation_failed_makes_the_final_partial(engine: Engine) -> None:
    """Signing just R5A as failed: the other mutations of the variant are achieved, so it is partial, not failed."""
    plan, steps = _chain(engine)
    result = plan_io.record_variant_outcome(engine, steps[FINAL].id, outcome="failed", failed_mutations=["R5A"])
    assert [status for _id, status in result.steps] == ["achieved", "achieved", "partial"]
    assert _status(engine, plan, FINAL) == "partial"
    assert result.actual == ("K2N", "M4G")
    # The clone is the existing intermediate K2N,M4G: no duplicate salvage row.
    assert result.clone is not None and result.clone.mutations == "K2N,M4G" and result.clone.status == "verified"
    assert [v.mutations for v in variant_io.search_variants(engine) if v.mutations == "K2N,M4G"] == ["K2N,M4G"]
    assert _databank(engine) == {"M4G": "achieved", "K2N,M4G": "verified"}
