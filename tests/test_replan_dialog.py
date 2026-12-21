"""Tests for the re-plan dialog and plan lifecycle helpers."""

from __future__ import annotations

import json

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned_draft(app_instance, name: str = "Draft"):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, PrimerSettings, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 30 + len(CDS), 1, 2),
            targets=(TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G"))),
            primer_settings=PrimerSettings(),
        )
    )
    return plan_io.create_planned_draft(
        app_instance.engine,
        name=name,
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
        settings_json=json.dumps({"max_primer_groups_per_step": 1}),
    )


def test_replan_dialog_draft_save_replaces_version_one(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    dialog = RePlanDialog(app_instance, plan.id)
    review = dialog.review
    assert review.graph() is not None
    review._pairs_spin.setValue(2)
    graph = review.replan()
    assert graph is not None
    version = dialog.save()
    assert version is not None
    assert version.version == 1
    saved = plan_io.load_plan_graph(app_instance.engine, plan.id)
    assert saved is not None
    assert saved.settings.primer_pairs_per_reaction == 2
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None
    stored = json.loads(refreshed.settings_json)
    assert stored.get("max_primer_groups_per_step") == 2


def test_replan_dialog_reject_leaves_db_unchanged(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    before = plan_io.load_plan_graph(app_instance.engine, plan.id)
    dialog = RePlanDialog(app_instance, plan.id)
    dialog.review._pairs_spin.setValue(2)
    dialog.review.replan()
    dialog.reject()
    after = plan_io.load_plan_graph(app_instance.engine, plan.id)
    assert after is not None and before is not None
    assert after.to_dict() == before.to_dict()


def test_replan_dialog_active_plan_creates_version_two(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    plan_io.update_plan_status(app_instance.engine, plan.id, "active")
    dialog = RePlanDialog(app_instance, plan.id)
    dialog.review._pairs_spin.setValue(2)
    dialog.review.replan()
    version = dialog.save()
    assert version is not None
    assert version.version == 2
    assert version.reason == "replan"
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 2


def test_activate_plan_sets_status_active(app_instance) -> None:
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    activated = plan_io.activate_plan(app_instance.engine, plan.id)
    assert activated is not None and activated.status == "active"


def test_complete_if_done_only_when_all_targets_achieved(app_instance) -> None:
    from primut.io import plan_io, variant_io

    plan = _planned_draft(app_instance)
    plan_io.activate_plan(app_instance.engine, plan.id)
    partial = plan_io.complete_if_done(app_instance.engine, plan.id)
    assert partial is not None and partial.status == "active"
    variant_io.update_variant(app_instance.engine, "K2N", status="achieved")
    variant_io.update_variant(app_instance.engine, "K2N,M4G", verification="sequenced")
    done = plan_io.complete_if_done(app_instance.engine, plan.id)
    assert done is not None and done.status == "completed"
