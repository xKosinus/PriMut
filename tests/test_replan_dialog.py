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


def _target_labels(app_instance, plan_id: int) -> list[str]:
    from primut.io import plan_io, variant_io

    labels = []
    for row in plan_io.list_targets(app_instance.engine, plan_id):
        variant = variant_io.get_variant_by_id(app_instance.engine, row.variant_id)
        assert variant is not None
        labels.append(variant.label)
    return labels


def test_replan_dialog_edits_targets_of_active_plan(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog
    from primut.io import plan_io, variant_io

    plan = _planned_draft(app_instance)
    plan_io.update_plan_status(app_instance.engine, plan.id, "active")
    variant_io.update_variant(app_instance.engine, "K2N,M4G", status="achieved")
    dialog = RePlanDialog(app_instance, plan.id)
    assert dialog._targets_edit.toPlainText().splitlines() == ["K2N", "K2N, M4G"]

    dialog._targets_edit.setPlainText("K2N\nR5A")
    assert dialog._apply_targets()
    status = dialog._targets_status.text()
    assert "1 kept, 1 added, 1 removed" in status
    assert "already built" in status and "K2N,M4G" in status

    version = dialog.save()
    assert version is not None and version.version == 2
    assert "K2N" in _target_labels(app_instance, plan.id)
    assert "K2N,M4G" not in _target_labels(app_instance, plan.id)
    assert len(_target_labels(app_instance, plan.id)) == 2
    # The removed target stays in the databank, still achieved.
    removed = variant_io.get_variant(app_instance.engine, "K2N,M4G")
    assert removed is not None and removed.status == "achieved"


def test_replan_dialog_changes_number_of_variants(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog

    plan = _planned_draft(app_instance)
    dialog = RePlanDialog(app_instance, plan.id)
    dialog._targets_edit.setPlainText("K2N\nK2N, M4G\nR5A\nV6L")
    assert dialog.save() is not None
    assert len(_target_labels(app_instance, plan.id)) == 4


def test_replan_dialog_invalid_targets_block_save(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    plan_io.update_plan_status(app_instance.engine, plan.id, "active")
    dialog = RePlanDialog(app_instance, plan.id)
    dialog._targets_edit.setPlainText("K2N\nnot-a-mutation")
    assert not dialog._apply_targets()
    assert dialog.save() is None
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 1
    assert len(_target_labels(app_instance, plan.id)) == 2


def test_save_plan_graph_still_rejects_target_change_by_default(app_instance) -> None:
    import pytest

    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
    from primut.planning.planner import plan

    plan_row = _planned_draft(app_instance)
    plan_io.update_plan_status(app_instance.engine, plan_row.id, "active")
    other = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 30 + len(CDS), 1, 2),
            targets=(TargetVariant("", ("R5A",)),),
        )
    )
    with pytest.raises(ValueError, match="target set"):
        plan_io.save_plan_graph(app_instance.engine, plan_row.id, other)
