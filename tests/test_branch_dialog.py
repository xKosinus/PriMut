"""Tests for the branch dialog and its detail-page/dashboard wiring."""

from __future__ import annotations

from primut.io import plan_io, variant_io

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned_with_achieved(app_instance):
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
    plan_row = plan_io.create_planned_draft(
        app_instance.engine,
        name="Parent",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
    )
    plan_io.update_plan_status(app_instance.engine, plan_row.id, "active")
    engine = app_instance.engine
    k2n_variant = None
    for step in plan_io.current_version_steps(engine, plan_row.id):
        child = variant_io.get_variant_by_id(engine, step.child_variant_id)
        if child is not None and child.mutations == "K2N":
            k2n_variant = child
            plan_io.record_outcome_and_apply(engine, step.id, outcome="achieved", observed_mutations="K2N")
    assert k2n_variant is not None
    return plan_row, k2n_variant


def test_branch_dialog_options_and_preview(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    dialog = BranchDialog(app_instance, plan.id)
    options = dialog.fork_options()
    assert any("Base plasmid" in opt for opt in options)
    assert any("K2N" in opt for opt in options)
    assert dialog.selected_fork_id() is None
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    assert dialog.selected_fork_id() == k2n.id
    dialog.target_table.set_text("K2N,M4G")
    dialog.replan()
    graph = dialog.graph()
    assert graph is not None
    assert graph.root.key == "K2N"
    assert graph.estimated_reactions == 1


def test_branch_dialog_save_creates_branch_plan(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    parent_steps_before = len(plan_io.current_version_steps(app_instance.engine, plan.id))
    dialog = BranchDialog(app_instance, plan.id)
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    dialog.target_table.set_text("K2N,M4G")
    dialog.replan()
    branch = dialog.save()
    assert branch is not None
    assert branch.id != plan.id
    assert branch.parent_plan_id == plan.id
    assert branch.fork_variant_id == k2n.id
    assert branch.status == "draft"
    assert branch.name == "Parent branch"
    assert len(plan_io.list_targets(app_instance.engine, branch.id)) == 1
    steps = plan_io.current_version_steps(app_instance.engine, branch.id)
    assert len(steps) == 1
    assert len(plan_io.current_version_steps(app_instance.engine, plan.id)) == parent_steps_before
    assert plan_io.list_branch_plans(app_instance.engine, plan.id) == [branch]


def test_branch_dialog_invalid_target_rejected(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    dialog = BranchDialog(app_instance, plan.id)
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    dialog.target_table.set_text("R5A")
    assert dialog.save() is None
    assert dialog._error_label.text()
    assert plan_io.list_branch_plans(app_instance.engine, plan.id) == []


def test_branch_dialog_reject_leaves_db_unchanged(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    dialog = BranchDialog(app_instance, plan.id)
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    dialog.target_table.set_text("K2N,M4G")
    dialog.reject()
    assert plan_io.list_branch_plans(app_instance.engine, plan.id) == []


def test_branch_dialog_preselects_fork_key(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    dialog = BranchDialog(app_instance, plan.id, fork_variant_key="K2N")
    assert dialog.selected_fork_id() == k2n.id


def test_detail_page_branch_wiring_and_history(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert page._branch_button.isEnabled() is True
    page._branch_button.click()
    dialog = page._branch_dialog
    assert isinstance(dialog, BranchDialog)
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    dialog.target_table.set_text("K2N,M4G")
    dialog.replan()
    branch = dialog.save()
    assert branch is not None
    # Parent page reloaded; History lists the branch.
    assert "Branch" in page._history_label.text()
    assert branch.name in page._history_label.text()


def test_detail_page_branch_from_node(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Graph")
    page._on_node_selected("K2N")
    assert page._branch_node_button.isEnabled() is True
    page._branch_node_button.click()
    dialog = page._branch_dialog
    assert isinstance(dialog, BranchDialog)
    assert dialog.selected_fork_id() == k2n.id


def test_dashboard_shows_branch_subtitle(app_instance, qapp) -> None:
    from primut.gui.dialogs import BranchDialog

    plan, k2n = _planned_with_achieved(app_instance)
    dialog = BranchDialog(app_instance, plan.id)
    dialog._fork_combo.setCurrentIndex(dialog._fork_combo.findData(k2n.id))
    dialog.target_table.set_text("K2N,M4G")
    dialog.replan()
    dialog.save()
    page = app_instance._page("DashboardPage")
    page.refresh()
    rows = {row["name"]: row for row in page.plan_rows()}
    assert "Parent branch" in rows
    assert "branch of Parent" in rows["Parent branch"]["subtitle"]
    assert "branch of" not in rows["Parent"]["subtitle"]
