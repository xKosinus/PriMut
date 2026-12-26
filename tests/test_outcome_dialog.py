"""Tests for the outcome dialog and detail-page outcome recording wiring."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance, targets=(("K2N", "M4G"),)):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, PrimerSettings, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 30 + len(CDS), 1, 2),
            targets=tuple(TargetVariant("", t) for t in targets),
            primer_settings=PrimerSettings(),
        )
    )
    return plan_io.create_planned_draft(
        app_instance.engine,
        name="Draft",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
        graph=graph,
    )


def _set_combo(combo, value: str) -> None:
    index = combo.findData(value)
    assert index >= 0
    combo.setCurrentIndex(index)


def test_outcome_dialog_achieved(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io, variant_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    assert set(dialog._mutation_checks) == {"K2N", "M4G"}
    assert dialog.present_mutations() == []
    _set_combo(dialog._outcome_combo, "achieved")
    dialog._mutation_checks["K2N"].setChecked(True)
    dialog._mutation_checks["M4G"].setChecked(True)
    result = dialog.save()
    assert result is not None
    outcome_row, outcome_result, salvage = result
    assert outcome_row.outcome == "achieved"
    assert outcome_result.step_status == "achieved"
    assert salvage is None
    refreshed = plan_io.get_step(app_instance.engine, step.id)
    assert refreshed is not None and refreshed.status == "achieved"
    child = variant_io.get_variant_by_id(app_instance.engine, step.child_variant_id)
    assert child is not None and child.status == "achieved"


def test_outcome_dialog_partial_with_salvage(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io, variant_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    _set_combo(dialog._outcome_combo, "partial")
    assert dialog._salvage_check.isEnabled() is False
    dialog._mutation_checks["K2N"].setChecked(True)
    # The clone exists physically, so no sequencing is needed and the databank entry is ticked by default.
    assert dialog._salvage_check.isEnabled() is True
    assert dialog._salvage_check.isChecked() is True
    dialog._salvage_label_edit.setText("V1s")
    result = dialog.save()
    assert result is not None
    outcome_row, outcome_result, salvage = result
    assert outcome_row.outcome == "partial"
    assert outcome_result.step_status == "partial"
    assert salvage is not None
    assert salvage.label == "V1s"
    assert salvage.mutations == "K2N"
    assert salvage.status == "salvage"
    child = variant_io.get_variant_by_id(app_instance.engine, step.child_variant_id)
    assert child is not None and child.status == "planned"


def test_outcome_dialog_achieved_missing_mutation_rejected(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    _set_combo(dialog._outcome_combo, "achieved")
    dialog._mutation_checks["K2N"].setChecked(True)
    assert dialog.save() is None
    assert dialog._error_label.text()
    refreshed = plan_io.get_step(app_instance.engine, step.id)
    assert refreshed is not None and refreshed.status == "planned"


def test_detail_page_rounds_record_outcome(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Rounds")
    assert page._rounds_table.rowCount() == 1
    assert page._rounds_outcome_button.isEnabled() is False
    page._rounds_table.selectRow(0)
    assert page._rounds_outcome_button.isEnabled() is True
    page._rounds_outcome_button.click()
    dialog = page._outcome_dialog
    assert isinstance(dialog, OutcomeDialog)
    _set_combo(dialog._outcome_combo, "achieved")
    dialog._mutation_checks["K2N"].setChecked(True)
    dialog._mutation_checks["M4G"].setChecked(True)
    dialog.save()
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    assert plan_io.get_step(app_instance.engine, step.id).status == "achieved"
    assert page._rounds_table.item(0, 5).text() == "achieved"
    assert "completed" in page._rounds_status_label.text().lower()


def test_detail_page_overview_record_outcome_and_completion(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance, targets=(("K2N",), ("K2N", "M4G")))
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert page._record_outcome_button.isEnabled() is True
    page._record_outcome_button.click()
    dialog = page._outcome_dialog
    assert isinstance(dialog, OutcomeDialog)
    _set_combo(dialog._outcome_combo, "achieved")
    for box in dialog._mutation_checks.values():
        box.setChecked(True)
    dialog.save()
    # Open the dialog again for the remaining planned step.
    page._record_outcome_button.click()
    dialog = page._outcome_dialog
    _set_combo(dialog._outcome_combo, "achieved")
    for box in dialog._mutation_checks.values():
        box.setChecked(True)
    dialog.save()
    assert "completed" in page._overview_status.text()
    assert plan_io.get_plan(app_instance.engine, plan.id).status == "completed"

    # Archived plan cannot record outcomes.
    plan_io.update_plan_status(app_instance.engine, plan.id, "archived")
    page.show_plan(plan.id)
    assert page._record_outcome_button.isEnabled() is False


def test_outcome_dialog_error_label_uses_palette_error_colour(app_instance, qapp) -> None:
    from PySide6.QtGui import QPalette

    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    _set_combo(dialog._outcome_combo, "achieved")
    dialog._mutation_checks["K2N"].setChecked(True)
    assert dialog.save() is None
    assert "crimson" not in dialog._error_label.styleSheet()
    palette_error = app_instance.active_palette.error
    assert palette_error in dialog._error_label.styleSheet()
    color = dialog._error_label.palette().color(QPalette.ColorRole.WindowText)
    assert color.isValid()
