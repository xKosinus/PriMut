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
    assert [dialog._outcome_combo.itemData(i) for i in range(dialog._outcome_combo.count())] == [
        "achieved",
        "failed",
        "skipped",
    ]
    _set_combo(dialog._outcome_combo, "achieved")
    result = dialog.save()
    assert result is not None and result.steps[-1][1] == "achieved"
    refreshed = plan_io.get_step(app_instance.engine, step.id)
    assert refreshed is not None and refreshed.status == "achieved"
    child = variant_io.get_variant_by_id(app_instance.engine, step.child_variant_id)
    assert child is not None and child.status == "verified"  # the signed variant is sequenced


def test_outcome_dialog_failed_shows_all_mutations_and_previews_the_clone(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import databank_io, plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    dialog.show()
    assert dialog._failed_hint.isVisible() is False  # only shown for "failed"
    _set_combo(dialog._outcome_combo, "failed")
    assert set(dialog._failed_checks) == {"K2N", "M4G"}
    assert all(c.isVisible() for c in dialog._failed_checks.values())
    assert dialog.save() is None  # nothing ticked yet
    assert "at least one failed mutation" in dialog._error_label.text()
    dialog._failed_checks["M4G"].setChecked(True)
    assert dialog._preview.text() == "K2N"  # the clone is kept without the failed mutation
    result = dialog.save()
    assert result is not None and result.actual == ("K2N",)
    assert result.clone is not None and result.clone.status == "salvage"
    assert {v.mutations for v in databank_io.search_variants(app_instance.engine)} == {"K2N"}
    dialog.close()


def test_outcome_dialog_prefills_the_failed_mutations(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    plan_io.record_variant_outcome(app_instance.engine, step.id, outcome="failed", failed_mutations=["K2N"])
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    assert dialog.outcome() == "failed"
    assert dialog.failed_mutations() == ["K2N"]


def test_outcome_dialog_skipped(app_instance, qapp) -> None:
    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    _set_combo(dialog._outcome_combo, "skipped")
    assert dialog._preview.text().startswith("nothing")
    assert dialog.save() is not None
    refreshed = plan_io.get_step(app_instance.engine, step.id)
    assert refreshed is not None and refreshed.status == "skipped"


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
    dialog.save()
    # Open the dialog again for the remaining planned step.
    page._record_outcome_button.click()
    dialog = page._outcome_dialog
    _set_combo(dialog._outcome_combo, "achieved")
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
    _set_combo(dialog._outcome_combo, "failed")
    assert dialog.save() is None
    assert "crimson" not in dialog._error_label.styleSheet()
    palette_error = app_instance.active_palette.error
    assert palette_error in dialog._error_label.styleSheet()
    color = dialog._error_label.palette().color(QPalette.ColorRole.WindowText)
    assert color.isValid()
