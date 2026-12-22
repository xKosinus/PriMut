"""Tests for the notes UI on the plan detail page and the databank page."""

from __future__ import annotations

import getpass

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, PrimerSettings, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 30 + len(CDS), 1, 2),
            targets=(TargetVariant("", ("K2N", "M4G")),),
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


def test_overview_add_plan_note(app_instance, qapp, monkeypatch) -> None:
    from primut.core import config as config_module
    from primut.gui.pages.plan_detail_page import PlanDetailPage
    from primut.io import note_io

    monkeypatch.setattr(config_module, "default_author", lambda *_a, **_k: "tester")
    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert isinstance(page, PlanDetailPage)
    page._note_edit.setText("campaign note")
    page._add_note_button.click()
    notes = note_io.list_notes(app_instance.engine, "plan", plan.id)
    assert [n.body for n in notes] == ["campaign note"]
    assert notes[0].author == "tester"
    assert "campaign note" in page._notes_label.text()


def test_overview_add_plan_note_default_author(app_instance, qapp) -> None:
    from primut.io import note_io

    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page._note_edit.setText("second note")
    page._add_note_button.click()
    notes = note_io.list_notes(app_instance.engine, "plan", plan.id)
    assert notes and notes[0].author == getpass.getuser()


def test_rounds_add_step_note(app_instance, qapp, monkeypatch) -> None:
    from PySide6.QtWidgets import QInputDialog

    from primut.io import note_io, plan_io

    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Rounds")
    page._rounds_table.selectRow(0)
    assert page._rounds_note_button.isEnabled() is True
    monkeypatch.setattr(QInputDialog, "getText", lambda *_a, **_k: ("step note", True))
    page._rounds_note_button.click()
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    notes = note_io.list_notes(app_instance.engine, "step", step.id)
    assert [n.body for n in notes] == ["step note"]


def test_history_shows_outcome_events(app_instance, qapp) -> None:
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    plan_io.record_outcome_and_apply(
        app_instance.engine,
        step.id,
        outcome="achieved",
        observed_mutations="K2N,M4G",
        clone_label="c7",
    )
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    history = page._history_label.text()
    assert "Outcomes" in history
    assert "achieved" in history
    assert "c7" in history


def test_variants_table_has_notes_column(app_instance, qapp) -> None:
    from primut.io import note_io, plan_io, variant_io

    plan = _planned(app_instance)
    target = plan_io.list_targets(app_instance.engine, plan.id)[0]
    variant = variant_io.get_variant_by_id(app_instance.engine, target.variant_id)
    assert variant is not None and variant.id is not None
    note_io.add_note(app_instance.engine, subject_type="variant", subject_id=str(variant.id), body="variant note")
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Variants")
    assert page._variants_table.columnCount() == 6
    assert page._variants_table.horizontalHeaderItem(5).text() == "Notes"
    assert "variant note" in page._variants_table.item(0, 5).text()


def test_databank_notes_column_and_add_note(app_instance, qapp, monkeypatch) -> None:
    from PySide6.QtWidgets import QInputDialog, QLabel

    from primut.io import note_io, variant_io

    variant = variant_io.add_variant(app_instance.engine, "V-note", "K2N")
    assert variant.id is not None
    page = app_instance._page("DatabankPage")
    page._refresh()
    texts = [label.text() for row in page._rows for label in row.findChildren(QLabel)]
    assert any("Notes" in text or "note" in text.lower() for text in texts)
    page._selection["V-note"] = True
    monkeypatch.setattr(QInputDialog, "getText", lambda *_a, **_k: ("shared note", True))
    page._add_note_button.click()
    notes = note_io.list_notes(app_instance.engine, "variant", str(variant.id))
    assert [n.body for n in notes] == ["shared note"]
    page._refresh()
    texts = [label.text() for row in page._rows for label in row.findChildren(QLabel)]
    assert any("shared note" in text for text in texts)


def test_rounds_table_has_notes_column_and_double_click_adds_note(app_instance, qapp, monkeypatch) -> None:
    from PySide6.QtWidgets import QInputDialog

    from primut.io import note_io, plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    note_io.add_note(app_instance.engine, subject_type="step", subject_id=str(step.id), body="first note")
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Rounds")
    assert page._rounds_table.columnCount() == 7
    assert page._rounds_table.horizontalHeaderItem(6).text() == "Notes"
    assert "first note" in page._rounds_table.item(0, 6).text()

    monkeypatch.setattr(QInputDialog, "getText", lambda *_a, **_k: ("double-clicked note", True))
    cell = page._rounds_table.item(0, 6)
    page._rounds_table.itemDoubleClicked.emit(cell)
    notes = [n.body for n in note_io.list_notes(app_instance.engine, "step", step.id)]
    assert "double-clicked note" in notes
    assert "double-clicked note" in page._rounds_table.item(0, 6).text()


def test_rounds_table_notes_cell_empty_without_notes(app_instance, qapp, monkeypatch) -> None:
    from PySide6.QtWidgets import QInputDialog

    from primut.io import note_io, plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Rounds")
    assert page._rounds_table.item(0, 6).text() == ""
    monkeypatch.setattr(QInputDialog, "getText", lambda *_a, **_k: ("", False))
    page._rounds_table.itemDoubleClicked.emit(page._rounds_table.item(0, 6))
    assert note_io.list_notes(app_instance.engine, "step", step.id) == []
