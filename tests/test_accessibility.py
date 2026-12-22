"""Tests for accessible names, dialog shortcuts, and the plan warning banner."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 57, 1, 2),
            targets=(TargetVariant("", ("K2N", "M4G")),),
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
        cds_end=57,
        graph=graph,
    )


def test_detail_page_accessible_names(app_instance, qapp) -> None:
    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert page._record_outcome_button.accessibleName() == "Record outcome…"
    assert page._amend_button.accessibleName() == "Amend…"
    assert page._branch_button.accessibleName() == "Branch…"
    assert page._replan_button.accessibleName() == "Re-plan"
    assert page._rounds_outcome_button.accessibleName() == "Record outcome…"
    assert page._rounds_note_button.accessibleName() == "Add note"


def test_dashboard_and_review_accessible_names(app_instance, qapp) -> None:
    from primut.gui.pages.review_widget import ReviewWidget

    dash = app_instance._page("DashboardPage")
    assert dash._new_button.accessibleName() == "New Plan"
    review = ReviewWidget()
    assert review._pairs_spin.accessibleName() == "Primer pairs per reaction"
    assert review._replan_button.accessibleName() == "Re-plan"


def test_dialog_save_accessible_name_and_shortcut(app_instance, qapp, monkeypatch) -> None:
    from PySide6.QtCore import QEvent, Qt
    from PySide6.QtGui import QKeyEvent, QShortcut

    from primut.gui.dialogs import AmendDialog, OutcomeDialog
    from primut.io import plan_io, variant_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    outcome_dialog = OutcomeDialog(app_instance, plan.id, step.id)
    assert outcome_dialog._save_button.accessibleName() == "Save"
    shortcuts = outcome_dialog.findChildren(QShortcut)
    assert any(s.key().toString() in ("Ctrl+Return", "Ctrl+Enter") for s in shortcuts)

    # AmendDialog shortcut triggers save(): activate the plan, record a partial outcome first.
    plan_io.update_plan_status(app_instance.engine, plan.id, "active")
    plan_io.record_outcome_and_apply(
        app_instance.engine, step.id, outcome="partial", observed_mutations="K2N", sequence_verified=True
    )
    amend_dialog = AmendDialog(app_instance, plan.id, step.id)
    assert amend_dialog._save_button.accessibleName() == "Save"
    amend_shortcuts = amend_dialog.findChildren(QShortcut)
    shortcut = next(s for s in amend_shortcuts if s.key().toString() in ("Ctrl+Return", "Ctrl+Enter"))
    shortcut.activated.emit()
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 2
    _ = (QEvent, Qt, QKeyEvent, variant_io)


def test_plan_warning_banner(app_instance, qapp, monkeypatch) -> None:
    from primut.gui.pages import plan_detail_page as detail_module
    from primut.io import plan_io
    from primut.planning.model import PlanGraph, PlanWarning, VariantRef

    plan = _planned(app_instance)
    original = plan_io.load_plan_graph

    def with_warning(engine, plan_id, version=None):
        graph = original(engine, plan_id, version)
        if graph is None:
            return None
        return PlanGraph(
            root=graph.root,
            nodes=graph.nodes,
            steps=graph.steps,
            rounds=graph.rounds,
            targets=graph.targets,
            reuse=graph.reuse,
            warnings=(PlanWarning(code="manual", message="primer design failed for step X"),),
            estimated_reactions=graph.estimated_reactions,
            estimated_rounds=graph.estimated_rounds,
            label_prefix=graph.label_prefix,
            settings=graph.settings,
            excluded_reuse=graph.excluded_reuse,
            base_plasmid_name=graph.base_plasmid_name,
            target_cds_name=graph.target_cds_name,
        )

    monkeypatch.setattr(detail_module.plan_io, "load_plan_graph", with_warning)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert not page._warning_banner.isHidden()
    assert "primer design failed" in page._warning_banner.text()
    _ = VariantRef


def test_ctrl_enter_keypad_triggers_save(app_instance, qapp) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    dialog.show()
    dialog._mutation_checks["K2N"].setChecked(True)
    dialog._mutation_checks["M4G"].setChecked(True)
    dialog._mutation_checks["K2N"].setFocus()
    qapp.processEvents()
    QTest.keyClick(dialog._mutation_checks["K2N"], Qt.Key.Key_Return, Qt.KeyboardModifier.ControlModifier)
    assert plan_io.get_step(app_instance.engine, step.id).status == "achieved"
    dialog.close()


def test_ctrl_enter_keypad_enter_key_triggers_save(app_instance, qapp) -> None:
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    from primut.gui.dialogs import OutcomeDialog
    from primut.io import plan_io

    plan = _planned(app_instance)
    step = plan_io.current_version_steps(app_instance.engine, plan.id)[0]
    dialog = OutcomeDialog(app_instance, plan.id, step.id)
    dialog.show()
    dialog._mutation_checks["K2N"].setChecked(True)
    dialog._mutation_checks["M4G"].setChecked(True)
    dialog._mutation_checks["K2N"].setFocus()
    qapp.processEvents()
    QTest.keyClick(dialog._mutation_checks["K2N"], Qt.Key.Key_Enter, Qt.KeyboardModifier.ControlModifier)
    assert plan_io.get_step(app_instance.engine, step.id).status == "achieved"
    dialog.close()
