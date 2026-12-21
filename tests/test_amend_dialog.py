"""Tests for the amend dialog (restart picker, preview) and detail-page amend wiring."""

from __future__ import annotations

from sqlmodel import select

from primut.io import plan_io, variant_io
from primut.io.db import get_session
from primut.io.models import Variant

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance):
    from primut.io import plan_io as pio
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
    plan_row = pio.create_planned_draft(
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
    pio.update_plan_status(app_instance.engine, plan_row.id, "active")
    return plan_row


def _steps(app_instance, plan_id: int):
    engine = app_instance.engine
    steps = plan_io.current_version_steps(engine, plan_id)
    k2n = None
    target = None
    for step in steps:
        child = variant_io.get_variant_by_id(engine, step.child_variant_id)
        if child is not None and child.mutations == "K2N":
            k2n = step
        elif child is not None and child.mutations == "K2N,M4G":
            target = step
    assert k2n is not None and target is not None
    return k2n, target


def _setup_partial(app_instance):
    plan = _planned(app_instance)
    engine = app_instance.engine
    k2n_step, target_step = _steps(app_instance, plan.id)
    plan_io.record_outcome_and_apply(engine, k2n_step.id, outcome="achieved", observed_mutations="K2N")
    plan_io.record_outcome_and_apply(
        engine, target_step.id, outcome="partial", observed_mutations="K2N", sequence_verified=True
    )
    return plan, target_step


def test_amend_dialog_defaults_to_observed_and_saves(app_instance, qapp) -> None:
    from primut.gui.dialogs import AmendDialog

    plan, failed = _setup_partial(app_instance)
    dialog = AmendDialog(app_instance, plan.id, failed.id)
    candidate = dialog.selected_restart()
    assert candidate is not None
    assert candidate.from_observed is True
    preview = dialog.preview_text().lower()
    assert "retained" in preview
    assert "reaction" in preview
    result = dialog.save()
    assert result is not None
    version, amendment = result
    assert version.version == 2
    assert version.reason == "amend"
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None and refreshed.current_version == 2 and refreshed.status == "active"
    assert amendment.failed_step_id == failed.id
    assert amendment.restart_variant_id is not None
    with get_session(app_instance.engine) as session:
        salvage = session.get(Variant, amendment.restart_variant_id)
    assert salvage is not None
    assert salvage.status == "salvage"
    assert salvage.origin == "salvage"
    assert salvage.mutations == "K2N"
    loaded = plan_io.load_plan_graph(app_instance.engine, plan.id, version=2)
    assert loaded is not None and loaded.root.key == "K2N"


def test_amend_dialog_reject_leaves_db_unchanged(app_instance, qapp) -> None:
    from primut.gui.dialogs import AmendDialog

    plan, failed = _setup_partial(app_instance)
    dialog = AmendDialog(app_instance, plan.id, failed.id)
    dialog.reject()
    assert len(plan_io.list_versions(app_instance.engine, plan.id)) == 1
    assert plan_io.list_amendments(app_instance.engine, plan.id) == []
    with get_session(app_instance.engine) as session:
        salvage_rows = session.exec(select(Variant).where(Variant.status == "salvage")).all()
    assert salvage_rows == []


def test_amend_dialog_defaults_to_failed_parent(app_instance, qapp) -> None:
    from primut.gui.dialogs import AmendDialog

    plan = _planned(app_instance)
    engine = app_instance.engine
    _k2n_step, target_step = _steps(app_instance, plan.id)
    plan_io.record_outcome_and_apply(engine, target_step.id, outcome="failed")
    dialog = AmendDialog(app_instance, plan.id, target_step.id)
    candidate = dialog.selected_restart()
    assert candidate is not None
    assert candidate.is_parent is True
    assert candidate.key == "K2N"


def test_amend_dialog_disables_external_candidates(app_instance, qapp) -> None:
    from primut.gui.dialogs import AmendDialog

    plan, failed = _setup_partial(app_instance)
    variant_io.add_variant(
        app_instance.engine,
        "K2N-ext",
        "K2N",
        plasmid_id=plan.base_plasmid_id,
        cds_id=plan.target_cds_id,
        status="achieved",
    )
    dialog = AmendDialog(app_instance, plan.id, failed.id)
    combo = dialog._restart_combo
    model = combo.model()
    external_index = None
    for index in range(combo.count()):
        candidate = combo.itemData(index)
        if candidate.external:
            external_index = index
    assert external_index is not None
    item = model.item(external_index)
    assert item is not None and item.isEnabled() is False


def test_detail_page_amend_wiring(app_instance, qapp) -> None:
    from primut.gui.dialogs import AmendDialog

    plan, _failed = _setup_partial(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert page._amend_button.isEnabled() is True
    # "Amend from here" is enabled only for the child of a failed/partial step.
    page.set_tab("Graph")
    assert page._amend_node_button.isEnabled() is False
    page._on_node_selected("K2N,M4G")
    assert page._amend_node_button.isEnabled() is True
    page._amend_node_button.click()
    node_dialog = page._amend_dialog
    assert isinstance(node_dialog, AmendDialog)
    node_dialog.reject()
    # Amend via the Overview button and save.
    page._amend_button.click()
    dialog = page._amend_dialog
    assert isinstance(dialog, AmendDialog)
    dialog.save()
    history = page._history_label.text()
    assert "Amendments" in history
    assert "v1 → v2" in history
    assert "v2" in page._overview_status.text()


def test_detail_page_amend_disabled_without_failed_step(app_instance, qapp) -> None:
    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert page._amend_button.isEnabled() is False
