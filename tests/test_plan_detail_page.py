"""Tests for the plan detail page: six tabs, interactive graph, re-plan and lifecycle actions."""

from __future__ import annotations

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QMouseEvent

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
    )


def _legacy_draft(app_instance):
    from primut.io import plan_io

    return plan_io.create_draft_plan(
        app_instance.engine,
        name="Legacy",
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=30 + len(CDS),
    )


def test_detail_page_registered_and_empty_before_show(app_instance, qapp) -> None:
    from primut.gui.pages.plan_detail_page import PlanDetailPage

    page = app_instance._page("PlanDetailPage")
    assert isinstance(page, PlanDetailPage)
    assert page.tab_names() == ["Overview", "Graph", "Rounds", "Variants", "History", "Export"]
    assert page.plan_id is None


def test_open_plan_shows_page_with_six_tabs(app_instance, qapp) -> None:
    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert app_instance._current_page_name() == "PlanDetailPage"
    assert page.plan_id == plan.id
    assert page.tab_names() == ["Overview", "Graph", "Rounds", "Variants", "History", "Export"]
    assert "Draft" in page._overview_status.text()


def test_rounds_and_variants_tabs_show_plan_contents(app_instance, qapp) -> None:
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    version = plan_io.get_version(app_instance.engine, plan.id, 1)
    assert version is not None
    steps = plan_io.list_steps(app_instance.engine, version.id)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Rounds")
    assert page._rounds_table.rowCount() == len(steps)
    page.set_tab("Variants")
    assert page._variants_table.rowCount() == 2
    assert page._variants_table.item(0, 0).text() == "K2N"


def test_graph_tab_svg_and_node_selection(app_instance, qapp) -> None:
    from primut.planning.graph_svg import layout

    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Graph")
    widget = page.graph_widget
    assert "K2N,M4G" in widget.svg
    graph = page._graph
    assert graph is not None
    boxes = layout(graph).nodes
    target_box = next(b for b in boxes if b.label == "K2N,M4G")
    pos = QPointF(target_box.x + target_box.width / 2, target_box.y + target_box.height / 2)
    event = QMouseEvent(
        QMouseEvent.Type.MouseButtonPress,
        pos,
        QPointF(pos),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    widget.mousePressEvent(event)
    assert page.selected_node() == target_box.node_id
    assert "K2N" in page._node_details.text() and "M4G" in page._node_details.text()


def test_overview_replan_button_opens_dialog_and_reloads(app_instance, qapp, monkeypatch) -> None:
    from primut.gui import dialogs
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    created: list[dialogs.RePlanDialog] = []
    original_init = dialogs.RePlanDialog.__init__

    def fake_init(self, app, plan_id, parent=None):
        original_init(self, app, plan_id, parent)
        created.append(self)

    monkeypatch.setattr(dialogs.RePlanDialog, "__init__", fake_init)
    page._replan_button.click()
    assert created
    dialog = created[-1]
    dialog.review._pairs_spin.setValue(2)
    dialog.review.replan()
    dialog.save()
    reloaded = plan_io.load_plan_graph(app_instance.engine, plan.id)
    assert reloaded is not None and reloaded.settings.primer_pairs_per_reaction == 2


def test_legacy_plan_shows_not_planned_yet(app_instance, qapp) -> None:
    plan = _legacy_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    assert "Not planned yet" in page._graph_placeholder.text() or "Not planned yet" in page._overview_progress.text()


def test_lifecycle_buttons_change_status(app_instance, qapp) -> None:
    from primut.io import plan_io

    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page._activate_button.click()
    refreshed = plan_io.get_plan(app_instance.engine, plan.id)
    assert refreshed is not None and refreshed.status == "active"
    # Record outcome is live for the active plan; Branch/Amend remain placeholders.
    assert page._record_outcome_button.isEnabled() is True
    assert page._branch_button.isEnabled() is False
    assert page._amend_button.isEnabled() is False


def test_dashboard_open_button_calls_open_plan(app_instance, qapp, monkeypatch) -> None:
    plan = _planned_draft(app_instance)
    page = app_instance._page("DashboardPage")
    page.refresh()
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_plan", lambda plan_id: opened.append(plan_id))
    page._cards.findChildren(__import__("PySide6.QtWidgets", fromlist=["QPushButton"]).QPushButton)[0].click()
    assert opened == [plan.id]


def test_apply_color_scheme_works_with_new_page(app_instance, qapp) -> None:
    from primut.gui.theme import ColorScheme

    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    app_instance.apply_color_scheme(ColorScheme.LIGHT)
    page = app_instance._page("PlanDetailPage")
    assert page.tab_names()[0] == "Overview"


def test_replan_dialog_plans_legacy_draft_from_description(app_instance, qapp) -> None:
    from primut.gui.dialogs import RePlanDialog

    legacy = _legacy_draft(app_instance)
    from primut.io.db import get_session
    from primut.io.models import MutagenesisPlan

    with get_session(app_instance.engine) as session:
        row = session.get(MutagenesisPlan, legacy.id)
        assert row is not None
        row.description = "K2N\nK2N,M4G"
        session.add(row)
    dialog = RePlanDialog(app_instance, legacy.id)
    graph = dialog.review.replan()
    assert graph is not None and graph.estimated_reactions == 2
    version = dialog.save()
    assert version is not None and version.version == 1


def test_graph_widget_hit_test_scales_with_widget(app_instance, qapp) -> None:
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QMouseEvent

    from primut.planning.graph_svg import layout

    plan = _planned_draft(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    widget = page.graph_widget
    graph = page._graph
    assert graph is not None
    box = next(b for b in layout(graph).nodes if b.label == "K2N,M4G")
    # Force a widget twice the SVG's natural size; paint scales the SVG to fit.
    widget.resize(graph_layout_width(graph) * 2, graph_layout_height(graph) * 2)
    selected: list[str] = []
    widget.nodeSelected.connect(selected.append)
    # The node must be clicked at its scaled position.
    sx = widget.width() / graph_layout_width(graph)
    sy = widget.height() / graph_layout_height(graph)
    pos = QPointF((box.x + box.width / 2) * sx, (box.y + box.height / 2) * sy)
    event = QMouseEvent(
        QMouseEvent.Type.MouseButtonPress,
        pos,
        QPointF(pos),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    widget.mousePressEvent(event)
    assert selected == [box.node_id]


def graph_layout_width(graph) -> int:
    from primut.planning.graph_svg import layout

    return layout(graph).width


def graph_layout_height(graph) -> int:
    from primut.planning.graph_svg import layout

    return layout(graph).height
