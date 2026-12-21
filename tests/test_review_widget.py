"""Tests for the shared review widget (plan preview + re-planning controls)."""

from __future__ import annotations

from PySide6.QtCore import QPointF, Qt
from PySide6.QtGui import QMouseEvent

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _inputs():
    from primut.planning.model import (
        AvailableConstruct,
        CDSRef,
        PlannerInput,
        PlasmidRef,
        PrimerSettings,
        TargetVariant,
        VariantRef,
    )
    from primut.planning.planner import plan
    from primut.protocol_model import ProtocolMode

    plasmid = PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash")
    cds = CDSRef("gfp", 30, 30 + len(CDS), 1, 2)
    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    targets = [TargetVariant("", ("K2N",)), TargetVariant("", ("K2N", "M4G")), TargetVariant("", ("R5A",))]
    available = (AvailableConstruct(k2n, "databank"),)
    settings = PrimerSettings()
    graph = plan(
        PlannerInput(
            base_plasmid=plasmid,
            target_cds=cds,
            targets=tuple(targets),
            available_constructs=available,
            primer_settings=settings,
            mode=ProtocolMode.STANDARD,
        )
    )
    return plasmid, cds, targets, available, settings, ProtocolMode.STANDARD, graph


def _widget(app_instance=None):
    from primut.gui.pages.review_widget import ReviewWidget

    return ReviewWidget()


def _build(qapp):
    w = _widget()
    plasmid, cds, targets, available, settings, mode, graph = _inputs()
    w.set_plan_inputs(plasmid, cds, targets, available, settings, mode, "", ())
    return w, graph


def test_review_widget_replan_builds_graph_and_table(qapp) -> None:
    w, expected = _build(qapp)
    graph = w.replan()
    assert graph.estimated_reactions == expected.estimated_reactions
    assert w.graph() == graph
    assert w.summary() is not None
    assert w._table.rowCount() == len(graph.steps)
    assert w.graph_widget.svg.startswith("<svg")


def test_review_widget_click_node_emits_selected(qapp) -> None:
    from primut.planning.graph_svg import layout

    w, _ = _build(qapp)
    graph = w.replan()
    selected: list[str] = []
    w.graph_widget.nodeSelected.connect(selected.append)
    boxes = layout(graph).nodes
    box = boxes[0]
    # GraphSvgWidget maps svg coords 1:1 to widget coords.
    pos = QPointF(box.x + box.width / 2, box.y + box.height / 2)
    event = QMouseEvent(
        QMouseEvent.Type.MouseButtonPress,
        pos,
        QPointF(pos),
        Qt.MouseButton.LeftButton,
        Qt.MouseButton.LeftButton,
        Qt.KeyboardModifier.NoModifier,
    )
    w.graph_widget.mousePressEvent(event)
    assert selected == [box.node_id]
    assert w.graph_widget.selected_node == box.node_id


def test_review_widget_exclude_reuse_changes_reactions(qapp) -> None:
    w, _ = _build(qapp)
    before = w.replan()
    assert any(r.construct_key == "K2N" for r in before.reuse)
    assert before.estimated_reactions == 2
    # Toggle the exclusion checkbox for K2N.
    checkbox = w._reuse_checks["K2N"]
    checkbox.setChecked(True)
    after = w.replan()
    assert "K2N" in w.excluded_reuse()
    assert after.estimated_reactions > before.estimated_reactions
    assert any(warn.code == "reuse_rejected" for warn in after.warnings)


def test_review_widget_controls_readback(qapp) -> None:
    w, _ = _build(qapp)
    assert w.max_primer_groups() == 1
    w._pairs_spin.setValue(2)
    assert w.max_primer_groups() == 2
    assert w.mode() == "standard"
    w._mode_combo.setCurrentIndex(w._mode_combo.findData("colony_based"))
    assert w.mode() == "colony_based"
    w._prefix_edit.setText("P-")
    assert w.label_prefix() == "P-"
    w._note_edit.setPlainText("note body")
    assert w.plan_note() == "note body"


def test_review_widget_replan_emits_graph_changed(qapp) -> None:
    w, _ = _build(qapp)
    got: list[int] = []
    w.graphChanged.connect(lambda: got.append(1))
    w.replan()
    assert got == [1]


def test_review_widget_set_plan_inputs_preserves_excluded_reuse(qapp) -> None:
    w, _ = _build(qapp)
    w.replan()
    w._reuse_checks["K2N"].setChecked(True)
    assert "K2N" in w.excluded_reuse()
    # A refresh of the same inputs (as the wizard does on Finish) must not drop the tick.
    plasmid, cds, targets, available, settings, mode, _graph = _inputs()
    w.set_plan_inputs(plasmid, cds, targets, available, settings, mode, "", ())
    assert "K2N" in w.excluded_reuse()


def test_review_widget_root_plans_from_fork(qapp) -> None:
    from primut.planning.model import CDSRef, PlasmidRef, PrimerSettings, TargetVariant, VariantRef
    from primut.protocol_model import ProtocolMode

    w = _widget()
    # Targets contain the fork K2N; root K2N makes the planner add only M4G.
    plasmid = PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash")
    cds = CDSRef("gfp", 30, 30 + len(CDS), 1, 2)
    fork = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    w.set_plan_inputs(
        plasmid,
        cds,
        [TargetVariant("", ("K2N", "M4G"))],
        (),
        PrimerSettings(),
        ProtocolMode.STANDARD,
        "",
        (),
        root=fork,
    )
    graph = w.replan()
    assert graph is not None
    assert graph.root.key == "K2N"
    assert graph.estimated_reactions == 1
