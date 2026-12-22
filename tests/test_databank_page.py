"""Tests for the variant databank page: layout order, clickable rows, variant detail panel."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _variant(app_instance, label: str = "V1", mutations: str = "K2N"):
    from primut.io import plasmid_io, variant_io

    plasmid = plasmid_io.create_plasmid(app_instance.engine, name="pET", sequence=PLASMID_SEQ)
    cds = plasmid_io.add_cds(app_instance.engine, plasmid.id, name="gfp", start=30, end=57, is_target=True)
    variant = variant_io.add_variant(
        app_instance.engine,
        label,
        mutations,
        plasmid_id=plasmid.id,
        cds_id=cds.id,
        status="achieved",
        verification="sequenced",
    )
    return plasmid, cds, variant


def test_databank_search_and_actions_are_under_heading_with_list_below(app_instance, qapp) -> None:
    _variant(app_instance)
    page = app_instance._page("DatabankPage")
    page._refresh()
    layout = page.layout()
    order = [
        type(layout.itemAt(i).widget()).__name__ if layout.itemAt(i).widget() else None for i in range(layout.count())
    ]
    heading_idx = next(
        i
        for i in range(layout.count())
        if getattr(layout.itemAt(i).widget(), "text", lambda: "")() == "Variant Databank"
    )
    search_idx = next(i for i in range(layout.count()) if layout.itemAt(i).widget() is page._search_widget)
    actions_idx = next(i for i in range(layout.count()) if layout.itemAt(i).widget() is page._actions_widget)
    list_idx = next(i for i in range(layout.count()) if layout.itemAt(i).widget() is page._list_frame)
    assert heading_idx < search_idx < actions_idx < list_idx, order


def test_databank_click_variant_shows_detail_and_enables_actions(app_instance, qapp) -> None:
    from primut.gui.pages.databank_page import DatabankPage
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, TargetVariant
    from primut.planning.planner import plan

    plasmid, cds, variant = _variant(app_instance, "V1", "K2N")
    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid_ref(plasmid),
            target_cds=CDSRef("gfp", 30, 57, 1, cds.id),
            targets=(TargetVariant("", ("K2N",)),),
        )
    )
    plan_row = plan_io.create_plan(app_instance.engine, name="Plan R", base_plasmid_id=plasmid.id, target_cds_id=cds.id)
    plan_io.save_plan_graph(app_instance.engine, plan_row.id, graph)
    page = app_instance._page("DatabankPage")
    assert isinstance(page, DatabankPage)
    assert page._detail_frame.isVisible() is False
    page._refresh()
    assert len(page._rows) >= 1
    row = next(r for r in page._rows if r._label == "V1")
    row.clicked.emit("V1")
    text = page._detail_label.text()
    assert "V1" in text
    assert "K2N" in text
    assert "achieved" in text
    assert "pET" in text
    assert page._detail_fork_button.isEnabled() is True
    assert page._detail_note_button.isEnabled() is True
    assert page._detail_edit_button.isEnabled() is True
    assert page._detail_amend_button.isEnabled() is False


def _plasmid_ref(plasmid):
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef(
        "p", plasmid.name, plasmid.sequence, plasmid.topology, plasmid.id, sequence_hash(plasmid.sequence)
    )


def test_databank_detail_notes_and_no_plan_actions(app_instance, qapp) -> None:
    from primut.io import note_io

    _plasmid, _cds, variant = _variant(app_instance, "V2", "M4G")
    note_io.add_note(app_instance.engine, subject_type="variant", subject_id=str(variant.id), body="clone remark")
    page = app_instance._page("DatabankPage")
    page._refresh()
    page._rows[0].clicked.emit("V2")
    assert "clone remark" in page._detail_notes_label.text()
    assert "No plans" in page._detail_plans_label.text()
    assert page._detail_amend_button.isEnabled() is False
    assert page._detail_fork_button.isEnabled() is False
