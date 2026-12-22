"""Tests for the Primer page reading primer sets from saved plan steps."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance, name: str = "P1"):
    from primut.io import plan_io
    from primut.planning.model import CDSRef, PlannerInput, PlasmidRef, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash"),
            target_cds=CDSRef("gfp", 30, 57, 1, 2),
            targets=(TargetVariant("", ("K2N",)),),
        )
    )
    plan_row = plan_io.create_planned_draft(
        app_instance.engine,
        name=name,
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=57,
        graph=graph,
    )
    return plan_row


def test_primer_page_lists_primers_from_plan_steps(app_instance, qapp) -> None:
    from primut.gui.pages.primer_page import PrimerPage

    _planned(app_instance)
    page = app_instance._page("PrimerPage")
    assert isinstance(page, PrimerPage)
    page.refresh()
    content = page._list.get_content()
    assert "No primer sets" not in content
    assert "K2N" in content
    assert page._primer_count() >= 1
    assert page.plan_choices() == ["P1"]


def test_primer_page_empty_without_plans(app_instance, qapp) -> None:
    page = app_instance._page("PrimerPage")
    page.refresh()
    assert "No primer sets" in page._list.get_content()
    assert page._primer_count() == 0
