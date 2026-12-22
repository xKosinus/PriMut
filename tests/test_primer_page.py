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


def test_primer_page_defaults_to_table_view(app_instance, qapp) -> None:
    _planned(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    assert page.view_mode() == "Table"
    assert page._stack.currentWidget() is page._table
    # One forward and one reverse row per designed pair.
    assert page.table_row_count() == 2 * page._primer_count()
    names = [page._table.item(r, 2).text() for r in range(page.table_row_count())]
    assert names[0].endswith("_Fwd")
    assert names[1].endswith("_Rev")
    assert page._table.item(0, 3).text()  # sequence


def test_primer_page_switches_to_raw_view(app_instance, qapp) -> None:
    _planned(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    page.set_view_mode("Raw")
    assert page._stack.currentWidget() is page._list
    assert "K2N" in page._list.get_content()
    page.set_view_mode("Table")
    assert page._stack.currentWidget() is page._table
    page.set_view_mode("nonsense")
    assert page.view_mode() == "Table"


def test_primer_page_table_copy_and_gc_bands(app_instance, qapp) -> None:
    from primut.gui.pages.primer_page import gc_band

    assert gc_band(50.0) == "optimal"
    assert gc_band(65.0) == "acceptable"
    assert gc_band(30.0) == "warning"
    assert gc_band(75.0) == "warning"
    _planned(app_instance)
    page = app_instance._page("PrimerPage")
    page.refresh()
    lines = page.table_text().splitlines()
    assert lines[0] == "Primer Name\tPrimer Sequence"
    assert len(lines) == 1 + page.table_row_count()


def test_primer_page_table_empty_without_plans(app_instance, qapp) -> None:
    page = app_instance._page("PrimerPage")
    page.refresh()
    assert page.table_row_count() == 0
