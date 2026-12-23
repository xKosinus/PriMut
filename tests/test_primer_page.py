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


def test_rows_name_primers_after_mutations_they_contain() -> None:
    from primut.gui.pages.primer_page import PrimerPage
    from primut.planning.model import PrimerPair

    pair = PrimerPair(
        "ACGT", "TGCA", 60.0, 61.0, 50.0, 50.0, ("H153F", "G160D"), 0, 4, 0, 4,
        overlap_tm=58.2, forward_mutations=("H153F", "G160D"), reverse_mutations=("H153F",),
    )  # fmt: skip
    fwd, rev = PrimerPage._rows_for_pair(1, "p -> c", "c", pair)
    assert fwd.name == "H153F+G160D_Fwd"
    assert rev.name == "H153F_Rev"
    assert fwd.mutations == "H153F, G160D"
    assert rev.mutations == "H153F"
    assert fwd.overlap_tm == rev.overlap_tm == 58.2


def test_rows_disambiguate_shared_names_with_construct() -> None:
    from primut.gui.pages.primer_page import PrimerPage, PrimerRow

    rows = [
        PrimerRow("1", "s", "G154D_Fwd", "AAA", 60.0, 50.0, "G154D"),
        PrimerRow("1", "s", "G154D_Fwd", "CCC", 60.0, 50.0, "G154D"),
        PrimerRow("1", "s", "M110C_Fwd", "GGG", 60.0, 50.0, "M110C"),
    ]
    named = PrimerPage._disambiguate_names(rows, ["X,G154D", "Y,G154D", "M110C"])
    assert [r.name for r in named] == ["X,G154D_G154D_Fwd", "Y,G154D_G154D_Fwd", "M110C_Fwd"]
