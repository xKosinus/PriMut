"""Tests for the Export tab on the plan detail page."""

from __future__ import annotations

from pathlib import Path

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _planned(app_instance, name: str = "Draft"):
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
        name=name,
        plasmid_name="pET",
        sequence=PLASMID_SEQ,
        topology="linear",
        cds_name="gfp",
        cds_start=30,
        cds_end=57,
        graph=graph,
    )


def test_export_tab_writes_files_and_reports_paths(app_instance, qapp, tmp_path: Path) -> None:
    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Export")
    assert set(page._export_formats) == {"html", "pdf", "json", "csv", "svg"}
    assert all(box.isChecked() for box in page._export_formats.values())
    out_dir = tmp_path / "exp"
    page._export_dir_edit.setText(str(out_dir))
    page._export_button.click()
    assert (out_dir / "draft.html").exists()
    assert (out_dir / "draft.pdf").exists()
    assert (out_dir / "draft.json").exists()
    assert (out_dir / "draft.svg").exists()
    assert (out_dir / "draft.primers.csv").exists()
    assert str(out_dir / "draft.html") in page._export_results_label.text()
    assert page._export_error_label.text() == ""
    assert page._export_error_label.isHidden() or page._export_error_label.text() == ""


def test_export_tab_requires_a_format_and_shows_error(app_instance, qapp, tmp_path: Path) -> None:
    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Export")
    out_dir = tmp_path / "none"
    page._export_dir_edit.setText(str(out_dir))
    for box in page._export_formats.values():
        box.setChecked(False)
    page._export_button.click()
    assert page._export_error_label.text()
    assert page._export_results_label.text() == ""
    assert not out_dir.exists()


def test_export_tab_colour_scheme_and_reload(app_instance, qapp, tmp_path: Path) -> None:
    from primut.gui.theme import ColorScheme

    plan = _planned(app_instance)
    app_instance.open_plan(plan.id)
    app_instance.apply_color_scheme(ColorScheme.LIGHT)
    page = app_instance._page("PlanDetailPage")
    page.set_tab("Export")
    page._export_dir_edit.setText(str(tmp_path / "exp2"))
    page._export_button.click()
    assert (tmp_path / "exp2" / "draft.json").exists()
    page.show_plan(plan.id)
    assert page._export_error_label.text() == ""
    _ = page._export_error_label.styleSheet()
