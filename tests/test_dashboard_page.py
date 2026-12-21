"""Dashboard page tests."""

from __future__ import annotations

from primut.io import plan_io, plasmid_io


def _create_plan(engine, name: str = "Demo"):
    plasmid = plasmid_io.create_plasmid(engine, name="p", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id, name="cds", start=0, end=9, is_target=True)
    return plan_io.create_plan(engine, name=name, base_plasmid_id=plasmid.id, target_cds_id=cds.id)


def test_dashboard_lists_recent_plans(qapp, app_instance) -> None:
    from primut.gui.pages.dashboard_page import DashboardPage

    page = app_instance._page("DashboardPage")
    assert isinstance(page, DashboardPage)
    assert page.plan_rows() == []
    assert page.empty_visible() is True


def test_dashboard_shows_a_created_plan(qapp, app_instance) -> None:
    _create_plan(app_instance.engine, "Demo")
    page = app_instance._page("DashboardPage")
    page.refresh()
    rows = page.plan_rows()
    assert len(rows) == 1
    assert rows[0]["name"] == "Demo"
    assert rows[0]["status"] == "draft"
    assert rows[0]["updated"]
    assert rows[0]["progress"] == (rows[0]["achieved"], rows[0]["total"])
    assert page.empty_visible() is False


def test_dashboard_highlights_most_recent_plan(qapp, app_instance) -> None:
    _create_plan(app_instance.engine, "Older")
    _create_plan(app_instance.engine, "Newer")
    page = app_instance._page("DashboardPage")
    page.refresh()
    rows = page.plan_rows()
    assert [row["name"] for row in rows] == ["Newer", "Older"]
    assert [row["highlighted"] for row in rows] == [True, False]


def test_dashboard_is_the_startup_page(qapp, app_instance) -> None:
    assert app_instance._current_page_name() == "DashboardPage"


def test_dashboard_progress_counts_steps(qapp, app_instance) -> None:
    from primut.gui.pages.dashboard_page import plan_progress
    from primut.io import variant_io

    plan = _create_plan(app_instance.engine, "Progress")
    version = plan_io.get_version(app_instance.engine, plan.id, plan.current_version)
    assert version is not None
    child = variant_io.add_variant(app_instance.engine, "V1", "A1G")
    plan_io.add_step(
        app_instance.engine,
        plan_version_id=version.id,
        round_number=1,
        parent_variant_id=None,
        child_variant_id=child.id,
        mutations_added="A1G",
    )
    achieved, total = plan_progress(app_instance.engine, plan)
    assert total == 1
    assert achieved == 0


def test_dashboard_new_plan_signal(qapp, app_instance) -> None:
    page = app_instance._page("DashboardPage")
    got: list[int] = []
    page.newPlanRequested.connect(lambda: got.append(1))
    page._new_button.click()
    assert got == [1]
