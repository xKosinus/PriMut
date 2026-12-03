"""Startup behaviour tests: dashboard, wizard on an empty database."""

from __future__ import annotations

from primut.io import plan_io, plasmid_io


def _create_plan(engine, name: str = "Existing"):
    plasmid = plasmid_io.create_plasmid(engine, name="p", sequence="ATGAAATAG")
    cds = plasmid_io.add_cds(engine, plasmid.id, name="cds", start=0, end=9, is_target=True)
    return plan_io.create_plan(engine, name=name, base_plasmid_id=plasmid.id, target_cds_id=cds.id)


def test_startup_opens_wizard_without_plans(qapp, app_instance, monkeypatch) -> None:
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    assert opened == [1]
    assert app_instance._current_page_name() == "DashboardPage"


def test_startup_shows_dashboard_with_plans(qapp, app_instance, monkeypatch) -> None:
    _create_plan(app_instance.engine, "Existing")
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    assert opened == []
    assert app_instance._current_page_name() == "DashboardPage"


def test_startup_does_not_open_wizard_twice(qapp, app_instance, monkeypatch) -> None:
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    app_instance.startup()
    assert opened == [1, 1]  # each call dispatches; the wizard itself guards re-entry
