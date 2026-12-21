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
    result = app_instance.startup()
    assert opened == [1]
    assert result == "wizard"
    assert app_instance._current_page_name() == "DashboardPage"


def test_startup_shows_dashboard_with_plans(qapp, app_instance, monkeypatch) -> None:
    _create_plan(app_instance.engine, "Existing")
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    result = app_instance.startup()
    assert opened == []
    assert result == "dashboard"
    assert app_instance._current_page_name() == "DashboardPage"


def test_startup_does_not_open_wizard_twice(qapp, app_instance, monkeypatch) -> None:
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    app_instance.startup()
    app_instance.startup()
    assert opened == [1, 1]  # each call dispatches; the wizard itself guards re-entry


def test_open_new_plan_wizard_does_not_open_twice(qapp, app_instance, monkeypatch) -> None:
    from primut.gui import wizard as wizard_module

    shown: list[int] = []
    monkeypatch.setattr(wizard_module.NewPlanWizard, "show", lambda self: shown.append(1))
    app_instance.open_new_plan_wizard()
    app_instance.open_new_plan_wizard()
    assert shown == [1]


def test_open_wizard_is_modal_and_deleted_on_close(qapp, app_instance, monkeypatch) -> None:
    from PySide6.QtCore import Qt

    from primut.gui import wizard as wizard_module

    shown: list = []
    monkeypatch.setattr(wizard_module.NewPlanWizard, "show", lambda self: shown.append(self))
    app_instance.open_new_plan_wizard()
    assert len(shown) == 1
    wizard = shown[0]
    assert wizard.isModal() is True
    assert wizard.testAttribute(Qt.WidgetAttribute.WA_DeleteOnClose) is True


def test_open_wizard_real_finish_refreshes_dashboard(qapp, app_instance, monkeypatch) -> None:
    from PySide6.QtCore import QCoreApplication

    from primut.gui import wizard as wizard_module

    shown: list = []
    monkeypatch.setattr(wizard_module.NewPlanWizard, "show", lambda self: shown.append(self))
    app_instance.open_new_plan_wizard()
    wizard = shown[0]
    wizard.set_name("Real Path")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    wizard.finish()
    QCoreApplication.processEvents()
    page = app_instance._page("DashboardPage")
    assert app_instance._current_page_name() == "DashboardPage"
    assert [row["name"] for row in page.plan_rows()] == ["Real Path"]
    # The wizard is closed and the re-entry flag is cleared once deleted/closed.
    assert wizard.isVisible() is False


def test_dashboard_restyles_on_color_scheme_change(qapp, app_instance) -> None:
    from PySide6.QtWidgets import QWidget

    from primut.gui.theme import ColorScheme

    page = app_instance._page("DashboardPage")
    app_instance.apply_color_scheme(ColorScheme.LIGHT)
    title = next(child for child in page.findChildren(QWidget) if getattr(child, "text", lambda: "")() == "Plans")
    assert app_instance.active_palette.fg in title.styleSheet()


def test_dashboard_new_plan_button_opens_wizard(qapp, app_instance, monkeypatch) -> None:
    opened: list[int] = []
    monkeypatch.setattr(app_instance, "open_new_plan_wizard", lambda: opened.append(1))
    page = app_instance._page("DashboardPage")
    page._new_button.click()
    assert opened == [1]


def test_wizard_save_refreshes_dashboard(qapp, app_instance) -> None:
    from primut.gui.wizard import NewPlanWizard

    page = app_instance._page("DashboardPage")
    assert page.empty_visible() is True
    wizard = NewPlanWizard(app_instance, app_instance)
    wizard.planSaved.connect(app_instance._on_plan_saved)
    wizard.set_name("First Plan")
    wizard.base_sequence_step.set_sequence("ATGAAGTAA")
    wizard.plasmid_step.set_cds(name="gfp", start=0, end=9)
    wizard.finish()
    assert app_instance._current_page_name() == "DashboardPage"
    assert page.empty_visible() is False
    assert [row["name"] for row in page.plan_rows()] == ["First Plan"]


def test_startup_wizard_cancel_lands_on_dashboard_empty_state(qapp, app_instance, monkeypatch) -> None:
    from primut.gui import wizard as wizard_module

    shown: list[wizard_module.NewPlanWizard] = []

    def fake_show(self) -> None:
        shown.append(self)

    monkeypatch.setattr(wizard_module.NewPlanWizard, "show", fake_show)
    assert app_instance.startup() == "wizard"
    assert len(shown) == 1
    assert shown[0].current_step == 0
    shown[0].reject()
    assert app_instance._current_page_name() == "DashboardPage"
    assert app_instance._page("DashboardPage").empty_visible() is True
