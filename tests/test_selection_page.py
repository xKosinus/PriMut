"""
Tests for the selection page data model and GUI launch wiring.

The widget itself is only instantiated when a display is available; the data
model and navigation wiring are testable headless.
"""

from __future__ import annotations

import importlib

import pytest

from primut.gui.app import MutagenesisApp
from primut.gui.pages import SelectionPage


class TestTasks:
    def test_tasks_defined(self) -> None:
        assert len(SelectionPage.TASKS) >= 5

    def test_task_targets_are_real_pages(self) -> None:
        import primut.gui.pages as pages

        for _, _, target in SelectionPage.TASKS:
            assert hasattr(pages, target), f"unknown page target {target!r}"

    def test_descriptions_are_non_trivial(self) -> None:
        for title, description, _ in SelectionPage.TASKS:
            assert title
            assert len(description) > 30


class TestNavigationWiring:
    def test_dashboard_is_first_navigation_entry(self) -> None:
        assert MutagenesisApp.NAVIGATION[0] == ("Dashboard", "DashboardPage")

    def test_all_navigation_pages_are_importable(self) -> None:
        import primut.gui.pages as pages

        for _label, page_name in MutagenesisApp.NAVIGATION:
            assert hasattr(pages, page_name), f"unknown page {page_name!r}"

    def test_init_opens_dashboard(self) -> None:
        # Phase 3 retires the static home page: the dashboard is shown on startup.
        import inspect

        source = inspect.getsource(MutagenesisApp.__init__)
        assert "self.startup()" in source
        assert 'show_frame("SelectionPage")' not in source


class TestImports:
    def test_selection_page_imports(self) -> None:
        importlib.import_module("primut.gui.pages.selection_page")

    def test_main_module_imports(self) -> None:
        importlib.import_module("primut.__main__")

    def test_main_module_exposes_entry_point(self) -> None:
        # The package entry point is re-exported from primut.main.
        from primut.__main__ import main

        assert callable(main)

    def test_gui_launch_is_isolated(self) -> None:
        # The GUI launcher exists and is distinct from the CLI path.
        from primut.main import launch_gui

        assert callable(launch_gui)

    def test_cli_flag_dispatches(self) -> None:
        # --cli with no subcommand returns 1 (prints help); it must NOT try to
        # open the GUI.
        from primut.main import main

        assert main(["--cli"]) == 1


class TestDisplayProbe:
    def test_diagnosis_api_exists(self) -> None:
        from primut.gui import display

        assert callable(display.check_display)
        assert callable(display.diagnose_display)
        assert callable(display._probe_render)
        assert callable(display._display_env_present)

    def test_no_display_unusable(self, monkeypatch: pytest.MonkeyPatch) -> None:
        # With no DISPLAY/WAYLAND_DISPLAY and on a non-mac/win platform, the
        # diagnosis reports no display (usable == False) without opening Qt.
        import sys as _sys

        monkeypatch.delenv("DISPLAY", raising=False)
        monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
        monkeypatch.setattr(_sys, "platform", "linux", raising=False)
        from primut.gui.display import diagnose_display

        diagnosis = diagnose_display()
        assert diagnosis.has_display is False
        assert diagnosis.usable is False

    def test_check_display_no_display_returns_1(self, monkeypatch: pytest.MonkeyPatch) -> None:
        import sys as _sys

        monkeypatch.delenv("DISPLAY", raising=False)
        monkeypatch.delenv("WAYLAND_DISPLAY", raising=False)
        monkeypatch.setattr(_sys, "platform", "linux", raising=False)
        from primut.gui.display import check_display

        assert check_display() == 1

    def test_check_display_subcommand(self) -> None:
        # --cli check-display dispatches (returns 0 or 1; must not crash).
        from primut.main import main

        assert main(["--cli", "check-display"]) in (0, 1)
