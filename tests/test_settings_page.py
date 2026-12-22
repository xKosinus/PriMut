"""Tests for the Settings page author field, DB backup, and shortcuts cheat sheet."""

from __future__ import annotations

from pathlib import Path


def test_author_field_persists(app_instance, qapp) -> None:
    from primut.core.config import default_author
    from primut.gui.pages.settings_page import SettingsPage

    page = app_instance._page("SettingsPage")
    assert isinstance(page, SettingsPage)
    page._author_edit.setText("Tess")
    page._author_edit.editingFinished.emit()
    assert app_instance.config_manager.get_config().author == "Tess"
    assert default_author(app_instance.config_manager) == "Tess"


def test_backup_button_creates_backup(app_instance, qapp, tmp_path: Path) -> None:
    from primut.gui.pages.settings_page import SettingsPage
    from primut.io.db import get_engine

    db_path = tmp_path / "b.db"
    app_instance.engine = get_engine(db_path)
    page = app_instance._page("SettingsPage")
    assert isinstance(page, SettingsPage)
    page._backup_button.click()
    assert ".bak-" in page._backup_label.text()
    backups = list(tmp_path.glob("b.db.bak-*"))
    assert backups


def test_shortcuts_cheat_sheet(app_instance, qapp) -> None:
    page = app_instance._page("SettingsPage")
    text = page._shortcuts_label.text()
    assert "Esc" in text
    assert "Ctrl+Enter" in text
