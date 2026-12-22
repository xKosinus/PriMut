"""Tests for primut.core.config."""

from __future__ import annotations

import json
from pathlib import Path

from primut.core.config import Config, ConfigManager


class TestConfig:
    def test_defaults(self) -> None:
        config = Config()
        assert config.appearance_mode == "dark"
        assert config.color_theme == "blue"

    def test_custom(self) -> None:
        config = Config(output_dir="/tmp/out", color_scheme="light")
        assert config.output_dir == "/tmp/out"
        assert config.color_scheme == "light"


class TestConfigManager:
    def test_save_and_load(self, tmp_path: Path) -> None:
        manager = ConfigManager(config_dir=tmp_path)
        config = Config(output_dir="/tmp/custom", color_scheme="deuteranopia_safe")
        manager.save_config(config)
        # Reload from a fresh manager
        manager2 = ConfigManager(config_dir=tmp_path)
        assert manager2.get_config().output_dir == "/tmp/custom"
        assert manager2.get_config().color_scheme == "deuteranopia_safe"

    def test_defaults_when_missing(self, tmp_path: Path) -> None:
        manager = ConfigManager(config_dir=tmp_path)
        assert manager.get_config().appearance_mode == "dark"

    def test_corrupt_file(self, tmp_path: Path) -> None:
        (tmp_path / "config.json").write_text("{not valid json", encoding="utf-8")
        manager = ConfigManager(config_dir=tmp_path)
        assert manager.get_config().appearance_mode == "dark"

    def test_path(self, tmp_path: Path) -> None:
        manager = ConfigManager(config_dir=tmp_path)
        assert manager.path.name == "config.json"

    def test_atomic_write(self, tmp_path: Path) -> None:
        manager = ConfigManager(config_dir=tmp_path)
        manager.save_config(Config())
        # The file should contain valid JSON
        data = json.loads((tmp_path / "config.json").read_text(encoding="utf-8"))
        assert "output_dir" in data


class TestAuthor:
    def test_author_field_defaults_empty(self) -> None:
        assert Config().author == ""

    def test_author_round_trips(self, tmp_path: Path) -> None:
        manager = ConfigManager(config_dir=tmp_path)
        manager.save_config(Config(author="Alice"))
        assert ConfigManager(config_dir=tmp_path).get_config().author == "Alice"

    def test_default_author_uses_config_or_os_user(self, tmp_path: Path) -> None:
        import getpass

        from primut.core.config import default_author

        manager = ConfigManager(config_dir=tmp_path)
        manager.save_config(Config(author="Bob"))
        assert default_author(manager) == "Bob"
        empty_manager = ConfigManager(config_dir=tmp_path / "empty")
        empty_manager.save_config(Config())
        assert default_author(empty_manager) == getpass.getuser()
        assert default_author() == getpass.getuser() or default_author()  # never empty
