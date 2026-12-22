"""
Persistent application configuration for PriMut.

A small ``pydantic`` model is serialised to/from a JSON file using atomic
writes (write to a temporary file, then rename). The default location is
``~/.primut/config.json``.
"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

from pydantic.dataclasses import dataclass


@dataclass
class Config:
    """Application configuration, persisted as JSON."""

    output_dir: str = str(Path.home() / "Mutagenesis")
    appearance_mode: str = "dark"
    color_theme: str = "blue"
    color_scheme: str = "dark"
    db_path: str = ""
    # Biopython genetic-code table used to translate DNA/RNA sequences to
    # protein. 11 is the standard (nuclear) code; the other common tables are
    # offered in the Settings page.
    translation_table: int = 11
    # Per-residue colour scheme for the sequence view (see residue_colors.py).
    residue_color_scheme: str = "classic"
    # Directory for the plasmid editor's autosave/recovery file. Empty means
    # the editor's default (~/.primut/editor_recovery); see the Settings page.
    editor_autosave_dir: str = ""
    # Author name recorded on notes; empty falls back to the OS user (default_author()).
    author: str = ""


def default_author(manager: ConfigManager | None = None) -> str:
    """
    Return the note author: the configured ``author`` or the OS user name.

    :param manager: optional :class:`ConfigManager` (defaults to the user's config).
    :return: a non-empty author string.
    """
    import getpass

    config = (manager or ConfigManager()).get_config()
    author = (config.author or "").strip()
    return author or getpass.getuser()


def _default_config_dir() -> Path:
    """Return the default configuration directory (``~/.primut``)."""
    return Path.home() / ".primut"


class ConfigManager:
    """Read and write the :class:`Config` with atomic, validated persistence."""

    def __init__(self, config_dir: Path | None = None) -> None:
        """
        Create a config manager.

        :param config_dir: directory for ``config.json``; defaults to ``~/.primut``.
        """
        self._config_dir = Path(config_dir) if config_dir else _default_config_dir()
        self._path = self._config_dir / "config.json"
        self._config = self._load()

    @property
    def path(self) -> Path:
        """Return the path of the configuration file."""
        return self._path

    def _load(self) -> Config:
        """Load the config from disk, falling back to defaults."""
        if not self._path.exists():
            return Config()
        try:
            raw = json.loads(self._path.read_text(encoding="utf-8"))
            return Config(**{k: v for k, v in raw.items() if k in Config.__dataclass_fields__})
        except (ValueError, TypeError):
            return Config()

    def get_config(self) -> Config:
        """Return the current in-memory configuration."""
        return self._config

    def save_config(self, config: Config) -> None:
        """
        Persist ``config`` atomically and update the in-memory copy.

        :param config: the configuration to save.
        """
        self._config_dir.mkdir(parents=True, exist_ok=True)
        data: dict[str, Any] = config.__dict__
        fd, tmp_path = tempfile.mkstemp(dir=self._config_dir, suffix=".tmp")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as handle:
                json.dump(data, handle, indent=2)
            os.replace(tmp_path, self._path)
        finally:
            if os.path.exists(tmp_path):
                os.remove(tmp_path)
        self._config = config
