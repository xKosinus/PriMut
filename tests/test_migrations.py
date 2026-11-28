"""Tests for schema versioning and migration."""

from __future__ import annotations

from pathlib import Path

import pytest
from sqlalchemy import inspect

from primut.io import migrations
from primut.io.db import get_engine


def test_new_database_is_schema_version_2(tmp_path: Path) -> None:
    path = tmp_path / "new.db"
    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    assert "plasmid" in inspect(engine).get_table_names()
    assert "mutagenesisplan" in inspect(engine).get_table_names()


def test_ensure_schema_is_idempotent(tmp_path: Path) -> None:
    path = tmp_path / "idempotent.db"
    engine = get_engine(path)
    migrations.ensure_schema(engine, path)
    migrations.ensure_schema(engine, path)
    assert migrations.get_schema_version(engine) == 2


def test_future_schema_version_raises(tmp_path: Path) -> None:
    path = tmp_path / "future.db"
    engine = get_engine(path)
    migrations.set_schema_version(engine, 99)
    with pytest.raises(migrations.SchemaVersionError, match="99"):
        migrations.ensure_schema(engine, path)
