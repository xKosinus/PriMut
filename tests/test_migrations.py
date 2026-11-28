"""Tests for schema versioning and migration."""

from __future__ import annotations

from pathlib import Path

import pytest
from sqlalchemy import inspect
from sqlmodel import select

from primut.io import migrations
from primut.io.db import Plasmid, Variant, get_engine, get_session
from tests._v1_fixture import build_v1_database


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


def test_v1_database_migrates(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    engine = get_engine(path)

    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        plasmids = session.exec(select(Plasmid)).all()
        assert {p.name for p in plasmids} >= {"3FCR_WT", "protein_only"}
        v1 = session.exec(select(Variant).where(Variant.label == "v1")).one()
        assert v1.plasmid_id is not None
        assert v1.status == "achieved"
        v2 = session.exec(select(Variant).where(Variant.label == "v2")).one()
        assert v2.plasmid_id is not None


def test_v1_migration_creates_backup(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    get_engine(path)
    assert list(tmp_path.glob("v1.db.bak-*"))


def test_v1_migration_is_idempotent(tmp_path: Path) -> None:
    # 3 plasmids, not 2: the fixture's v2 variant has a NULL wt_label, so the
    # migration also creates the shared "Imported constructs" plasmid for it.
    # (The plan's Step 1 expected 2, which contradicts its own v2-variant
    # test; the placeholder is spec §10.7 behaviour.)
    path = tmp_path / "v1.db"
    build_v1_database(path)
    get_engine(path)
    engine = get_engine(path)
    with get_session(engine) as session:
        assert len(session.exec(select(Plasmid)).all()) == 3
        assert len(session.exec(select(Variant)).all()) == 2


def test_partial_migration_resumes(tmp_path: Path) -> None:
    """If a previous run renamed variant -> variant_v1, the next run resumes."""
    import sqlite3

    path = tmp_path / "partial.db"
    build_v1_database(path)
    conn = sqlite3.connect(path)
    conn.execute("ALTER TABLE variant RENAME TO variant_v1")
    conn.commit()
    conn.close()

    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        assert len(session.exec(select(Variant)).all()) == 2


def test_mid_run_crash_resumes(tmp_path: Path) -> None:
    """
    A crash after create_all but before the copy commits still resumes.

    Simulates the mid-migration state: variant renamed to variant_v1 and the
    v2 schema (variant table plus its indexes) already created, with no rows
    copied yet. The next run must drop the half-migrated variant table,
    recreate it, and copy from variant_v1.
    """
    import sqlite3

    from sqlalchemy import create_engine
    from sqlmodel import SQLModel

    path = tmp_path / "midrun.db"
    build_v1_database(path)
    conn = sqlite3.connect(path)
    conn.execute("ALTER TABLE variant RENAME TO variant_v1")
    conn.commit()
    conn.close()
    tmp_engine = create_engine(f"sqlite:///{path}")
    SQLModel.metadata.create_all(tmp_engine)
    tmp_engine.dispose()

    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        assert len(session.exec(select(Variant)).all()) == 2
        assert {v.label for v in session.exec(select(Variant)).all()} == {"v1", "v2"}


def test_variant_without_wt_label_gets_imported_plasmid(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    engine = get_engine(path)
    with get_session(engine) as session:
        v2 = session.exec(select(Variant).where(Variant.label == "v2")).one()
        plasmid = session.get(Plasmid, v2.plasmid_id)
        assert plasmid is not None
        assert plasmid.name == "Imported constructs"
        assert plasmid.sequence == ""
        assert plasmid.source == "legacy-import"
