"""Tests for schema versioning and migration."""

from __future__ import annotations

from datetime import datetime, tzinfo
from pathlib import Path

import pytest
from sqlalchemy import inspect
from sqlmodel import select

from primut.io import migrations
from primut.io.db import Plasmid, Variant, get_engine, get_session
from tests._v1_fixture import build_v1_database


class _FixedDatetime(datetime):
    """A :class:`datetime` whose ``now`` always returns the same instant."""

    @classmethod
    def now(cls, tz: tzinfo | None = None) -> _FixedDatetime:
        del tz
        return cls(2026, 11, 28, 12, 0, 0)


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

        # Data fidelity of the migrated v1 row.
        assert v1.dna == "ATGAAATAG"
        assert v1.mutations == "K2N"
        assert v1.wt_label == "3FCR_WT"

        wt = session.exec(select(Plasmid).where(Plasmid.name == "3FCR_WT")).one()
        assert wt.sequence == "ATGAAATAG"
        assert wt.topology == "linear"
        assert wt.source == "legacy"
        assert wt.is_reference is True
        assert v1.plasmid_id == wt.id
        protein_only = session.exec(select(Plasmid).where(Plasmid.name == "protein_only")).one()
        assert protein_only.sequence == ""


def test_v1_migration_stamps_version_with_drop(tmp_path: Path) -> None:
    """The drop of variant_v1 and the version stamp commit together."""
    path = tmp_path / "v1.db"
    build_v1_database(path)
    engine = get_engine(path)
    assert migrations.get_schema_version(engine) == 2
    assert "variant_v1" not in inspect(engine).get_table_names()


def test_v1_migration_creates_backup(tmp_path: Path) -> None:
    path = tmp_path / "v1.db"
    build_v1_database(path)
    get_engine(path)
    assert list(tmp_path.glob("v1.db.bak-*"))


def test_backup_database_collision_safe(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    path = tmp_path / "databank.db"
    path.write_bytes(b"database")
    # Freeze the timestamp so both backups would compute the same name.
    monkeypatch.setattr(migrations, "datetime", _FixedDatetime)

    first = migrations.backup_database(path)
    second = migrations.backup_database(path)

    assert first != second
    assert first.exists() and second.exists()
    assert first.read_bytes() == second.read_bytes() == b"database"
    assert not list(tmp_path.glob(".*.tmp"))


def test_backup_database_failure_reports_paths(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    missing = tmp_path / "missing.db"

    def fail_copy(src: Path, dst: Path) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(migrations.shutil, "copy2", fail_copy)
    with pytest.raises(OSError, match=r"missing\.db\.bak-") as excinfo:
        migrations.backup_database(missing)
    assert str(missing) in str(excinfo.value)
    assert not list(tmp_path.glob("*.bak-*"))
    assert not list(tmp_path.glob(".*.tmp"))


def test_post_copy_pre_version_state_does_not_duplicate(tmp_path: Path) -> None:
    """
    A crash after the copy commits but before the version stamp still resumes.

    The v1 variant table is gone and ``plasmid`` is populated, but
    ``user_version`` reads 0 again. Re-running the migration must not create
    duplicate wild-type plasmids or raise.
    """
    path = tmp_path / "postcopy.db"
    build_v1_database(path)
    get_engine(path)
    migrations.set_schema_version(get_engine(path), 0)

    engine = get_engine(path)

    assert migrations.get_schema_version(engine) == 2
    with get_session(engine) as session:
        names = sorted(p.name for p in session.exec(select(Plasmid)).all() if p.source == "legacy")
        assert names == ["3FCR_WT", "protein_only"]
        assert len(session.exec(select(Plasmid)).all()) == 3
        assert len(session.exec(select(Variant)).all()) == 2


def test_both_tables_state_does_not_duplicate(tmp_path: Path) -> None:
    """A re-run from the both-tables state reuses existing WTs instead of duplicating."""
    import sqlite3

    path = tmp_path / "both.db"
    build_v1_database(path)
    get_engine(path)
    migrations.set_schema_version(get_engine(path), 0)
    # Recreate the both-tables state: a stale variant_v1 next to the v2 tables.
    conn = sqlite3.connect(path)
    conn.executescript(
        """
        CREATE TABLE variant_v1 (
            id INTEGER PRIMARY KEY,
            created_at DATETIME,
            modified_at DATETIME,
            label VARCHAR,
            mutations VARCHAR,
            dna VARCHAR,
            wt_label VARCHAR
        );
        INSERT INTO variant_v1 (label, mutations, dna, wt_label)
        VALUES ('v1', 'K2N', 'ATGAAATAG', '3FCR_WT');
        """
    )
    conn.commit()
    conn.close()

    engine = get_engine(path)

    assert migrations.get_schema_version(engine) == 2
    assert "variant_v1" not in inspect(engine).get_table_names()
    with get_session(engine) as session:
        legacy = [p.name for p in session.exec(select(Plasmid)).all() if p.source == "legacy"]
        assert sorted(legacy) == ["3FCR_WT", "protein_only"]
        assert len(session.exec(select(Variant)).all()) == 1
        v1 = session.exec(select(Variant).where(Variant.label == "v1")).one()
        wt = session.exec(select(Plasmid).where(Plasmid.name == "3FCR_WT")).one()
        assert v1.plasmid_id == wt.id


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
