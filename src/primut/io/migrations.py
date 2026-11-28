"""
Schema versioning and bootstrap for the PriMut database.

The database's schema version is stored in SQLite's ``PRAGMA user_version``.
:func:`ensure_schema` bootstraps a new database at
:data:`CURRENT_SCHEMA_VERSION` and validates the version of existing ones.
The v1-to-v2 data migration is added in Task 3.
"""

from __future__ import annotations

from pathlib import Path

from sqlalchemy.engine import Engine
from sqlmodel import SQLModel

CURRENT_SCHEMA_VERSION = 2


class SchemaVersionError(RuntimeError):
    """Raised when a database has an unsupported schema version."""


def get_schema_version(engine: Engine) -> int:
    """
    Read the schema version from the database.

    :param engine: the engine to query.
    :return: the stored schema version (0 for a new/empty database).
    """
    with engine.connect() as conn:
        return int(conn.exec_driver_sql("PRAGMA user_version").scalar_one())


def set_schema_version(engine: Engine, version: int) -> None:
    """
    Store the schema version in the database.

    :param engine: the engine to update.
    :param version: the schema version to store.
    """
    with engine.begin() as conn:
        conn.exec_driver_sql(f"PRAGMA user_version = {int(version)}")


def ensure_schema(engine: Engine, db_path: Path | None = None) -> None:
    """
    Ensure the database schema matches :data:`CURRENT_SCHEMA_VERSION`.

    A new (version 0) database is created at the current version. A database
    older than the current version needs a data migration; until that
    migration exists, a :class:`SchemaVersionError` is raised. A database
    newer than the current version is rejected.

    :param engine: the engine whose schema to ensure.
    :param db_path: the database file path (unused for now, kept for the
        v1 migration which reads the file for backup).
    """
    del db_path
    version = get_schema_version(engine)
    if version > CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} is newer than supported {CURRENT_SCHEMA_VERSION}")
    if version == 0:
        # v1 migration is added in Task 3; for now this is a new/empty database.
        SQLModel.metadata.create_all(engine)
        set_schema_version(engine, CURRENT_SCHEMA_VERSION)
        return
    SQLModel.metadata.create_all(engine)
    if version < CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} needs migration (Task 3)")
