"""
Schema versioning and bootstrap for the PriMut database.

The database's schema version is stored in SQLite's ``PRAGMA user_version``.
:func:`ensure_schema` bootstraps a new database at
:data:`CURRENT_SCHEMA_VERSION` and validates the version of existing ones.
A v1 database is migrated to v2 by :func:`migrate_v1_to_v2`; a timestamped
backup is taken via :func:`backup_database` before any mutation.
"""

from __future__ import annotations

import os
import shutil
import tempfile
from datetime import datetime
from hashlib import sha256
from pathlib import Path
from typing import TYPE_CHECKING, cast

import sqlalchemy.engine.row
from sqlalchemy import inspect, text
from sqlalchemy.engine import Connection, Engine
from sqlmodel import Session, SQLModel, select

from primut.io.models import Plasmid, Variant

if TYPE_CHECKING:
    from sqlalchemy import Column

CURRENT_SCHEMA_VERSION = 2

#: Plasmid name assigned to variants whose ``wt_label`` is missing or unknown.
IMPORTED_PLASMID_NAME = "Imported constructs"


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


def _sequence_hash(sequence: str) -> str:
    """Return the SHA-256 hex digest of an uppercased DNA sequence."""
    return sha256(sequence.upper().encode("utf-8")).hexdigest()


def _parse_timestamp(value: object) -> datetime:
    """
    Parse a v1 timestamp stored as ISO string or datetime.

    :param value: the stored timestamp (``str``, ``datetime`` or ``None``).
    :return: a :class:`~datetime.datetime`, or now() when unparseable.
    """
    if isinstance(value, datetime):
        return value
    if isinstance(value, str) and value:
        try:
            return datetime.fromisoformat(value)
        except ValueError:
            return datetime.now()
    return datetime.now()


def _v1_tables(engine: Engine) -> set[str]:
    """Return the set of table names present in the database."""
    return set(inspect(engine).get_table_names())


def _is_v1_database(engine: Engine, version: int) -> bool:
    """
    Decide whether an unversioned database is a v1 database.

    Detection looks at the table shape: a leftover ``variant_v1`` marks a
    partially completed migration; otherwise the v1 ``variant`` table must
    exist and the v2 ``plasmid`` table must not. Once the copy has committed
    the v1 table is gone (and ``user_version`` is stamped in the same
    transaction), so a database that only has the v2 ``variant`` table is not
    re-migrated even if its version stamp is missing.

    :param engine: the engine to inspect.
    :param version: the schema version read from the database.
    :return: ``True`` when the database should be migrated from v1.
    """
    existing = _v1_tables(engine)
    return version == 0 and ("variant_v1" in existing or ("variant" in existing and "plasmid" not in existing))


def backup_database(db_path: Path) -> Path:
    """
    Copy the database file to a timestamped backup next to it.

    The copy is written to a unique temporary file in the database directory
    and then moved into place with :func:`os.replace`, so two backups taken
    in the same second get distinct names and a failed copy never leaves a
    partial file under the final ``.bak-*`` name.

    :param db_path: the database file to back up.
    :return: the path of the created backup file.
    :raises OSError: annotated with both the destination and the database path
        if the backup cannot be written.
    """
    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    backup_path = db_path.with_name(f"{db_path.name}.bak-{timestamp}")
    fd, tmp_name = tempfile.mkstemp(prefix=f".{db_path.name}.bak-", suffix=".tmp", dir=db_path.parent)
    os.close(fd)
    tmp_path = Path(tmp_name)
    try:
        try:
            shutil.copy2(db_path, tmp_path)
        except OSError as exc:
            msg = f"could not back up database {db_path} to {backup_path}: {exc}"
            raise OSError(msg) from exc
        return _move_to_free_name(tmp_path, backup_path, db_path)
    except BaseException:
        tmp_path.unlink(missing_ok=True)
        raise


def _move_to_free_name(tmp_path: Path, backup_path: Path, db_path: Path) -> Path:
    """
    Move a completed backup to the first free ``.bak-*`` name.

    :param tmp_path: the temporary file holding the completed copy.
    :param backup_path: the preferred backup name.
    :param db_path: the database path, used in the error message.
    :return: the path the backup was moved to.
    """
    candidate = backup_path
    suffix = 1
    while candidate.exists():
        candidate = backup_path.with_name(f"{backup_path.name}-{suffix}")
        suffix += 1
    try:
        os.replace(tmp_path, candidate)
    except OSError as exc:
        msg = f"could not back up database {db_path} to {candidate}: {exc}"
        raise OSError(msg) from exc
    return candidate


def _read_v1_wildtypes(conn: Connection) -> list[tuple[str, str | None, datetime]]:
    """Read v1 ``wildtypesequence`` rows as (name, dna, created_at)."""
    rows = conn.execute(text("SELECT name, dna, created_at FROM wildtypesequence ORDER BY id")).mappings()
    return [
        (str(r["name"]), r["dna"] if isinstance(r["dna"], str) else None, _parse_timestamp(r["created_at"]))
        for r in rows
    ]


class _V1VariantRow:
    """One row of the v1 ``variant_v1`` table."""

    __slots__ = ("created_at", "dna", "id", "label", "modified_at", "mutations", "wt_label")

    def __init__(self, row: sqlalchemy.engine.row.RowMapping) -> None:
        self.id = row["id"]
        self.created_at = _parse_timestamp(row["created_at"])
        modified_at = row["modified_at"]
        self.modified_at = None if modified_at is None else _parse_timestamp(modified_at)
        self.label = str(row["label"]) if row["label"] is not None else ""
        self.mutations = str(row["mutations"]) if row["mutations"] is not None else ""
        self.dna: str | None = row["dna"] if isinstance(row["dna"], str) else None
        self.wt_label: str | None = row["wt_label"] if isinstance(row["wt_label"], str) else None


def _read_v1_variants(conn: Connection) -> list[_V1VariantRow]:
    """Read v1 ``variant_v1`` rows as typed row objects."""
    rows = conn.execute(
        text("SELECT id, created_at, modified_at, label, mutations, dna, wt_label FROM variant_v1 ORDER BY id")
    ).mappings()
    return [_V1VariantRow(r) for r in rows]


def migrate_v1_to_v2(engine: Engine, db_path: Path) -> None:
    """
    Migrate a v1 database to schema v2.

    The old ``variant`` table lacks the v2 columns, so it is renamed to
    ``variant_v1`` and the new v2 tables are created from the SQLModel
    metadata; rows are then copied over. The legacy ``wildtypesequence``
    table is kept for legacy imports, its rows are additionally copied into
    :class:`~primut.io.models.Plasmid`. A partially completed migration
    (leftover ``variant_v1``) is resumed by re-copying from it.

    The migration is idempotent across a crash after the copy commits: the v1
    variant table is dropped and ``PRAGMA user_version`` is stamped to
    :data:`CURRENT_SCHEMA_VERSION` in one transaction, and wild-type rows that
    were already imported (matched by name and ``source="legacy"``) are
    reused instead of being created twice.

    :param engine: the engine pointing at the v1 database.
    :param db_path: the database file path (accepted for the public interface;
        the rows are read through the engine).
    """
    del db_path
    with engine.begin() as conn:
        tables = _v1_tables(engine)
        if "variant" in tables and "variant_v1" not in tables:
            conn.exec_driver_sql("ALTER TABLE variant RENAME TO variant_v1")
        elif "variant" in tables:
            # Mid-run state: rename and create_all already ran, but the copy
            # did not commit. variant_v1 is the source of truth, so drop the
            # half-migrated v2 variant table (indexes go with it) and let
            # create_all recreate it below.
            conn.execute(text("DROP TABLE variant"))

    # Create the v2 tables (new variant, plasmid, ...); create_all is
    # a no-op for tables that already exist.
    SQLModel.metadata.create_all(engine)

    with engine.connect() as conn:
        wt_rows = _read_v1_wildtypes(conn)
        variant_rows = _read_v1_variants(conn)
        # Close out the read-only transaction before opening the write
        # session so the pooled connection is not left holding one.
        conn.rollback()

    with Session(engine, expire_on_commit=False) as session:
        wt_to_plasmid: dict[str, int] = {}
        for name, dna, created_at in wt_rows:
            plasmid = session.exec(
                select(Plasmid)
                .where(Plasmid.name == name, Plasmid.source == "legacy")
                .order_by(cast("Column[int]", Plasmid.id))
            ).first()
            if plasmid is None:
                sequence = dna or ""
                plasmid = Plasmid(
                    name=name,
                    sequence=sequence,
                    topology="linear",
                    source="legacy",
                    sequence_hash=_sequence_hash(sequence),
                    revision=1,
                    is_reference=True,
                    created_at=created_at,
                )
                session.add(plasmid)
                session.flush()
            if plasmid.id is None:
                msg = f"plasmid {name!r} has no id after flush"
                raise RuntimeError(msg)
            wt_to_plasmid[name] = plasmid.id

        imported_id: int | None = None

        def imported_plasmid_id() -> int:
            """
            Return the id of the shared "Imported constructs" plasmid.

            Created on first use with an empty sequence (the actual sequence
            belongs on the variant's ``dna``), then reused for all
            unresolvable variants.

            :return: the plasmid's id.
            """
            nonlocal imported_id
            if imported_id is None:
                imported = session.exec(
                    select(Plasmid)
                    .where(Plasmid.name == IMPORTED_PLASMID_NAME, Plasmid.source == "legacy-import")
                    .order_by(cast("Column[int]", Plasmid.id))
                ).first()
                if imported is None:
                    imported = Plasmid(
                        name=IMPORTED_PLASMID_NAME,
                        sequence="",
                        topology="linear",
                        source="legacy-import",
                        sequence_hash=_sequence_hash(""),
                        revision=1,
                        is_reference=False,
                    )
                    session.add(imported)
                    session.flush()
                if imported.id is None:
                    msg = "imported plasmid has no id after flush"
                    raise RuntimeError(msg)
                imported_id = imported.id
            return imported_id

        for row in variant_rows:
            if row.wt_label in wt_to_plasmid:
                plasmid_id = wt_to_plasmid[row.wt_label]
            else:
                # Missing/unknown wild type: every migrated variant still
                # needs a plasmid (spec §10.7).
                plasmid_id = imported_plasmid_id()
            variant = Variant(
                label=row.label,
                plasmid_id=plasmid_id,
                mutations=row.mutations,
                dna=row.dna,
                sequence_hash=_sequence_hash(row.dna or ""),
                status="achieved",
                verification="none",
                origin="databank",
                wt_label=row.wt_label,
                created_at=row.created_at,
                modified_at=row.modified_at,
            )
            session.add(variant)
            session.flush()

        # The copy succeeded; only now is the v1 table dropped. The version
        # stamp commits in the same transaction, so a crash after this point
        # cannot make the migration run again.
        session.execute(text("DROP TABLE variant_v1"))
        session.execute(text(f"PRAGMA user_version = {int(CURRENT_SCHEMA_VERSION)}"))
        session.commit()


def ensure_schema(engine: Engine, db_path: Path | None = None) -> None:
    """
    Ensure the database schema matches :data:`CURRENT_SCHEMA_VERSION`.

    A new (version 0) database is created at the current version. A v1
    database is migrated to v2 after a timestamped backup is taken. A
    database newer than the current version is rejected.

    :param engine: the engine whose schema to ensure.
    :param db_path: the database file path, required for v1 migration
        (used to create the timestamped backup).
    """
    version = get_schema_version(engine)
    if version > CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} is newer than supported {CURRENT_SCHEMA_VERSION}")
    if _is_v1_database(engine, version):
        if db_path is None:
            raise SchemaVersionError("v1 database migration requires a file path")
        backup_database(db_path)
        migrate_v1_to_v2(engine, db_path)
        set_schema_version(engine, CURRENT_SCHEMA_VERSION)
        return
    if version == 0:
        # New/empty database: bootstrap at the current version.
        SQLModel.metadata.create_all(engine)
        set_schema_version(engine, CURRENT_SCHEMA_VERSION)
        return
    SQLModel.metadata.create_all(engine)
    if version < CURRENT_SCHEMA_VERSION:
        raise SchemaVersionError(f"database schema version {version} needs migration")
