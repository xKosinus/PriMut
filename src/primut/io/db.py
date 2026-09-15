"""
SQLModel ORM layer for the PriMut persistent variant databank and WT sequences.

All persistence goes through SQLModel over SQLite (the stdlib ``sqlite3``
driver). Two table models, :class:`Variant` and :class:`WildtypeSequence`, share
the common :class:`_RecordBase` base (id, created_at, modified_at).
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from sqlalchemy.engine import Engine
from sqlmodel import Field, Session, SQLModel, create_engine


def _default_db_path() -> Path:
    """Return the default database path (``~/.primut/primut.db``)."""
    return Path.home() / ".primut" / "primut.db"


class _RecordBase(SQLModel):
    """Common audit fields shared by all persisted records."""

    id: int | None = Field(default=None, primary_key=True)
    created_at: datetime = Field(default_factory=datetime.now)
    modified_at: datetime | None = Field(default=None)


class Variant(_RecordBase, table=True):
    """A saved variant in the persistent databank."""

    label: str = Field(index=True, unique=True)
    mutations: str = Field(default="", index=True)
    dna: str | None = Field(default=None)
    wt_label: str | None = Field(default=None)


class WildtypeSequence(_RecordBase, table=True):
    """A saved wild-type sequence (DNA and/or protein)."""

    name: str = Field(index=True, unique=True)
    dna: str | None = Field(default=None)
    protein: str | None = Field(default=None)


def get_engine(db_path: Path | str | None = None) -> Engine:
    """
    Create (or reuse) the SQLite engine for the given database path.

    :param db_path: the database file path; defaults to ``~/.primut/primut.db``.
    :return: a configured SQLAlchemy engine.
    """
    path = Path(db_path) if db_path else _default_db_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    engine = create_engine(f"sqlite:///{path}")
    SQLModel.metadata.create_all(engine)
    return engine


@contextmanager
def get_session(engine: Engine) -> Iterator[Session]:
    """
    Provide a transactional database session.

    Commits on success and rolls back on error, always closing the session.

    :param engine: the engine to use.
    :yield: an open :class:`~sqlmodel.Session`.
    """
    with Session(engine, expire_on_commit=False) as session:
        try:
            yield session
            session.commit()
        except Exception:
            session.rollback()
            raise
