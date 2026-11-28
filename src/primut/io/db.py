"""
SQLModel ORM layer for the PriMut persistent databank.

All persistence goes through SQLModel over SQLite (the stdlib ``sqlite3``
driver). The v2 table models live in :mod:`primut.io.models` and are
re-exported here so that ``from primut.io.db import Variant`` keeps working.
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

from sqlalchemy.engine import Engine
from sqlmodel import Session, create_engine

from primut.io.migrations import ensure_schema
from primut.io.models import (
    Amendment,
    CodingSequence,
    MutagenesisPlan,
    Note,
    PlanStep,
    PlanTarget,
    PlanVersion,
    Plasmid,
    Primer,
    StepOutcome,
    Variant,
    WildtypeSequence,
    _RecordBase,
)

__all__ = [
    "Amendment",
    "CodingSequence",
    "MutagenesisPlan",
    "Note",
    "PlanStep",
    "PlanTarget",
    "PlanVersion",
    "Plasmid",
    "Primer",
    "StepOutcome",
    "Variant",
    "WildtypeSequence",
    "_RecordBase",
    "get_engine",
    "get_session",
]


def _default_db_path() -> Path:
    """Return the default database path (``~/.primut/primut.db``)."""
    return Path.home() / ".primut" / "primut.db"


def get_engine(db_path: Path | str | None = None) -> Engine:
    """
    Create (or reuse) the SQLite engine for the given database path.

    :param db_path: the database file path; defaults to ``~/.primut/primut.db``.
    :return: a configured SQLAlchemy engine.
    """
    path = Path(db_path) if db_path else _default_db_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    engine = create_engine(f"sqlite:///{path}")
    ensure_schema(engine, path)
    return engine


@contextmanager
def get_session(engine: Engine) -> Iterator[Session]:
    """
    Provide a transactional database session.

    Commits on clean exit and rolls back if the context body raises, always
    closing the session.

    Note: if a caller catches a database exception (e.g. ``IntegrityError``)
    inside the context, it must call ``session.rollback()`` before leaving;
    otherwise the commit on exit raises ``PendingRollbackError``.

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
