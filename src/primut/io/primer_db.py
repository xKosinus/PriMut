"""
Repository operations on the reusable primer library (v2).

Every function takes the :class:`Engine` and runs inside a transactional
:func:`~primut.io.db.get_session` context, mirroring the other ``*_io``
repository modules. The file-based primer export/import lives in
:mod:`primut.io.primer_io` and is intentionally separate.
"""

from __future__ import annotations

from datetime import datetime

from sqlalchemy.engine import Engine
from sqlmodel import col, or_, select

from primut.io.db import Primer, get_session


def add_primer(
    engine: Engine,
    *,
    name: str,
    sequence: str,
    tm: float | None = None,
    gc: float | None = None,
    source: str = "manual",
    notes: str = "",
) -> Primer:
    """
    Create a primer row in the library.

    :param engine: the database engine.
    :param name: primer name; must be non-empty after stripping.
    :param sequence: primer sequence; must be non-empty after stripping.
        Stored stripped and uppercased.
    :param tm: optional melting temperature in °C.
    :param gc: optional GC content percentage.
    :param source: provenance string (default ``"manual"``).
    :param notes: free-form notes.
    :return: the persisted :class:`Primer`.
    :raises ValueError: if ``name`` or ``sequence`` is empty after stripping.
    """
    clean_name = name.strip()
    clean_sequence = sequence.strip().upper()
    if not clean_name:
        raise ValueError("Primer name must not be empty")
    if not clean_sequence:
        raise ValueError("Primer sequence must not be empty")
    primer = Primer(name=clean_name, sequence=clean_sequence, tm=tm, gc=gc, source=source, notes=notes)
    with get_session(engine) as session:
        session.add(primer)
        session.flush()
    return primer


def get_primer(engine: Engine, primer_id: int) -> Primer | None:
    """
    Fetch one primer by id.

    :param engine: the database engine.
    :param primer_id: the primer's primary key.
    :return: the :class:`Primer`, or ``None`` if it does not exist.
    """
    with get_session(engine) as session:
        return session.get(Primer, primer_id)


def list_primers(engine: Engine, query: str = "") -> list[Primer]:
    """
    List primers, optionally filtered by a case-insensitive name or sequence substring.

    :param engine: the database engine.
    :param query: optional substring matched against name or sequence.
    :return: matching :class:`Primer` rows ordered by name.
    """
    with get_session(engine) as session:
        statement = select(Primer)
        if query:
            pattern = f"%{query.strip()}%"
            statement = statement.where(or_(col(Primer.name).ilike(pattern), col(Primer.sequence).ilike(pattern)))
        statement = statement.order_by(col(Primer.name))
        return list(session.exec(statement).all())


def update_primer(
    engine: Engine,
    primer_id: int,
    *,
    name: str | None = None,
    sequence: str | None = None,
    tm: float | None = None,
    gc: float | None = None,
    notes: str | None = None,
) -> Primer | None:
    """
    Update the given fields of a primer; unset fields are left untouched.

    A non-``None`` ``sequence`` is stripped and uppercased. ``modified_at`` is
    stamped whenever anything changes.

    :param engine: the database engine.
    :param primer_id: the primer's primary key.
    :param name: new name, or ``None`` to keep the current one.
    :param sequence: new sequence (uppercased), or ``None`` to keep the current one.
    :param tm: new melting temperature, or ``None`` to keep the current one.
    :param gc: new GC content, or ``None`` to keep the current one.
    :param notes: new notes, or ``None`` to keep the current one.
    :return: the updated :class:`Primer`, or ``None`` if no row exists.
    """
    with get_session(engine) as session:
        primer = session.get(Primer, primer_id)
        if primer is None:
            return None
        if name is not None:
            primer.name = name
        if sequence is not None:
            primer.sequence = sequence.upper()
        if tm is not None:
            primer.tm = tm
        if gc is not None:
            primer.gc = gc
        if notes is not None:
            primer.notes = notes
        primer.modified_at = datetime.now()
        session.add(primer)
        session.flush()
    return primer


def delete_primer(engine: Engine, primer_id: int) -> bool:
    """
    Delete a primer by id.

    :param engine: the database engine.
    :param primer_id: the primer's primary key.
    :return: ``True`` if a row was deleted, ``False`` otherwise.
    """
    with get_session(engine) as session:
        primer = session.get(Primer, primer_id)
        if primer is None:
            return False
        session.delete(primer)
        session.flush()
        return True
