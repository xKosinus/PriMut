"""
Repository operations for notes attached to plans, variants, steps, plasmids or annotations.

Notes are free-form, user-editable records whose ``subject_id`` is always a
string (decimal row id or annotation UUID). Every function takes the
:class:`Engine` and runs inside a transactional
:func:`~primut.io.db.get_session` context, mirroring :mod:`primut.io.variant_io`.
"""

from __future__ import annotations

from datetime import datetime
from typing import cast

from sqlalchemy import Column, or_
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io.db import Note, get_session

#: Subject kinds a note may be attached to.
SUBJECT_TYPES: frozenset[str] = frozenset({"plan", "variant", "step", "plasmid", "annotation"})


def add_note(
    engine: Engine,
    *,
    subject_type: str,
    subject_id: int | str,
    body: str,
    author: str = "",
    tags: str = "",
    pinned: bool = False,
) -> Note:
    """
    Insert a new note attached to a subject record or annotation.

    :param engine: the database engine.
    :param subject_type: one of :data:`SUBJECT_TYPES`.
    :param subject_id: the subject's id as a decimal string or annotation UUID.
    :param body: the note text.
    :param author: optional author name.
    :param tags: optional comma-separated tag string.
    :param pinned: whether the note starts pinned.
    :return: the new :class:`Note`.
    :raises ValueError: if ``subject_type`` is not in :data:`SUBJECT_TYPES`.
    """
    if subject_type not in SUBJECT_TYPES:
        msg = f"unknown subject type: {subject_type!r}"
        raise ValueError(msg)
    with get_session(engine) as session:
        note = Note(
            subject_type=subject_type,
            subject_id=str(subject_id),
            body=body,
            author=author,
            tags=tags,
            pinned=pinned,
        )
        session.add(note)
        session.flush()
        return note


def list_notes(
    engine: Engine,
    subject_type: str,
    subject_id: int | str,
    include_archived: bool = False,
) -> list[Note]:
    """
    List all notes for one subject, pinned first.

    :param engine: the database engine.
    :param subject_type: the subject kind.
    :param subject_id: the subject's id as a decimal string or annotation UUID.
    :param include_archived: when ``False`` (default), archived notes are excluded.
    :return: notes ordered by pinned descending, created ascending, id ascending.
    """
    with get_session(engine) as session:
        statement = select(Note).where(Note.subject_type == subject_type, Note.subject_id == str(subject_id))
        if not include_archived:
            statement = statement.where(cast("Column[bool]", Note.archived).is_(False))
        return list(
            session.exec(
                statement.order_by(
                    cast("Column[bool]", Note.pinned).desc(),
                    cast("Column[datetime]", Note.created_at).asc(),
                    cast("Column[int | None]", Note.id).asc(),
                )
            ).all()
        )


def update_note(
    engine: Engine,
    note_id: int,
    *,
    body: str | None = None,
    tags: str | None = None,
    pinned: bool | None = None,
) -> Note | None:
    """
    Update an existing note (only non-``None`` arguments are changed).

    :param engine: the database engine.
    :param note_id: the note id.
    :param body: new note text, or ``None`` to keep.
    :param tags: new tag string, or ``None`` to keep.
    :param pinned: new pinned state, or ``None`` to keep.
    :return: the updated :class:`Note`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        note = session.get(Note, note_id)
        if note is None:
            return None
        if body is not None:
            note.body = body
        if tags is not None:
            note.tags = tags
        if pinned is not None:
            note.pinned = pinned
        note.modified_at = datetime.now()
        session.add(note)
        return note


def archive_note(engine: Engine, note_id: int) -> Note | None:
    """
    Archive a note, hiding it from default listings and search.

    :param engine: the database engine.
    :param note_id: the note id.
    :return: the archived :class:`Note`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        note = session.get(Note, note_id)
        if note is None:
            return None
        note.archived = True
        note.modified_at = datetime.now()
        session.add(note)
        return note


def search_notes(engine: Engine, query: str, *, subject_type: str | None = None) -> list[Note]:
    """
    Search non-archived notes by substring in body or tags, case-insensitively.

    :param engine: the database engine.
    :param query: substring to match against body and tags.
    :param subject_type: if given, only search notes of this subject kind.
    :return: matching notes ordered by pinned descending, created descending, id ascending.
    """
    with get_session(engine) as session:
        statement = select(Note).where(cast("Column[bool]", Note.archived).is_(False))
        if query:
            pattern = f"%{query}%"
            statement = statement.where(
                or_(
                    cast("Column[str]", Note.body).ilike(pattern),
                    cast("Column[str]", Note.tags).ilike(pattern),
                )
            )
        if subject_type is not None:
            statement = statement.where(Note.subject_type == subject_type)
        return list(
            session.exec(
                statement.order_by(
                    cast("Column[bool]", Note.pinned).desc(),
                    cast("Column[datetime]", Note.created_at).desc(),
                    cast("Column[int | None]", Note.id).asc(),
                )
            ).all()
        )
