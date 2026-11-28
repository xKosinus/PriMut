"""
High-level repository operations for plasmids and their CDS regions.

This module is the persistence layer between the editor document and the
database: it owns plasmid creation, immutable revisions, CDS bookkeeping and
the delete/referenced guards. Every function takes the :class:`Engine` and
runs inside a transactional :func:`~primut.io.db.get_session`.
"""

from __future__ import annotations

import hashlib
from datetime import datetime
from typing import Any, cast

from sqlalchemy import Column
from sqlalchemy.engine import Engine
from sqlmodel import Session, select

from primut.io.db import CodingSequence, MutagenesisPlan, Plasmid, Variant, get_session

#: Topologies a plasmid may declare.
_TOPOLOGIES: tuple[str, ...] = ("circular", "linear")


def sequence_hash(sequence: str) -> str:
    """
    Compute the case-insensitive SHA-256 hex digest of a nucleotide sequence.

    The sequence is upper-cased before hashing, so ``"atg"`` and ``"ATG"``
    produce the same digest.

    :param sequence: the nucleotide sequence.
    :return: the SHA-256 hex digest.
    """
    return hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()


def create_plasmid(
    engine: Engine,
    *,
    name: str,
    sequence: str,
    topology: str = "circular",
    annotations_json: str = "[]",
    description: str = "",
    source: str = "",
    parent_plasmid_id: int | None = None,
    is_reference: bool = False,
) -> Plasmid:
    """
    Insert a new plasmid.

    :param engine: the database engine.
    :param name: the plasmid name (must be non-empty).
    :param sequence: the nucleotide sequence.
    :param topology: ``"circular"`` or ``"linear"``.
    :param annotations_json: serialized annotation list.
    :param description: free-form description.
    :param source: provenance string.
    :param parent_plasmid_id: optional id of the parent plasmid.
    :param is_reference: whether the plasmid is a reference construct.
    :return: the new :class:`Plasmid` row.
    :raises ValueError: if the name is empty or the topology is invalid.
    """
    if not name:
        msg = "plasmid name must not be empty"
        raise ValueError(msg)
    if topology not in _TOPOLOGIES:
        msg = f"invalid topology {topology!r}; expected one of {_TOPOLOGIES}"
        raise ValueError(msg)
    with get_session(engine) as session:
        plasmid = Plasmid(
            name=name,
            sequence=sequence,
            topology=topology,
            annotations_json=annotations_json,
            description=description,
            source=source,
            sequence_hash=sequence_hash(sequence),
            parent_plasmid_id=parent_plasmid_id,
            is_reference=is_reference,
        )
        session.add(plasmid)
        session.flush()
        return plasmid


def get_plasmid(engine: Engine, plasmid_id: int) -> Plasmid | None:
    """
    Fetch a plasmid by id.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :return: the :class:`Plasmid`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.exec(select(Plasmid).where(Plasmid.id == plasmid_id)).first()


def get_plasmid_by_hash(engine: Engine, hash_value: str) -> Plasmid | None:
    """
    Fetch a plasmid by its (case-insensitive) sequence hash.

    :param engine: the database engine.
    :param hash_value: the SHA-256 hex digest to look up.
    :return: the :class:`Plasmid`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.exec(select(Plasmid).where(Plasmid.sequence_hash == hash_value)).first()


def list_plasmids(engine: Engine, query: str = "") -> list[Plasmid]:
    """
    List plasmids, optionally filtered by a case-insensitive name substring.

    :param engine: the database engine.
    :param query: substring to match against the name (``""`` matches all).
    :return: the matching :class:`Plasmid` records.
    """
    with get_session(engine) as session:
        statement = select(Plasmid)
        if query:
            name_column = cast("Column[str]", Plasmid.name)
            statement = statement.where(name_column.ilike(f"%{query}%"))
        return list(session.exec(statement).all())


def create_revision(
    engine: Engine,
    plasmid_id: int,
    *,
    sequence: str | None = None,
    annotations_json: str | None = None,
    topology: str | None = None,
) -> Plasmid:
    """
    Create a new revision of an existing plasmid.

    Copies ``name``, ``description``, ``source`` and ``is_reference`` (plus any
    field not supplied) from the parent, sets ``revision`` to the parent's
    revision plus one, links ``parent_plasmid_id`` to the parent, and
    recomputes the sequence hash when the sequence changes. The parent row is
    left untouched.

    :param engine: the database engine.
    :param plasmid_id: id of the parent plasmid.
    :param sequence: new sequence, or ``None`` to keep the parent's.
    :param annotations_json: new annotations, or ``None`` to keep.
    :param topology: new topology, or ``None`` to keep (validated when given).
    :return: the new :class:`Plasmid` row.
    :raises ValueError: if the parent does not exist or the topology is invalid.
    """
    with get_session(engine) as session:
        parent = session.get(Plasmid, plasmid_id)
        if parent is None:
            msg = f"plasmid {plasmid_id} not found"
            raise ValueError(msg)
        if topology is not None and topology not in _TOPOLOGIES:
            msg = f"invalid topology {topology!r}; expected one of {_TOPOLOGIES}"
            raise ValueError(msg)
        new_sequence = parent.sequence if sequence is None else sequence
        revision = Plasmid(
            name=parent.name,
            sequence=new_sequence,
            topology=topology if topology is not None else parent.topology,
            annotations_json=annotations_json if annotations_json is not None else parent.annotations_json,
            description=parent.description,
            source=parent.source,
            sequence_hash=sequence_hash(new_sequence),
            revision=parent.revision + 1,
            parent_plasmid_id=parent.id,
            is_reference=parent.is_reference,
        )
        session.add(revision)
        session.flush()
        return revision


def update_plasmid_metadata(
    engine: Engine, plasmid_id: int, *, name: str | None = None, description: str | None = None
) -> Plasmid | None:
    """
    Update a plasmid's name and/or description.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :param name: new name, or ``None`` to keep.
    :param description: new description, or ``None`` to keep.
    :return: the updated :class:`Plasmid`, or ``None`` if not found.
    :raises ValueError: if a new name is empty.
    """
    with get_session(engine) as session:
        plasmid = session.get(Plasmid, plasmid_id)
        if plasmid is None:
            return None
        if name is not None:
            if not name:
                msg = "plasmid name must not be empty"
                raise ValueError(msg)
            plasmid.name = name
        if description is not None:
            plasmid.description = description
        plasmid.modified_at = datetime.now()
        session.add(plasmid)
        return plasmid


def is_referenced(engine: Engine, plasmid_id: int) -> bool:
    """
    Check whether anything references a plasmid.

    Consults ``Variant.plasmid_id``, ``MutagenesisPlan.base_plasmid_id`` and
    ``CodingSequence.plasmid_id``.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :return: ``True`` when at least one referencing row exists.
    """
    with get_session(engine) as session:
        return (
            session.exec(select(Variant.id).where(Variant.plasmid_id == plasmid_id).limit(1)).first() is not None
            or session.exec(
                select(MutagenesisPlan.id).where(MutagenesisPlan.base_plasmid_id == plasmid_id).limit(1)
            ).first()
            is not None
            or session.exec(select(CodingSequence.id).where(CodingSequence.plasmid_id == plasmid_id).limit(1)).first()
            is not None
        )


def delete_plasmid(engine: Engine, plasmid_id: int) -> bool:
    """
    Delete a plasmid unless it is referenced.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :return: ``True`` if a row was deleted, ``False`` if no plasmid existed.
    :raises ValueError: if the plasmid is referenced by variants, plans or CDS.
    """
    with get_session(engine) as session:
        plasmid = session.get(Plasmid, plasmid_id)
        if plasmid is None:
            return False
        if is_referenced(engine, plasmid_id):
            msg = f"plasmid {plasmid_id} is referenced and cannot be deleted"
            raise ValueError(msg)
        session.delete(plasmid)
        return True


def add_cds(
    engine: Engine,
    plasmid_id: int,
    *,
    name: str,
    start: int,
    end: int,
    strand: int = 1,
    frame: int = 0,
    protein: str | None = None,
    is_target: bool = False,
) -> CodingSequence:
    """
    Add a CDS region to a plasmid.

    Coordinates are half-open (``start`` inclusive, ``end`` exclusive) and must
    satisfy ``0 <= start < end <= len(plasmid.sequence)``; for circular
    plasmids the CDS still must not wrap around the origin (origin-spanning
    CDS are represented as segments in the editor, not here). Setting
    ``is_target`` clears the flag on the plasmid's other CDS rows.

    :param engine: the database engine.
    :param plasmid_id: id of the plasmid the CDS belongs to.
    :param name: the CDS name.
    :param start: start coordinate (inclusive).
    :param end: end coordinate (exclusive).
    :param strand: strand, ``1`` or ``-1``.
    :param frame: reading frame, ``0``, ``1`` or ``2``.
    :param protein: optional protein sequence.
    :param is_target: whether this CDS is the plasmid's target.
    :return: the new :class:`CodingSequence` row.
    :raises ValueError: if the plasmid does not exist or the coordinates are invalid.
    """
    with get_session(engine) as session:
        plasmid = session.get(Plasmid, plasmid_id)
        if plasmid is None:
            msg = f"plasmid {plasmid_id} not found"
            raise ValueError(msg)
        if start < 0 or end <= start or end > len(plasmid.sequence):
            msg = f"invalid CDS coordinates {start}..{end} for a plasmid of length {len(plasmid.sequence)}"
            raise ValueError(msg)
        if is_target:
            _clear_target_flags(session, plasmid_id)
        cds = CodingSequence(
            plasmid_id=plasmid_id,
            name=name,
            start=start,
            end=end,
            strand=strand,
            frame=frame,
            protein=protein,
            is_target=is_target,
        )
        session.add(cds)
        session.flush()
        return cds


def list_cds(engine: Engine, plasmid_id: int) -> list[CodingSequence]:
    """
    List the CDS rows of a plasmid.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :return: the plasmid's :class:`CodingSequence` records.
    """
    with get_session(engine) as session:
        return list(session.exec(select(CodingSequence).where(CodingSequence.plasmid_id == plasmid_id)).all())


def get_target_cds(engine: Engine, plasmid_id: int) -> CodingSequence | None:
    """
    Fetch the plasmid's target CDS.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :return: the target :class:`CodingSequence`, or ``None`` if there is none.
    """
    with get_session(engine) as session:
        return session.exec(
            select(CodingSequence).where(
                CodingSequence.plasmid_id == plasmid_id, cast(Any, CodingSequence.is_target).is_(True)
            )
        ).first()


def set_target_cds(engine: Engine, plasmid_id: int, cds_id: int) -> CodingSequence | None:
    """
    Make an existing CDS the plasmid's target.

    Clears ``is_target`` on every other CDS of the plasmid, then sets it on
    the chosen row.

    :param engine: the database engine.
    :param plasmid_id: the plasmid id.
    :param cds_id: the id of the CDS to make the target.
    :return: the target :class:`CodingSequence`, or ``None`` if the CDS does not
        exist or does not belong to the plasmid.
    """
    with get_session(engine) as session:
        cds = session.get(CodingSequence, cds_id)
        if cds is None or cds.plasmid_id != plasmid_id:
            return None
        _clear_target_flags(session, plasmid_id)
        cds.is_target = True
        session.add(cds)
        return cds


def deactivate_cds(engine: Engine, cds_id: int) -> CodingSequence | None:
    """
    Deactivate a CDS row.

    :param engine: the database engine.
    :param cds_id: the CDS id.
    :return: the updated :class:`CodingSequence`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        cds = session.get(CodingSequence, cds_id)
        if cds is None:
            return None
        cds.is_active = False
        session.add(cds)
        return cds


def _clear_target_flags(session: Session, plasmid_id: int) -> None:
    """
    Clear ``is_target`` on every CDS row of a plasmid.

    :param session: the open database session.
    :param plasmid_id: the plasmid id.
    """
    rows = session.exec(select(CodingSequence).where(CodingSequence.plasmid_id == plasmid_id)).all()
    for row in rows:
        if row.is_target:
            row.is_target = False
            session.add(row)
