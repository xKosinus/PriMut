"""High-level operations on the variant databank (SQLModel-backed)."""

from __future__ import annotations

from datetime import datetime
from typing import cast

from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io.db import Variant, get_session

#: In-memory undo stack of databank snapshots (label → mutations).
_undo_stack: list[dict[str, str]] = []


def load_databank(engine: Engine) -> dict[str, str]:
    """
    Load the entire databank as a mapping of label → mutation string.

    :param engine: the database engine.
    :return: ``{label: mutations}``.
    """
    with get_session(engine) as session:
        rows = session.exec(select(Variant)).all()
        return {row.label: row.mutations for row in rows}


def get_variant(engine: Engine, label: str) -> Variant | None:
    """
    Fetch a single variant by label.

    :param engine: the database engine.
    :param label: the variant label.
    :return: the :class:`Variant`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.exec(select(Variant).where(Variant.label == label)).first()


def search_variants(engine: Engine, query: str, mutation_count: int | None = None) -> list[Variant]:
    """
    Search variants by a label substring and/or exact mutation count.

    :param engine: the database engine.
    :param query: substring to match against the label (``""`` matches all).
    :param mutation_count: if given, only return variants with this many mutations.
    :return: matching :class:`Variant` records.
    """
    with get_session(engine) as session:
        statement = select(Variant)
        if query:
            from sqlalchemy import Column

            label_column = cast("Column[str]", Variant.label)
            statement = statement.where(label_column.ilike(f"%{query}%"))
        rows = list(session.exec(statement).all())
        if mutation_count is not None:
            rows = [r for r in rows if _mutation_count(r.mutations) == mutation_count]
        return rows


def _mutation_count(mutations: str) -> int:
    """Return the number of comma-separated mutations in a mutation string."""
    if not mutations:
        return 0
    return len([m for m in mutations.split(",") if m.strip()])


def add_variant(
    engine: Engine, label: str, mutations: str, dna: str | None = None, wt_label: str | None = None
) -> Variant:
    """
    Insert a new variant into the databank.

    :param engine: the database engine.
    :param label: the unique variant label.
    :param mutations: comma-joined mutation string.
    :param dna: optional DNA sequence.
    :param wt_label: optional label of the parent WT sequence.
    :return: the new :class:`Variant`.
    """
    with get_session(engine) as session:
        variant = Variant(label=label, mutations=mutations, dna=dna, wt_label=wt_label)
        session.add(variant)
        session.flush()
        return variant


def update_variant(
    engine: Engine,
    label: str,
    mutations: str | None = None,
    dna: str | None = None,
    wt_label: str | None = None,
) -> Variant | None:
    """
    Update an existing variant's fields (only non-``None`` arguments are changed).

    :param engine: the database engine.
    :param label: the variant label.
    :param mutations: new mutation string, or ``None`` to keep.
    :param dna: new DNA sequence, or ``None`` to keep.
    :param wt_label: new WT label, or ``None`` to keep.
    :return: the updated :class:`Variant`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        variant = session.exec(select(Variant).where(Variant.label == label)).first()
        if variant is None:
            return None
        if mutations is not None:
            variant.mutations = mutations
        if dna is not None:
            variant.dna = dna
        if wt_label is not None:
            variant.wt_label = wt_label
        variant.modified_at = datetime.now()
        session.add(variant)
        return variant


def delete_variants(engine: Engine, labels: list[str]) -> int:
    """
    Delete variants by label.

    :param engine: the database engine.
    :param labels: the labels to delete.
    :return: the number of rows deleted.
    """
    with get_session(engine) as session:
        deleted = 0
        for label in labels:
            variant = session.exec(select(Variant).where(Variant.label == label)).first()
            if variant is not None:
                session.delete(variant)
                deleted += 1
        return deleted


def push_undo(engine: Engine, state: dict[str, str]) -> None:
    """
    Push a databank snapshot onto the in-memory undo stack.

    :param engine: the database engine.
    :param state: the snapshot (label → mutations) to push.
    """
    _undo_stack.append(state)


def apply_undo(engine: Engine) -> dict[str, str] | None:
    """
    Pop and restore the most recent databank snapshot.

    :param engine: the database engine.
    :return: the restored snapshot, or ``None`` if the stack is empty.
    """
    if not _undo_stack:
        return None
    state = _undo_stack.pop()
    # Restore: replace the whole databank with the snapshot.
    with get_session(engine) as session:
        for variant in session.exec(select(Variant)).all():
            session.delete(variant)
        session.flush()
        for label, mutations in state.items():
            session.add(Variant(label=label, mutations=mutations))
    return state
