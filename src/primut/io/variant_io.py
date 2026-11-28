"""
High-level repository operations on the variant databank (v2).

Every function takes the :class:`Engine` and runs inside a transactional
:func:`~primut.io.db.get_session` context, mirroring :mod:`primut.io.plasmid_io`.
Variants created without an explicit plasmid are attached to a shared
``"Imported constructs"`` placeholder so that the v2 schema's plasmid link is
always populated for new rows.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime
from typing import cast

from sqlalchemy import Column
from sqlalchemy.engine import Engine
from sqlmodel import Session, select

from primut.core.mutation import mutation_position
from primut.io.db import (
    Amendment,
    MutagenesisPlan,
    PlanStep,
    PlanTarget,
    Plasmid,
    Variant,
    get_session,
)
from primut.io.plasmid_io import sequence_hash

#: Name of the shared plasmid used for variants imported without a construct.
IMPORTED_CONSTRUCTS_NAME = "Imported constructs"

#: Provenance string of the imported placeholder plasmid.
IMPORTED_CONSTRUCTS_SOURCE = "legacy-import"

#: In-memory undo stack of databank snapshots (label → mutations, full state).
_undo_stack: list[tuple[dict[str, str], dict[str, _VariantRestore]]] = []


def canonical_mutations(mutations: str | list[str]) -> str:
    """
    Canonicalize a mutation string or list into a comma-joined, deduplicated, position-sorted string.

    Entries are split on commas and whitespace, stripped, and empty entries as
    well as the literal placeholder ``"(none)"`` are dropped. Duplicates are
    removed and the remaining mutations are sorted by
    :func:`~primut.core.mutation.mutation_position`.

    :param mutations: comma-joined string, whitespace-separated string, or list.
    :return: the canonical mutation string (``""`` if nothing remains).
    """
    items = mutations if isinstance(mutations, list) else mutations.replace(",", " ").split()
    cleaned = [item.strip() for item in items]
    cleaned = [item for item in cleaned if item and item != "(none)"]
    unique = list(dict.fromkeys(cleaned))
    return ",".join(sorted(unique, key=mutation_position))


def _mutation_count(mutations: str) -> int:
    """Return the number of non-empty comma-separated mutations in a string."""
    if not mutations:
        return 0
    return len([m for m in mutations.split(",") if m.strip()])


def _get_or_create_imported_plasmid(session: Session) -> Plasmid:
    """
    Find or create the shared ``"Imported constructs"`` placeholder plasmid.

    The placeholder is created with an empty sequence and the hash of ``""``;
    the actual sequence of an imported variant lives on ``Variant.dna``.

    :param session: the open database session.
    :return: the placeholder :class:`Plasmid` row.
    """
    existing = session.exec(select(Plasmid).where(Plasmid.name == IMPORTED_CONSTRUCTS_NAME)).first()
    if existing is not None:
        return existing
    placeholder = Plasmid(
        name=IMPORTED_CONSTRUCTS_NAME,
        sequence="",
        source=IMPORTED_CONSTRUCTS_SOURCE,
        sequence_hash=sequence_hash(""),
        is_reference=False,
    )
    session.add(placeholder)
    session.flush()
    return placeholder


def add_variant(
    engine: Engine,
    label: str,
    mutations: str,
    *,
    plasmid_id: int | None = None,
    cds_id: int | None = None,
    dna: str | None = None,
    status: str = "planned",
    verification: str = "none",
    origin: str = "databank",
    wt_label: str | None = None,
) -> Variant:
    """
    Insert a new variant into the databank.

    :param engine: the database engine.
    :param label: the unique variant label.
    :param mutations: the mutation string (canonicalized).
    :param plasmid_id: id of the construct the variant belongs to; when omitted,
        the shared ``"Imported constructs"`` placeholder is used.
    :param cds_id: optional id of the target CDS.
    :param dna: optional DNA sequence; its hash is stored in ``sequence_hash``.
    :param status: initial lifecycle status.
    :param verification: verification state.
    :param origin: provenance string.
    :param wt_label: legacy label of the parent WT sequence.
    :return: the new :class:`Variant`.
    """
    with get_session(engine) as session:
        if plasmid_id is None:
            plasmid_id = _get_or_create_imported_plasmid(session).id
        variant = Variant(
            label=label,
            mutations=canonical_mutations(mutations),
            plasmid_id=plasmid_id,
            cds_id=cds_id,
            dna=dna,
            sequence_hash=sequence_hash(dna) if dna is not None else "",
            status=status,
            verification=verification,
            origin=origin,
            wt_label=wt_label,
        )
        session.add(variant)
        session.flush()
        return variant


def get_variant(engine: Engine, label: str) -> Variant | None:
    """
    Fetch a single variant by label.

    :param engine: the database engine.
    :param label: the variant label.
    :return: the :class:`Variant`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.exec(select(Variant).where(Variant.label == label)).first()


def get_variant_by_id(engine: Engine, variant_id: int) -> Variant | None:
    """
    Fetch a single variant by its database id.

    :param engine: the database engine.
    :param variant_id: the variant id.
    :return: the :class:`Variant`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.get(Variant, variant_id)


def search_variants(
    engine: Engine,
    query: str = "",
    mutation_count: int | None = None,
    status: str | None = None,
    plasmid_id: int | None = None,
) -> list[Variant]:
    """
    Search variants by label substring and/or exact mutation count, status, plasmid.

    :param engine: the database engine.
    :param query: substring to match against the label (``""`` matches all).
    :param mutation_count: if given, only return variants with this many mutations.
    :param status: if given, only return variants with this status.
    :param plasmid_id: if given, only return variants on this plasmid.
    :return: matching :class:`Variant` records.
    """
    with get_session(engine) as session:
        statement = select(Variant)
        if query:
            label_column = cast("Column[str]", Variant.label)
            statement = statement.where(label_column.ilike(f"%{query}%"))
        if status is not None:
            statement = statement.where(Variant.status == status)
        if plasmid_id is not None:
            statement = statement.where(Variant.plasmid_id == plasmid_id)
        rows = list(session.exec(statement).all())
        if mutation_count is not None:
            rows = [r for r in rows if _mutation_count(r.mutations) == mutation_count]
        return rows


def update_variant(
    engine: Engine,
    label: str,
    *,
    mutations: str | None = None,
    dna: str | None = None,
    status: str | None = None,
    verification: str | None = None,
    notes: str | None = None,
    plasmid_id: int | None = None,
    cds_id: int | None = None,
) -> Variant | None:
    """
    Update an existing variant's fields (only non-``None`` arguments are changed).

    :param engine: the database engine.
    :param label: the variant label.
    :param mutations: new mutation string (canonicalized), or ``None`` to keep.
    :param dna: new DNA sequence, or ``None`` to keep.
    :param status: new status, or ``None`` to keep.
    :param verification: new verification state, or ``None`` to keep.
    :param notes: new notes, or ``None`` to keep.
    :param plasmid_id: new plasmid id, or ``None`` to keep.
    :param cds_id: new CDS id, or ``None`` to keep.
    :return: the updated :class:`Variant`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        variant = session.exec(select(Variant).where(Variant.label == label)).first()
        if variant is None:
            return None
        if mutations is not None:
            variant.mutations = canonical_mutations(mutations)
        if dna is not None:
            variant.dna = dna
            variant.sequence_hash = sequence_hash(dna)
        if status is not None:
            variant.status = status
        if verification is not None:
            variant.verification = verification
        if notes is not None:
            variant.notes = notes
        if plasmid_id is not None:
            variant.plasmid_id = plasmid_id
        if cds_id is not None:
            variant.cds_id = cds_id
        variant.modified_at = datetime.now()
        session.add(variant)
        return variant


def _referenced_variant_ids(session: Session, ids: list[int]) -> set[int]:
    """Return the subset of ``ids`` referenced by plans, steps, targets or amendments."""
    referenced: set[int] = set()
    for table, column in (
        (PlanStep, PlanStep.parent_variant_id),
        (PlanStep, PlanStep.child_variant_id),
        (PlanTarget, PlanTarget.variant_id),
        (MutagenesisPlan, MutagenesisPlan.fork_variant_id),
        (Amendment, Amendment.restart_variant_id),
    ):
        column_column = cast("Column[int]", column)
        rows = session.exec(select(table.id).where(column_column.in_(ids)).distinct()).all()
        for row in rows:
            referenced.add(cast("int", row))
    return referenced


def delete_variants(engine: Engine, labels: list[str]) -> int:
    """
    Delete variants by label, unless any of them is referenced.

    A variant is referenced when it appears in ``PlanStep.parent_variant_id``,
    ``PlanStep.child_variant_id``, ``PlanTarget.variant_id``,
    ``MutagenesisPlan.fork_variant_id`` or ``Amendment.restart_variant_id``.

    :param engine: the database engine.
    :param labels: the labels to delete.
    :return: the number of rows deleted.
    :raises ValueError: if any of the labels is referenced.
    """
    with get_session(engine) as session:
        label_column = cast("Column[str]", Variant.label)
        rows = {row.label: row for row in session.exec(select(Variant).where(label_column.in_(labels))).all()}
        ids = [row.id for row in rows.values() if row.id is not None]
        referenced = _referenced_variant_ids(session, ids)
        if referenced:
            labels_in = [row.label for row in rows.values() if row.id in referenced]
            msg = f"variant is referenced and cannot be deleted: {', '.join(labels_in)}"
            raise ValueError(msg)
        deleted = 0
        for label in labels:
            row = rows.get(label)
            if row is not None and row.id is not None:
                session.delete(row)
                deleted += 1
        return deleted


def archive_variants(engine: Engine, labels: list[str]) -> int:
    """
    Archive variants by marking them as abandoned.

    :param engine: the database engine.
    :param labels: the labels to archive.
    :return: the number of rows archived.
    """
    with get_session(engine) as session:
        count = 0
        for label in labels:
            variant = session.exec(select(Variant).where(Variant.label == label)).first()
            if variant is None:
                continue
            variant.status = "abandoned"
            variant.modified_at = datetime.now()
            session.add(variant)
            count += 1
        return count


def load_databank(engine: Engine) -> dict[str, str]:
    """
    Load the entire databank as a mapping of label → mutation string.

    :param engine: the database engine.
    :return: ``{label: mutations}``.
    """
    with get_session(engine) as session:
        rows = session.exec(select(Variant)).all()
        return {row.label: row.mutations for row in rows}


@dataclass(frozen=True)
class _VariantRestore:
    """Snapshot of a variant row captured before an undo restores the databank."""

    label: str
    mutations: str
    plasmid_id: int | None
    cds_id: int | None
    dna: str | None
    status: str
    verification: str
    sequence_hash: str


def push_undo(engine: Engine, state: dict[str, str]) -> None:
    """
    Push a full databank snapshot onto the in-memory undo stack.

    Call this *before* a mutating databank operation. The state mapping is
    kept as-is (the GUI keys its own undo bookkeeping by it), and the current
    variant rows are captured alongside it so a variant deleted or edited by
    that operation can be restored with its plasmid, CDS, DNA, status,
    verification and hash.

    :param engine: the database engine.
    :param state: the snapshot (label → mutations) to push.
    """
    with get_session(engine) as session:
        rows = list(session.exec(select(Variant)).all())
    _undo_stack.append((state, {snapshot.label: snapshot for snapshot in map(_snapshot_variant, rows)}))


def _snapshot_variant(row: Variant) -> _VariantRestore:
    """Capture the restorable fields of a variant row."""
    return _VariantRestore(
        label=row.label,
        mutations=row.mutations,
        plasmid_id=row.plasmid_id,
        cds_id=row.cds_id,
        dna=row.dna,
        status=row.status,
        verification=row.verification,
        sequence_hash=row.sequence_hash,
    )


def _resolve_plasmid_id(session: Session, snapshot: _VariantRestore) -> int:
    """
    Resolve the plasmid a restored variant belongs to.

    The captured ``plasmid_id`` is used when that plasmid still exists;
    otherwise the plasmid is looked up by the variant's DNA hash. The shared
    imported placeholder is the last resort.

    :param session: the open database session.
    :param snapshot: the captured variant state.
    :return: the plasmid id to attach the restored variant to.
    """
    if snapshot.plasmid_id is not None and session.get(Plasmid, snapshot.plasmid_id) is not None:
        return snapshot.plasmid_id
    hash_value = snapshot.sequence_hash or (sequence_hash(snapshot.dna) if snapshot.dna is not None else "")
    if hash_value:
        match = session.exec(
            select(Plasmid).where(Plasmid.sequence_hash == hash_value).order_by(cast("Column[int]", Plasmid.id))
        ).first()
        if match is not None and match.id is not None:
            return match.id
    return _placeholder_plasmid_id(session)


def apply_undo(engine: Engine) -> dict[str, str] | None:
    """
    Pop and restore the most recent databank snapshot.

    The whole databank is replaced by the snapshot taken by
    :func:`push_undo`. Variants captured before the undo keep their plasmid,
    CDS, DNA, status, verification and hash. Labels that were not present in
    the captured rows (e.g. a "new" row that never existed) are attached to
    the shared imported placeholder; when a captured row's plasmid has since
    been deleted, the plasmid is resolved by the variant's DNA hash first.

    :param engine: the database engine.
    :return: the restored snapshot, or ``None`` if the stack is empty.
    """
    if not _undo_stack:
        return None
    state, snapshots = _undo_stack.pop()
    with get_session(engine) as session:
        for variant in session.exec(select(Variant)).all():
            session.delete(variant)
        session.flush()
        # Flushing the deletes expires the ORM state; the captured snapshots
        # are plain values, so they survive expunging the session.
        session.expunge_all()
        for label, mutations in state.items():
            snapshot = snapshots.get(label)
            if snapshot is None:
                session.add(Variant(label=label, mutations=mutations, plasmid_id=_placeholder_plasmid_id(session)))
                continue
            session.add(
                Variant(
                    label=label,
                    mutations=mutations,
                    plasmid_id=_resolve_plasmid_id(session, snapshot),
                    cds_id=snapshot.cds_id,
                    dna=snapshot.dna,
                    status=snapshot.status,
                    verification=snapshot.verification,
                    sequence_hash=snapshot.sequence_hash,
                )
            )
    return state


def _placeholder_plasmid_id(session: Session) -> int:
    """
    Return the id of the shared imported placeholder plasmid, creating it if needed.

    :param session: the open database session.
    :return: the placeholder plasmid's id.
    """
    placeholder = _get_or_create_imported_plasmid(session)
    if placeholder.id is None:
        msg = "imported plasmid has no id after flush"
        raise RuntimeError(msg)
    return placeholder.id
