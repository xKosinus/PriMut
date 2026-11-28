"""
High-level repository operations on mutagenesis plans, versions and targets.

This module is the persistence layer for the plan-first workflow: it owns plan
creation with its initial version, immutable plan versions, lifecycle status
changes and the plan-target associations. Every function takes the
:class:`Engine` and runs inside a transactional
:func:`~primut.io.db.get_session`, mirroring :mod:`primut.io.plasmid_io`.
"""

from __future__ import annotations

from datetime import datetime
from typing import cast

from sqlalchemy import Column, func
from sqlalchemy.engine import Engine
from sqlmodel import select

from primut.io.db import CodingSequence, MutagenesisPlan, PlanTarget, PlanVersion, Plasmid, Variant, get_session

#: Lifecycle statuses a mutagenesis plan may be in.
PLAN_STATUSES: tuple[str, ...] = ("draft", "active", "paused", "completed", "abandoned", "archived")


def create_plan(
    engine: Engine,
    *,
    name: str,
    base_plasmid_id: int,
    target_cds_id: int,
    settings_json: str = "{}",
    description: str = "",
    parent_plan_id: int | None = None,
    fork_variant_id: int | None = None,
    status: str = "draft",
) -> MutagenesisPlan:
    """
    Create a new mutagenesis plan together with its initial version 1.

    Validates that the base plasmid and target CDS exist and that the CDS
    belongs to the plasmid. The plan and its version are written in one
    transaction; any error rolls the whole thing back.

    :param engine: the database engine.
    :param name: the plan name (must be non-empty).
    :param base_plasmid_id: id of the base plasmid.
    :param target_cds_id: id of the target CDS on that plasmid.
    :param settings_json: serialized plan settings.
    :param description: free-form description.
    :param parent_plan_id: optional id of the plan this one was forked from.
    :param fork_variant_id: optional id of the variant the plan forks from.
    :param status: initial lifecycle status (validated).
    :return: the new :class:`MutagenesisPlan` with ``current_version == 1``.
    :raises ValueError: if the name is empty, the plasmid or CDS does not
        exist, the CDS does not belong to the plasmid, or the status is invalid.
    """
    if not name:
        msg = "plan name must not be empty"
        raise ValueError(msg)
    if status not in PLAN_STATUSES:
        msg = f"invalid plan status {status!r}; expected one of {PLAN_STATUSES}"
        raise ValueError(msg)
    with get_session(engine) as session:
        plasmid = session.get(Plasmid, base_plasmid_id)
        if plasmid is None:
            msg = f"base plasmid {base_plasmid_id} not found"
            raise ValueError(msg)
        cds = session.get(CodingSequence, target_cds_id)
        if cds is None or cds.plasmid_id != base_plasmid_id:
            msg = f"target CDS {target_cds_id} not found on plasmid {base_plasmid_id}"
            raise ValueError(msg)
        if parent_plan_id is not None and session.get(MutagenesisPlan, parent_plan_id) is None:
            msg = f"parent plan {parent_plan_id} not found"
            raise ValueError(msg)
        if fork_variant_id is not None and session.get(Variant, fork_variant_id) is None:
            msg = f"fork variant {fork_variant_id} not found"
            raise ValueError(msg)
        plan = MutagenesisPlan(
            name=name,
            base_plasmid_id=base_plasmid_id,
            target_cds_id=target_cds_id,
            base_sequence_hash=plasmid.sequence_hash,
            parent_plan_id=parent_plan_id,
            fork_variant_id=fork_variant_id,
            status=status,
            description=description,
            settings_json=settings_json,
            current_version=1,
        )
        session.add(plan)
        session.flush()
        session.add(
            PlanVersion(
                plan_id=plan.id or 0,
                version=1,
                parent_version_id=None,
                reason="initial",
                note="",
            )
        )
        return plan


def get_plan(engine: Engine, plan_id: int) -> MutagenesisPlan | None:
    """
    Fetch a plan by id.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the :class:`MutagenesisPlan`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.get(MutagenesisPlan, plan_id)


def list_plans(engine: Engine, *, status: str | None = None, limit: int | None = None) -> list[MutagenesisPlan]:
    """
    List plans, optionally filtered by status, most recently modified first.

    :param engine: the database engine.
    :param status: if given, only return plans with this status.
    :param limit: if given, return at most this many plans.
    :return: the matching :class:`MutagenesisPlan` records.
    """
    with get_session(engine) as session:
        statement = select(MutagenesisPlan)
        if status is not None:
            statement = statement.where(MutagenesisPlan.status == status)
        statement = statement.order_by(
            cast("Column[datetime | None]", MutagenesisPlan.modified_at).desc(),
            cast("Column[datetime]", MutagenesisPlan.created_at).desc(),
        )
        if limit is not None:
            statement = statement.limit(limit)
        return list(session.exec(statement).all())


def recent_plans(engine: Engine, limit: int = 10) -> list[MutagenesisPlan]:
    """
    List the most recently modified plans.

    :param engine: the database engine.
    :param limit: maximum number of plans to return.
    :return: the most recent :class:`MutagenesisPlan` records.
    """
    return list_plans(engine, limit=limit)


def update_plan_status(engine: Engine, plan_id: int, status: str) -> MutagenesisPlan | None:
    """
    Change a plan's lifecycle status.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param status: the new status (validated against the plan statuses).
    :return: the updated :class:`MutagenesisPlan`, or ``None`` if not found.
    :raises ValueError: if the status is not a valid plan status.
    """
    if status not in PLAN_STATUSES:
        msg = f"invalid plan status {status!r}; expected one of {PLAN_STATUSES}"
        raise ValueError(msg)
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            return None
        plan.status = status
        plan.modified_at = datetime.now()
        session.add(plan)
        return plan


def create_version(
    engine: Engine,
    plan_id: int,
    *,
    reason: str = "amend",
    note: str = "",
    parent_version_id: int | None = None,
) -> PlanVersion:
    """
    Create the next immutable version of a plan and make it current.

    The new version number is one above the plan's highest existing version;
    its ``parent_version_id`` defaults to the plan's current version. The
    version row and the plan's ``current_version``/``modified_at`` update
    happen in one transaction.

    :param engine: the database engine.
    :param plan_id: the plan to version.
    :param reason: why the version was created.
    :param note: free-form note attached to the version.
    :param parent_version_id: explicit parent version; defaults to the plan's
        current version (which must exist).
    :return: the new :class:`PlanVersion` row.
    :raises ValueError: if the plan does not exist, the explicit parent version
        does not belong to the plan, or the plan's current version row is missing.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        max_version = cast(
            "int | None",
            session.exec(select(func.max(PlanVersion.version)).where(PlanVersion.plan_id == plan_id)).one(),
        )
        next_version = (max_version or 0) + 1
        if parent_version_id is None:
            current = session.exec(
                select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
            ).first()
            if current is None:
                msg = f"plan {plan_id} has no version {plan.current_version} to branch from"
                raise ValueError(msg)
            parent_version_id = current.id
        else:
            parent = session.get(PlanVersion, parent_version_id)
            if parent is None or parent.plan_id != plan_id:
                msg = f"parent version {parent_version_id} not found on plan {plan_id}"
                raise ValueError(msg)
        version = PlanVersion(
            plan_id=plan_id,
            version=next_version,
            parent_version_id=parent_version_id,
            reason=reason,
            note=note,
        )
        session.add(version)
        plan.current_version = next_version
        plan.modified_at = datetime.now()
        session.add(plan)
        return version


def get_version(engine: Engine, plan_id: int, version: int) -> PlanVersion | None:
    """
    Fetch a plan version by plan id and version number.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param version: the version number.
    :return: the :class:`PlanVersion`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == version)
        ).first()


def list_versions(engine: Engine, plan_id: int) -> list[PlanVersion]:
    """
    List all versions of a plan, oldest first.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the plan's :class:`PlanVersion` records.
    """
    with get_session(engine) as session:
        return list(
            session.exec(
                select(PlanVersion)
                .where(PlanVersion.plan_id == plan_id)
                .order_by(cast("Column[int]", PlanVersion.version))
            ).all()
        )


def set_current_version(engine: Engine, plan_id: int, version: int) -> MutagenesisPlan | None:
    """
    Point a plan at an existing version of itself.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param version: the version number to make current (must exist on the plan).
    :return: the updated :class:`MutagenesisPlan`, or ``None`` if the plan or
        the version does not exist.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            return None
        exists = session.exec(
            select(PlanVersion.id).where(PlanVersion.plan_id == plan_id, PlanVersion.version == version).limit(1)
        ).first()
        if exists is None:
            return None
        plan.current_version = version
        plan.modified_at = datetime.now()
        session.add(plan)
        return plan


def add_target(engine: Engine, plan_id: int, variant_id: int, target_index: int = 0) -> PlanTarget:
    """
    Target a variant from a plan, idempotently.

    If the ``(plan_id, variant_id)`` pair already exists, the existing row is
    returned unchanged; a new row is only inserted when the pair is new.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param variant_id: the variant id to target.
    :param target_index: ordering index of the target within the plan.
    :return: the :class:`PlanTarget` row (existing or new).
    :raises ValueError: if the plan or the variant does not exist.
    """
    with get_session(engine) as session:
        if session.get(MutagenesisPlan, plan_id) is None:
            msg = f"target: plan {plan_id} not found"
            raise ValueError(msg)
        if session.get(Variant, variant_id) is None:
            msg = f"target: variant {variant_id} not found"
            raise ValueError(msg)
        existing = session.exec(
            select(PlanTarget).where(PlanTarget.plan_id == plan_id, PlanTarget.variant_id == variant_id)
        ).first()
        if existing is not None:
            return existing
        target = PlanTarget(plan_id=plan_id, variant_id=variant_id, target_index=target_index)
        session.add(target)
        session.flush()
        return target


def list_targets(engine: Engine, plan_id: int) -> list[PlanTarget]:
    """
    List the targets of a plan, by their ordering index.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the plan's :class:`PlanTarget` records.
    """
    with get_session(engine) as session:
        return list(
            session.exec(
                select(PlanTarget)
                .where(PlanTarget.plan_id == plan_id)
                .order_by(cast("Column[int]", PlanTarget.target_index))
            ).all()
        )


def remove_target(engine: Engine, plan_id: int, variant_id: int) -> bool:
    """
    Remove a target from a plan.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param variant_id: the variant id to untarget.
    :return: ``True`` if a row was deleted, ``False`` if the pair was absent.
    """
    with get_session(engine) as session:
        target = session.exec(
            select(PlanTarget).where(PlanTarget.plan_id == plan_id, PlanTarget.variant_id == variant_id)
        ).first()
        if target is None:
            return False
        session.delete(target)
        return True
