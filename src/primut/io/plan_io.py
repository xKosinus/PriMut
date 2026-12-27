"""
High-level repository operations on mutagenesis plans, versions and targets.

This module is the persistence layer for the plan-first workflow: it owns plan
creation with its initial version, immutable plan versions, lifecycle status
changes and the plan-target associations. Every function takes the
:class:`Engine` and runs inside a transactional
:func:`~primut.io.db.get_session`, mirroring :mod:`primut.io.plasmid_io`.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime
from typing import TYPE_CHECKING, Any, cast

from sqlalchemy import Column, func
from sqlalchemy.engine import Engine
from sqlmodel import col, select

from primut.io.db import (
    Amendment,
    CodingSequence,
    MutagenesisPlan,
    Note,
    PlanStep,
    PlanTarget,
    PlanVersion,
    Plasmid,
    StepOutcome,
    Variant,
    get_session,
)
from primut.io.variant_io import canonical_mutations

if TYPE_CHECKING:
    from sqlmodel import Session

    from primut.planning.amend import RestartCandidate
    from primut.planning.model import AvailableConstruct, PlanGraph

#: Lifecycle statuses a mutagenesis plan may be in.
PLAN_STATUSES: tuple[str, ...] = ("draft", "active", "paused", "completed", "abandoned", "archived")

#: Statuses a plan step may be in.
STEP_STATUSES: tuple[str, ...] = (
    "planned",
    "running",
    "achieved",
    "partial",
    "failed",
    "skipped",
    "superseded",
    "satisfied",
)

#: Outcomes a step execution may be recorded with.
OUTCOMES: tuple[str, ...] = ("achieved", "partial", "failed", "skipped")

#: Step statuses that no longer accept a recorded outcome.
_READ_ONLY_STEP_STATUSES: tuple[str, ...] = ("superseded", "satisfied")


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


def _get_or_create_plasmid_and_cds(
    session: Session,
    *,
    plasmid_name: str,
    sequence: str,
    topology: str,
    cds_name: str,
    cds_start: int,
    cds_end: int,
) -> tuple[Plasmid, CodingSequence]:
    """
    Return the plasmid and target CDS rows for a plan, reusing existing rows with the same sequence.

    A plasmid with an identical sequence (hash) and a CDS with identical coordinates are shared between
    plans, so variants built in one project are recognised as existing ones in the next.
    """
    from primut.io.plasmid_io import sequence_hash

    digest = sequence_hash(sequence)
    plasmid = session.exec(select(Plasmid).where(Plasmid.sequence_hash == digest)).first()
    if plasmid is None:
        plasmid = Plasmid(name=plasmid_name, sequence=sequence, topology=topology, sequence_hash=digest)
        session.add(plasmid)
        session.flush()
    cds = session.exec(
        select(CodingSequence).where(
            CodingSequence.plasmid_id == (plasmid.id or 0),
            CodingSequence.start == cds_start,
            CodingSequence.end == cds_end,
        )
    ).first()
    if cds is None:
        cds = CodingSequence(plasmid_id=plasmid.id or 0, name=cds_name, start=cds_start, end=cds_end, is_target=True)
        session.add(cds)
        session.flush()
    return plasmid, cds


def create_draft_plan(
    engine: Engine,
    *,
    name: str,
    plasmid_name: str,
    sequence: str,
    topology: str,
    cds_name: str,
    cds_start: int,
    cds_end: int,
    description: str = "",
) -> MutagenesisPlan:
    """
    Create a plasmid, its target CDS, and a draft plan in one transaction.

    This is the New Plan wizard's save path: either everything is written
    (plasmid, target CDS, plan with status ``"draft"``, and version 1) or
    nothing is, so a failed save can never leave a partial plan behind.

    :param engine: the database engine.
    :param name: the plan name (must be non-empty).
    :param plasmid_name: the new plasmid name (must be non-empty).
    :param sequence: the base DNA sequence.
    :param topology: ``"circular"`` or ``"linear"``.
    :param cds_name: the target CDS name.
    :param cds_start: CDS start coordinate (inclusive).
    :param cds_end: CDS end coordinate (exclusive).
    :param description: free-form plan description (the mutation wish list).
    :return: the new :class:`MutagenesisPlan` with ``current_version == 1``.
    :raises ValueError: if the name, plasmid name, topology, or coordinates are invalid.
    """
    if not name:
        msg = "plan name must not be empty"
        raise ValueError(msg)
    if not plasmid_name:
        msg = "plasmid name must not be empty"
        raise ValueError(msg)
    if topology not in ("circular", "linear"):
        msg = f"invalid topology {topology!r}; expected 'circular' or 'linear'"
        raise ValueError(msg)
    if cds_start < 0 or cds_end <= cds_start or cds_end > len(sequence):
        msg = f"invalid CDS coordinates {cds_start}..{cds_end} for a plasmid of length {len(sequence)}"
        raise ValueError(msg)
    with get_session(engine) as session:
        plasmid, cds = _get_or_create_plasmid_and_cds(
            session,
            plasmid_name=plasmid_name,
            sequence=sequence,
            topology=topology,
            cds_name=cds_name,
            cds_start=cds_start,
            cds_end=cds_end,
        )
        plan = MutagenesisPlan(
            name=name,
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
            base_sequence_hash=plasmid.sequence_hash,
            status="draft",
            description=description,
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


def _unique_label(session: Session, base: str) -> str:
    """Return ``base`` or ``base-2``/``base-3``... so the label is unique."""
    label = base
    suffix = 1
    while session.exec(select(Variant).where(Variant.label == label).limit(1)).first() is not None:
        suffix += 1
        label = f"{base}-{suffix}"
    return label


def _upsert_variant(session: Session, plan: MutagenesisPlan, node: Any, label_prefix: str) -> int:
    """Return the variant id for a graph node, reusing an existing row or creating one."""
    canonical = canonical_mutations(list(node.mutations))
    existing = session.exec(
        select(Variant).where(Variant.plasmid_id == plan.base_plasmid_id, Variant.mutations == canonical).limit(1)
    ).first()
    if existing is not None:
        return existing.id or 0
    if node.kind == "reuse":
        msg = f"reused node {node.node_id!r} has no variant row for plasmid {plan.base_plasmid_id}"
        raise ValueError(msg)
    base_label = (label_prefix + (node.label or node.node_id)).strip() or node.node_id or "variant"
    variant = Variant(
        label=_unique_label(session, base_label),
        mutations=canonical,
        plasmid_id=plan.base_plasmid_id,
        cds_id=plan.target_cds_id,
        # A construct only becomes achieved/verified through a recorded outcome, never through planning.
        status="planned" if node.status in ("achieved", "verified") else (node.status or "planned"),
        origin="planned",
    )
    session.add(variant)
    session.flush()
    return variant.id or 0


def _replace_targets(session: Session, plan_id: int, target_variant_ids: list[int]) -> None:
    """Replace the plan's PlanTarget rows with ``target_variant_ids`` in order."""
    existing = session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all()
    for row in existing:
        session.delete(row)
    session.flush()
    for index, variant_id in enumerate(target_variant_ids):
        session.add(PlanTarget(plan_id=plan_id, variant_id=variant_id, target_index=index))
    session.flush()


def _write_graph_rows(
    session: Session,
    version_id: int,
    plan: MutagenesisPlan,
    graph: Any,
    *,
    replace_targets: bool = True,
) -> dict[str, int]:
    """Write a graph's variants, targets, and steps onto a version (in the open session)."""
    from primut.planning.primer_design import StepPrimerResult, step_primers_to_json

    variant_ids: dict[str, int] = {}
    for node in graph.nodes:
        if node.kind == "root":
            continue
        variant_ids[node.node_id] = _upsert_variant(session, plan, node, graph.label_prefix)
    target_ids = [variant_ids[t.key] for t in graph.targets if t.key in variant_ids]
    if replace_targets:
        _replace_targets(session, plan.id or 0, target_ids)

    existing_steps = session.exec(select(PlanStep).where(PlanStep.plan_version_id == version_id)).all()
    for row in existing_steps:
        session.delete(row)
    session.flush()
    for step in graph.steps:
        parent_id = None if step.parent_key is None else variant_ids.get(step.parent_key)
        child_id = variant_ids.get(step.child_key)
        if child_id is None:
            msg = f"step child {step.child_key!r} has no variant row"
            raise ValueError(msg)
        primer_json = step_primers_to_json(
            StepPrimerResult(
                primers=step.primers,
                needs_manual_design=step.needs_manual_design,
                warnings=step.warnings,
            )
        )
        session.add(
            PlanStep(
                plan_version_id=version_id,
                round_number=step.round_number,
                order_in_round=step.order_in_round,
                parent_variant_id=parent_id,
                child_variant_id=child_id,
                mutations_added=canonical_mutations(list(step.mutations_added)),
                primer_set_json=primer_json,
                mode=step.mode,
                status=step.status,
                notes=step.notes,
            )
        )
    session.flush()
    return variant_ids


def _store_settings(plan: MutagenesisPlan, settings_json: str | None) -> None:
    """Merge plan-level ``settings_json`` (optional) into plan.settings_json (never a graph copy)."""
    stored: dict[str, Any] = {}
    if settings_json is not None:
        stored = json.loads(settings_json) if settings_json.strip() else {}
    elif plan.settings_json:
        stored = json.loads(plan.settings_json)
    stored.pop("graph", None)
    plan.settings_json = json.dumps(stored)


def save_plan_graph(
    engine: Engine,
    plan_id: int,
    graph: PlanGraph,
    *,
    settings_json: str | None = None,
    description: str | None = None,
    plan_note: str | None = None,
    allow_target_change: bool = False,
) -> PlanVersion:
    """
    Persist a plan graph onto the plan in one transaction.

    With ``allow_target_change`` a non-draft plan may also get a different target set (re-plan with edited
    targets); the plan's single target list is replaced. Variants dropped from the targets stay in the databank.

    A ``draft`` plan's current version is replaced in place; any other plan
    status gets a new ``PlanVersion(reason="replan")`` while earlier versions
    stay untouched. The graph is persisted relationally (``PlanStep`` / ``PlanTarget`` /
    ``Variant`` rows); ``settings_json`` stores plan-level inputs only.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param graph: the planned graph.
    :param settings_json: optional complete settings JSON object to store.
    :param description: optional new plan description.
    :param plan_note: optional plan note body (stored as a ``Note`` row).
    :return: the :class:`PlanVersion` the graph was written to.
    :raises ValueError: if the plan is missing or the graph references missing variants.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        current: PlanVersion | None = None
        if plan.status == "draft":
            version = session.exec(
                select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
            ).first()
            if version is None:
                msg = f"plan {plan_id} has no version {plan.current_version}"
                raise ValueError(msg)
        else:
            max_version = cast(
                "int | None",
                session.exec(select(func.max(PlanVersion.version)).where(PlanVersion.plan_id == plan_id)).one(),
            )
            current = session.exec(
                select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
            ).first()
            version = PlanVersion(
                plan_id=plan_id,
                version=(max_version or 0) + 1,
                parent_version_id=current.id if current is not None else None,
                reason="replan",
                note="",
            )
            session.add(version)
            session.flush()
            plan.current_version = version.version
        if plan.status != "draft" and not allow_target_change:
            _validate_unchanged_targets(session, plan_id, graph)
        version_id = version.id or 0
        _write_graph_rows(
            session, version_id, plan, graph, replace_targets=plan.status == "draft" or allow_target_change
        )
        if plan.status != "draft" and current is not None and current.id is not None:
            _carry_over_outcomes(session, current.id, version_id)
        _store_settings(plan, settings_json)
        if description is not None:
            plan.description = description
        plan.modified_at = datetime.now()
        session.add(plan)
        if plan_note:
            session.add(Note(subject_type="plan", subject_id=str(plan_id), body=plan_note))
        session.flush()
        return version


def _carry_over_outcomes(session: Session, old_version_id: int, new_version_id: int) -> None:
    """Copy recorded outcomes of finished steps of an older version onto the new version's matching steps."""
    old_by_child: dict[int, PlanStep] = {}
    for step in session.exec(select(PlanStep).where(PlanStep.plan_version_id == old_version_id)).all():
        old_by_child[step.child_variant_id] = step
    for step in session.exec(select(PlanStep).where(PlanStep.plan_version_id == new_version_id)).all():
        old = old_by_child.get(step.child_variant_id)
        if old is None or step.status != "achieved" or old.id is None or step.id is None:
            continue
        previous = session.exec(
            select(StepOutcome).where(StepOutcome.step_id == old.id).order_by(col(StepOutcome.id).desc())
        ).first()
        if previous is None:
            continue
        session.add(
            StepOutcome(
                step_id=step.id,
                outcome=previous.outcome,
                observed_mutations=previous.observed_mutations,
                unexpected_mutations=previous.unexpected_mutations,
                sequence_verified=previous.sequence_verified,
                clone_label=previous.clone_label,
                recorded_by=previous.recorded_by,
            )
        )
    session.flush()


def _validate_unchanged_targets(session: Session, plan_id: int, graph: Any) -> None:
    """Raise ``ValueError`` when ``graph`` changes the plan's target set."""
    existing_sets: set[str] = set()
    for target_row in session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all():
        variant = session.get(Variant, target_row.variant_id)
        if variant is not None:
            existing_sets.add(canonical_mutations(variant.mutations))
    new_sets = {canonical_mutations(list(t.mutations)) for t in graph.targets}
    if existing_sets != new_sets:
        msg = "changing a plan's target set requires a branch or a new plan"
        raise ValueError(msg)


def amend_version_note(
    base_version: int,
    failed_step_key: str,
    superseded_keys: tuple[str, ...],
    retained: tuple[str, ...],
    abandoned: tuple[str, ...],
) -> str:
    """
    Build the ``PlanVersion.note`` JSON envelope for an amend version.

    :param base_version: the version number the amendment started from.
    :param failed_step_key: the failed step's child variant key.
    :param superseded_keys: the superseded variant keys.
    :param retained: the retained mutations.
    :param abandoned: the abandoned mutations.
    :return: the JSON string.
    """
    payload = {
        "amend": {
            "base_version": int(base_version),
            "failed_step_key": failed_step_key,
            "superseded_keys": list(superseded_keys),
            "retained": list(retained),
            "abandoned": list(abandoned),
        }
    }
    return json.dumps(payload)


def parse_version_note(note: str) -> dict[str, Any] | None:
    """
    Parse a ``PlanVersion.note`` JSON envelope (``None`` for plain notes).

    :param note: the stored version note.
    :return: the parsed dict, or ``None``.
    """
    if not note or not note.strip().startswith("{"):
        return None
    try:
        data = json.loads(note)
    except ValueError:
        return None
    if isinstance(data, dict) and "amend" in data:
        return data
    return None


def _apply_amendment_rows(
    session: Session,
    plan: MutagenesisPlan,
    base_version: PlanVersion,
    failed_step_id: int,
    restart_variant_id: int | None,
    result: Any,
    reason: str,
    plan_note: str,
    settings_json: str | None,
) -> tuple[PlanVersion, Amendment]:
    """Create the amendment's version, graph rows, Amendment row, and notes (in the open session)."""
    plan_id = plan.id or 0
    max_version = cast(
        "int | None",
        session.exec(select(func.max(PlanVersion.version)).where(PlanVersion.plan_id == plan_id)).one(),
    )
    note = amend_version_note(
        base_version.version,
        result.superseded_keys[0] if result.superseded_keys else "",
        tuple(result.superseded_keys),
        tuple(result.retained),
        tuple(result.abandoned),
    )
    new_version = PlanVersion(
        plan_id=plan_id,
        version=(max_version or 0) + 1,
        parent_version_id=base_version.id,
        reason="amend",
        note=note,
    )
    session.add(new_version)
    session.flush()
    plan.current_version = new_version.version
    plan.modified_at = datetime.now()
    plan.status = "active"
    session.add(plan)
    _write_graph_rows(session, new_version.id or 0, plan, result.graph, replace_targets=False)
    _store_settings(plan, settings_json)
    amendment = Amendment(
        plan_id=plan_id,
        base_version_id=base_version.id or 0,
        new_version_id=new_version.id or 0,
        failed_step_id=failed_step_id,
        restart_variant_id=restart_variant_id,
        retained_mutations=canonical_mutations(list(result.retained)),
        abandoned_mutations=canonical_mutations(list(result.abandoned)),
        reason=reason,
    )
    session.add(amendment)
    restart_label = "WT"
    if restart_variant_id is not None:
        restart_variant = session.get(Variant, restart_variant_id)
        if restart_variant is not None:
            restart_label = restart_variant.label
    auto_body = (
        f"Amended from v{base_version.version}: restart {restart_label}, "
        f"retained {', '.join(result.retained) or '—'}, abandoned {', '.join(result.abandoned) or '—'}"
    )
    if reason:
        auto_body += f": {reason}"
    session.add(Note(subject_type="plan", subject_id=str(plan_id), body=auto_body))
    if plan_note:
        session.add(Note(subject_type="plan", subject_id=str(plan_id), body=plan_note))
    session.flush()
    return new_version, amendment


def apply_amendment(
    engine: Engine,
    *,
    plan_id: int,
    base_version_id: int,
    failed_step_id: int,
    restart_variant_id: int | None,
    result: Any,
    reason: str = "",
    plan_note: str = "",
    settings_json: str | None = None,
    salvage_mutations: list[str] | tuple[str, ...] | None = None,
    salvage_label: str = "",
    salvage_clone_label: str = "",
) -> tuple[PlanVersion, Amendment]:
    """
    Apply an amendment in one transaction.

    When ``salvage_mutations`` are given, the salvage construct is created in
    the same transaction (so a failed amendment leaves no orphan salvage) and
    used as the restart variant.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param base_version_id: the current version id the amendment starts from.
    :param failed_step_id: the failed/partial step id.
    :param restart_variant_id: the chosen restart variant id (or ``None`` for WT).
    :param result: the :class:`~primut.planning.amend.AmendResult`.
    :param reason: free-form amendment reason.
    :param plan_note: optional extra plan note.
    :param settings_json: optional settings JSON to store.
    :return: ``(new_version, amendment)``.
    :raises ValueError: for a draft plan, a non-current base version, a failed
        step from another version, or a changed target set.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        if plan.status == "draft":
            msg = "draft plans cannot be amended; use Re-plan or activate first"
            raise ValueError(msg)
        current = session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
        ).first()
        base_version = session.get(PlanVersion, base_version_id)
        if base_version is None or current is None or base_version.id != current.id:
            msg = "amendment must start from the current version"
            raise ValueError(msg)
        step = session.get(PlanStep, failed_step_id)
        if step is None or step.plan_version_id != base_version.id:
            msg = f"failed step {failed_step_id} does not belong to the base version"
            raise ValueError(msg)
        _validate_unchanged_targets(session, plan_id, result.graph)
        if salvage_mutations:
            parent = session.get(Variant, step.parent_variant_id) if step.parent_variant_id is not None else None
            salvage = _create_salvage_in_session(
                session,
                plan,
                parent,
                _canonical_list(salvage_mutations),
                label=salvage_label,
                sequence_verified=True,
                clone_label=salvage_clone_label,
                step_id=failed_step_id,
            )
            restart_variant_id = salvage.id
        return _apply_amendment_rows(
            session,
            plan,
            base_version,
            failed_step_id,
            restart_variant_id,
            result,
            reason,
            plan_note,
            settings_json,
        )


def create_branch_plan(
    engine: Engine,
    *,
    parent_plan_id: int,
    fork_variant_id: int | None,
    name: str,
    graph: Any,
    settings_json: str = "{}",
    description: str = "",
    plan_note: str = "",
) -> MutagenesisPlan:
    """
    Create a new draft branch plan from a parent plan in one transaction.

    :param engine: the database engine.
    :param parent_plan_id: the parent plan id.
    :param fork_variant_id: the fork variant id (``None`` for the base plasmid).
    :param name: the new plan name.
    :param graph: the planned branch graph.
    :param settings_json: settings JSON to store.
    :param description: plan description.
    :param plan_note: optional plan note.
    :return: the new :class:`MutagenesisPlan`.
    :raises ValueError: if the parent plan is missing or the name is empty.
    """
    if not name.strip():
        msg = "plan name must not be empty"
        raise ValueError(msg)
    with get_session(engine) as session:
        parent = session.get(MutagenesisPlan, parent_plan_id)
        if parent is None:
            msg = f"parent plan {parent_plan_id} not found"
            raise ValueError(msg)
        plan = MutagenesisPlan(
            name=name.strip(),
            base_plasmid_id=parent.base_plasmid_id,
            target_cds_id=parent.target_cds_id,
            base_sequence_hash=parent.base_sequence_hash,
            parent_plan_id=parent_plan_id,
            fork_variant_id=fork_variant_id,
            status="draft",
            description=description,
            current_version=1,
        )
        session.add(plan)
        session.flush()
        version = PlanVersion(
            plan_id=plan.id or 0,
            version=1,
            parent_version_id=None,
            reason="initial",
            note="",
        )
        session.add(version)
        session.flush()
        _write_graph_rows(session, version.id or 0, plan, graph, replace_targets=True)
        _store_settings(plan, settings_json)
        session.add(plan)
        if plan_note:
            session.add(Note(subject_type="plan", subject_id=str(plan.id), body=plan_note))
        session.flush()
        return plan


def list_branch_plans(engine: Engine, plan_id: int) -> list[MutagenesisPlan]:
    """
    List the plans branched from ``plan_id``.

    :param engine: the database engine.
    :param plan_id: the parent plan id.
    :return: the branch plans ordered by creation.
    """
    with get_session(engine) as session:
        return list(
            session.exec(
                select(MutagenesisPlan)
                .where(MutagenesisPlan.parent_plan_id == plan_id)
                .order_by(cast("Column[int | None]", MutagenesisPlan.id).asc())
            ).all()
        )


def current_version_steps(engine: Engine, plan_id: int) -> list[PlanStep]:
    """
    List the steps of a plan's current version.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the current version's :class:`PlanStep` rows (empty if none).
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        version = session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
        ).first()
        if version is None:
            return []
        return list(
            session.exec(
                select(PlanStep)
                .where(PlanStep.plan_version_id == version.id)
                .order_by(
                    cast("Column[int]", PlanStep.round_number),
                    cast("Column[int]", PlanStep.order_in_round),
                    cast("Column[int | None]", PlanStep.id),
                )
            ).all()
        )


def create_planned_draft(
    engine: Engine,
    *,
    name: str,
    plasmid_name: str,
    sequence: str,
    topology: str,
    cds_name: str,
    cds_start: int,
    cds_end: int,
    graph: PlanGraph,
    settings_json: str = "{}",
    description: str = "",
    plan_note: str = "",
) -> MutagenesisPlan:
    """
    Create a plasmid, CDS, draft plan, version 1, and its planned graph in one transaction.

    :param engine: the database engine.
    :param name: the plan name.
    :param plasmid_name: the new plasmid name.
    :param sequence: the base DNA sequence.
    :param topology: ``"circular"`` or ``"linear"``.
    :param cds_name: the target CDS name.
    :param cds_start: CDS start (inclusive).
    :param cds_end: CDS end (exclusive).
    :param graph: the planned graph to persist.
    :param settings_json: optional settings JSON object.
    :param description: plan description.
    :param plan_note: optional plan note body.
    :return: the new :class:`MutagenesisPlan`.
    :raises ValueError: if the name, plasmid name, topology, or coordinates are invalid.
    """
    if not name:
        msg = "plan name must not be empty"
        raise ValueError(msg)
    if not plasmid_name:
        msg = "plasmid name must not be empty"
        raise ValueError(msg)
    if topology not in ("circular", "linear"):
        msg = f"invalid topology {topology!r}; expected 'circular' or 'linear'"
        raise ValueError(msg)
    if cds_start < 0 or cds_end <= cds_start or cds_end > len(sequence):
        msg = f"invalid CDS coordinates {cds_start}..{cds_end} for a plasmid of length {len(sequence)}"
        raise ValueError(msg)
    with get_session(engine) as session:
        plasmid, cds = _get_or_create_plasmid_and_cds(
            session,
            plasmid_name=plasmid_name,
            sequence=sequence,
            topology=topology,
            cds_name=cds_name,
            cds_start=cds_start,
            cds_end=cds_end,
        )
        plan = MutagenesisPlan(
            name=name,
            base_plasmid_id=plasmid.id or 0,
            target_cds_id=cds.id or 0,
            base_sequence_hash=plasmid.sequence_hash,
            status="draft",
            description=description,
            current_version=1,
        )
        session.add(plan)
        session.flush()
        version = PlanVersion(
            plan_id=plan.id or 0,
            version=1,
            parent_version_id=None,
            reason="initial",
            note="",
        )
        session.add(version)
        session.flush()
        _write_graph_rows(session, version.id or 0, plan, graph)
        _store_settings(plan, settings_json)
        session.add(plan)
        if plan_note:
            session.add(Note(subject_type="plan", subject_id=str(plan.id), body=plan_note))
        return plan


def _load_zero_step_graph(
    session: Session, plan: MutagenesisPlan, plan_version: PlanVersion, version_number: int
) -> Any:
    """Build a graph for a version with no steps but at least one target (all targets satisfied)."""
    from primut.core.mutation import variant_key
    from primut.planning.model import GraphNode, PlanGraph, ReuseRecord, VariantRef

    target_rows = sorted(
        session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan.id)).all(),
        key=lambda r: r.target_index,
    )
    variants: list[Variant] = []
    for row in target_rows:
        variant = session.get(Variant, row.variant_id)
        if variant is not None:
            variants.append(variant)
    if not variants:
        return None

    def ref(variant: Variant) -> VariantRef:
        canonical = canonical_mutations(variant.mutations)
        mutations = tuple(canonical.split(",")) if canonical else ()
        return VariantRef(variant_key(list(mutations)), variant.label, mutations, variant.status, variant.origin)

    root = VariantRef("", "WT", (), "achieved", "root")
    root_variant_id: int | None = plan.fork_variant_id
    amendment_row = session.exec(select(Amendment).where(Amendment.new_version_id == plan_version.id)).first()
    if amendment_row is not None:
        root_variant_id = amendment_row.restart_variant_id
    if root_variant_id is not None:
        root_variant = session.get(Variant, root_variant_id)
        if root_variant is not None:
            root = ref(root_variant)
    nodes: dict[str, GraphNode] = {root.key: GraphNode(root.key, "root", root.label, root.mutations, 0, root.status)}
    for variant in variants:
        vref = ref(variant)
        kind = "root" if vref.key == root.key else "target"
        nodes[vref.key] = GraphNode(vref.key, kind, vref.label, vref.mutations, 0, variant.status)
    stored = json.loads(plan.settings_json or "{}")
    from primut.planning.model import PrimerSettings

    plasmid = session.get(Plasmid, plan.base_plasmid_id)
    cds = session.get(CodingSequence, plan.target_cds_id)
    targets = tuple(ref(v) for v in variants)
    # Every target already exists, so each one is a reused construct (with the project(s) that built it).
    existing = [
        v
        for v in variants
        if ref(v).key != root.key and (v.status in ("achieved", "verified") or v.verification != "none")
    ]
    projects = variant_projects(session, [v.id for v in existing if v.id is not None], exclude_plan_id=plan.id)
    reuse = tuple(
        ReuseRecord(
            construct_key=ref(v).key,
            source="databank",
            reused_by=(ref(v).key,),
            reactions_saved=1,
            projects=projects.get(v.id or 0, ()),
        )
        for v in existing
    )
    return PlanGraph(
        root=root,
        nodes=tuple(nodes.values()),
        steps=(),
        rounds=(),
        targets=targets,
        reuse=reuse,
        estimated_reactions=0,
        estimated_rounds=0,
        label_prefix=str(stored.get("label_prefix", "")),
        settings=PrimerSettings.from_dict(stored.get("primer_settings", {})),
        excluded_reuse=tuple(str(x) for x in stored.get("excluded_reuse", [])),
        base_plasmid_name=plasmid.name if plasmid is not None else "",
        target_cds_name=cds.name if cds is not None else "",
    )


def load_plan_graph(engine: Engine, plan_id: int, version: int | None = None) -> PlanGraph | None:
    """
    Load a plan's graph rebuilt from its relational rows (single source of truth).

    Returns ``None`` when the version has no steps (legacy/unplanned plans).
    Derives rounds, nodes, targets, reuse records, and warnings from the
    ``PlanStep`` / ``PlanTarget`` / ``Variant`` / ``PlanVersion`` rows.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param version: version number (defaults to the plan's current version).
    :return: the :class:`PlanGraph`, or ``None``.
    :raises ValueError: if the plan does not exist.
    """
    from primut.core.mutation import merge_close_mutations, natural_sort_key, parse_mutation, variant_key
    from primut.planning.model import (
        GraphNode,
        GraphRound,
        GraphStep,
        PlanGraph,
        PlanWarning,
        PrimerSettings,
        ReuseRecord,
        VariantRef,
    )
    from primut.planning.primer_design import step_primers_from_json

    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        version_number = plan.current_version if version is None else version
        plan_version = session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == version_number)
        ).first()
        if plan_version is None:
            return None
        steps = sorted(
            session.exec(select(PlanStep).where(PlanStep.plan_version_id == plan_version.id)).all(),
            key=lambda s: (s.round_number, s.order_in_round),
        )
        if not steps:
            return _load_zero_step_graph(session, plan, plan_version, version_number)
        stored = json.loads(plan.settings_json or "{}")
        settings = PrimerSettings.from_dict(stored.get("primer_settings", {}))
        label_prefix = str(stored.get("label_prefix", ""))
        excluded_reuse = tuple(str(x) for x in stored.get("excluded_reuse", []))

        def ref(variant: Variant) -> VariantRef:
            canonical = canonical_mutations(variant.mutations)
            mutations = tuple(canonical.split(",")) if canonical else ()
            return VariantRef(variant_key(list(mutations)), variant.label, mutations, variant.status, variant.origin)

        root = VariantRef("", "WT", (), "achieved", "root")
        root_variant_id: int | None = plan.fork_variant_id
        root_source = "branch" if root_variant_id is not None else "root"
        amendment_row = session.exec(select(Amendment).where(Amendment.new_version_id == plan_version.id)).first()
        if amendment_row is not None:
            root_variant_id = amendment_row.restart_variant_id
            root_source = "restart"
        if root_variant_id is not None:
            root_variant = session.get(Variant, root_variant_id)
            if root_variant is not None:
                base_ref = ref(root_variant)
                root = VariantRef(base_ref.key, base_ref.label, base_ref.mutations, base_ref.status, root_source)

        variant_cache: dict[int, Variant] = {}
        parent_ids: set[int] = set()
        for step in steps:
            parent_ids.add(step.parent_variant_id) if step.parent_variant_id is not None else None
            for vid in (step.parent_variant_id, step.child_variant_id):
                if vid is not None and vid not in variant_cache:
                    variant = session.get(Variant, vid)
                    if variant is not None:
                        variant_cache[vid] = variant
        target_rows = sorted(
            session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all(),
            key=lambda r: r.target_index,
        )
        target_ids = {row.variant_id for row in target_rows}
        for vid in target_ids:
            if vid not in variant_cache:
                variant = session.get(Variant, vid)
                if variant is not None:
                    variant_cache[vid] = variant
        produced_ids = {s.child_variant_id for s in steps}

        def is_available_construct(variant: Variant) -> bool:
            return variant.status in ("achieved", "verified") or variant.verification != "none"

        node_round: dict[int, int] = {}
        node_status: dict[int, str] = {}
        for step in steps:
            node_round[step.child_variant_id] = step.round_number
        for step in steps:
            child_variant = variant_cache.get(step.child_variant_id)
            if (
                child_variant is not None
                and child_variant.status == "planned"
                and step.status
                in (
                    "failed",
                    "partial",
                    "skipped",
                )
            ):
                node_status[step.child_variant_id] = step.status
        nodes_map: dict[str, GraphNode] = {
            root.key: GraphNode(root.key, "root", root.label, root.mutations, 0, root.status)
        }
        for vid, variant in variant_cache.items():
            node_ref = ref(variant)
            if root_variant_id is not None and vid == root_variant_id:
                kind = "target" if vid in target_ids else "root"
                nodes_map[node_ref.key] = GraphNode(
                    node_ref.key, kind, node_ref.label, node_ref.mutations, 0, variant.status
                )
                continue
            if vid in target_ids:
                kind = "target"
            elif vid in parent_ids and vid not in produced_ids:
                kind = "reuse" if is_available_construct(variant) else "intermediate"
            elif vid not in produced_ids and is_available_construct(variant):
                kind = "reuse"
            else:
                kind = "intermediate"
            nodes_map[node_ref.key] = GraphNode(
                node_ref.key,
                kind,
                node_ref.label,
                node_ref.mutations,
                node_round.get(vid, 0),
                node_status.get(vid, variant.status),
            )
        graph_steps: list[GraphStep] = []
        for step in steps:
            child = variant_cache.get(step.child_variant_id)
            parent = variant_cache.get(step.parent_variant_id) if step.parent_variant_id is not None else None
            child_key = ref(child).key if child is not None else str(step.child_variant_id)
            parent_key = ref(parent).key if parent is not None else None
            primers, needs_manual, step_warnings = step_primers_from_json(step.primer_set_json)
            graph_steps.append(
                GraphStep(
                    round_number=step.round_number,
                    order_in_round=step.order_in_round,
                    parent_key=parent_key,
                    child_key=child_key,
                    mutations_added=tuple(step.mutations_added.split(",")) if step.mutations_added else (),
                    primers=primers,
                    mode=step.mode,
                    status=step.status,
                    needs_manual_design=needs_manual,
                    notes=step.notes,
                    warnings=step_warnings,
                )
            )
        rounds = tuple(
            GraphRound(rn, tuple(s.child_key for s in graph_steps if s.round_number == rn))
            for rn in sorted({s.round_number for s in graph_steps})
        )
        targets = tuple(ref(variant_cache[row.variant_id]) for row in target_rows if row.variant_id in variant_cache)
        reuse_used: dict[str, set[str]] = {}
        for gstep, row in zip(graph_steps, steps, strict=True):
            parent_variant = variant_cache.get(row.parent_variant_id) if row.parent_variant_id is not None else None
            if parent_variant is not None and is_available_construct(parent_variant):
                parent_key = ref(parent_variant).key
                if parent_key != root.key:
                    reuse_used.setdefault(parent_key, set()).add(gstep.child_key)
        for vid in target_ids:
            variant = variant_cache.get(vid)
            if variant is not None and vid not in produced_ids and is_available_construct(variant):
                key = ref(variant).key
                if key in {t.key for t in targets}:
                    reuse_used.setdefault(key, set()).add(key)
        key_to_variant_id = {ref(variant).key: vid for vid, variant in variant_cache.items()}
        projects_by_variant = variant_projects(
            session, [key_to_variant_id[key] for key in reuse_used if key in key_to_variant_id], exclude_plan_id=plan_id
        )
        reuse = tuple(
            ReuseRecord(
                construct_key=key,
                source="databank",
                reused_by=tuple(sorted(used, key=natural_sort_key)),
                reactions_saved=len(used),
                projects=projects_by_variant.get(key_to_variant_id.get(key, 0), ()),
            )
            for key, used in sorted(reuse_used.items(), key=lambda item: natural_sort_key(item[0]))
        )
        parsed_note = parse_version_note(plan_version.note or "")
        target_keys = {t.key for t in targets}
        if parsed_note is not None:
            for key in parsed_note.get("amend", {}).get("superseded_keys", []):
                key = str(key)
                if key in nodes_map:
                    continue
                mutations = tuple(key.split(",")) if key else ()
                nodes_map[key] = GraphNode(
                    node_id=key,
                    kind="target" if key in target_keys else "intermediate",
                    label=key,
                    mutations=mutations,
                    round_number=0,
                    status="superseded",
                )
        warnings: list[PlanWarning] = []
        for gstep in graph_steps:
            if len(gstep.mutations_added) > 1:
                parsed = [parse_mutation(m) for m in gstep.mutations_added]
                if any(len(group) > 1 for group in merge_close_mutations(parsed, settings.merge_distance_nt)):
                    warnings.append(
                        PlanWarning(
                            code="close_mutations_merged",
                            message=f"close mutations in {gstep.child_key} were merged into primer group(s)",
                            subject=gstep.child_key,
                        )
                    )
        plasmid = session.get(Plasmid, plan.base_plasmid_id)
        cds = session.get(CodingSequence, plan.target_cds_id)
        return PlanGraph(
            root=root,
            nodes=tuple(nodes_map.values()),
            steps=tuple(graph_steps),
            rounds=rounds,
            targets=targets,
            reuse=reuse,
            warnings=tuple(warnings),
            estimated_reactions=len(graph_steps),
            estimated_rounds=max((s.round_number for s in graph_steps), default=0),
            label_prefix=label_prefix,
            settings=settings,
            excluded_reuse=excluded_reuse,
            base_plasmid_name=plasmid.name if plasmid is not None else "",
            target_cds_name=cds.name if cds is not None else "",
        )


def variant_projects(
    session: Session, variant_ids: list[int], *, exclude_plan_id: int | None = None
) -> dict[int, tuple[str, ...]]:
    """
    Return, per variant, the names of the plans that build it in their current version.

    :param session: an open session.
    :param variant_ids: the variants to look up.
    :param exclude_plan_id: a plan to leave out (the plan being planned or shown).
    :return: ``{variant_id: (plan name, ...)}``; variants no plan builds are absent.
    """
    if not variant_ids:
        return {}
    statement = (
        select(col(PlanStep.child_variant_id), col(MutagenesisPlan.name), col(MutagenesisPlan.id))
        .join(PlanVersion, col(PlanStep.plan_version_id) == col(PlanVersion.id))
        .join(MutagenesisPlan, col(PlanVersion.plan_id) == col(MutagenesisPlan.id))
        .where(
            col(PlanStep.child_variant_id).in_(variant_ids),
            col(PlanVersion.version) == col(MutagenesisPlan.current_version),
        )
        .order_by(col(MutagenesisPlan.id))
    )
    found: dict[int, list[str]] = {}
    for variant_id, plan_name, plan_id in session.exec(statement).all():
        if plan_id == exclude_plan_id:
            continue
        names = found.setdefault(variant_id, [])
        if plan_name not in names:
            names.append(plan_name)
    return {vid: tuple(names) for vid, names in found.items()}


def list_available_constructs_for_sequence(
    engine: Engine,
    *,
    sequence_digest: str,
    cds_start: int,
    cds_end: int,
    exclude_plan_id: int | None = None,
) -> list[AvailableConstruct]:
    """
    List achieved variants of other projects that may be reused on the same plasmid and CDS.

    A variant qualifies when its plasmid has the same sequence hash, its CDS has the same coordinates,
    and it is achieved or verified. The projects that built it are attached to each construct.

    :param engine: the database engine.
    :param sequence_digest: the base plasmid's sequence hash.
    :param cds_start: target CDS start coordinate.
    :param cds_end: target CDS end coordinate (exclusive).
    :param exclude_plan_id: a plan whose own variants are not "other projects".
    :return: the :class:`AvailableConstruct` list.
    """
    from primut.core.mutation import mutation_position, variant_key
    from primut.planning.model import AvailableConstruct, VariantRef

    with get_session(engine) as session:
        statement = (
            select(Variant)
            .join(Plasmid, col(Variant.plasmid_id) == col(Plasmid.id))
            .where(
                col(Plasmid.sequence_hash) == sequence_digest,
                col(Variant.status).in_(("achieved", "salvage")) | (col(Variant.verification) != "none"),
            )
        )
        rows = [
            row
            for row in session.exec(statement).all()
            if row.cds_id is None or _cds_matches(session, row.cds_id, cds_start, cds_end)
        ]
        projects = variant_projects(
            session, [row.id for row in rows if row.id is not None], exclude_plan_id=exclude_plan_id
        )
        result: list[AvailableConstruct] = []
        for row in rows:
            canonical = canonical_mutations(row.mutations)
            mutations = tuple(sorted(canonical.split(","), key=mutation_position)) if canonical else ()
            ref = VariantRef(
                key=variant_key(list(mutations)),
                label=row.label,
                mutations=mutations,
                status="verified" if row.status == "verified" or row.verification != "none" else "achieved",
                source="databank",
            )
            result.append(AvailableConstruct(variant=ref, origin="databank", projects=projects.get(row.id or 0, ())))
        return result


def _cds_matches(session: Session, cds_id: int, start: int, end: int) -> bool:
    """Return whether CDS row ``cds_id`` has the given coordinates."""
    cds = session.get(CodingSequence, cds_id)
    return cds is not None and cds.start == start and cds.end == end


def list_available_constructs(
    engine: Engine, *, base_plasmid_id: int, cds_id: int, exclude_plan_id: int | None = None
) -> list[AvailableConstruct]:
    """
    List achieved databank variants that may be reused for a plasmid/CDS.

    A variant is available when it is ``achieved`` (or has a verification) and belongs to a plasmid with
    the same sequence and a CDS with the same coordinates. Variants that only another project built carry
    that project's name in :attr:`AvailableConstruct.projects`.

    :param engine: the database engine.
    :param base_plasmid_id: the base plasmid id.
    :param cds_id: the target CDS id.
    :param exclude_plan_id: a plan whose own variants are not "other projects".
    :return: the :class:`AvailableConstruct` list.
    """
    with get_session(engine) as session:
        plasmid = session.get(Plasmid, base_plasmid_id)
        cds = session.get(CodingSequence, cds_id)
        if plasmid is None or cds is None:
            return []
        digest, start, end = plasmid.sequence_hash, cds.start, cds.end
    return list_available_constructs_for_sequence(
        engine, sequence_digest=digest, cds_start=start, cds_end=end, exclude_plan_id=exclude_plan_id
    )


def _canonical_list(mutations: str | list[str] | tuple[str, ...] | None) -> list[str]:
    """Split a mutation string/list into a clean mutation list."""
    if not mutations:
        return []
    if isinstance(mutations, str):
        parts = mutations.replace(",", " ").split()
    else:
        parts = [str(m).replace(",", " ") for m in mutations]
        parts = [piece for part in parts for piece in part.split()]
    return list(dict.fromkeys(p.strip() for p in parts if p and p.strip()))


def _derive_salvage_dna(
    session: Session,
    plan: MutagenesisPlan,
    parent_variant: Variant | None,
    mutations: list[str],
) -> str:
    """Return the DNA sequence for a salvage construct (parent dna or base plasmid + mutations)."""
    from primut.core.mutation import parse_mutation

    if parent_variant is not None and parent_variant.dna:
        base = parent_variant.dna
        parent_mutations = _canonical_list(parent_variant.mutations)
    else:
        plasmid = session.get(Plasmid, plan.base_plasmid_id)
        if plasmid is None:
            msg = f"plasmid {plan.base_plasmid_id} not found"
            raise ValueError(msg)
        base = plasmid.sequence
        parent_mutations = _canonical_list(parent_variant.mutations) if parent_variant is not None else []
    applied = sorted(set(parent_mutations) | set(mutations), key=lambda m: parse_mutation(m)[1])
    return _apply_in_cds(base, applied, session.get(CodingSequence, plan.target_cds_id))


def _create_salvage_in_session(
    session: Session,
    plan: MutagenesisPlan,
    parent_variant: Variant | None,
    mutations: list[str],
    *,
    label: str = "",
    dna: str | None = None,
    sequence_verified: bool = True,
    clone_label: str = "",
    step_id: int | None = None,
) -> Variant:
    """Create a salvage Variant row (and origin note) in the open session."""
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import VariantRef

    cleaned = _canonical_list(mutations)
    if not cleaned:
        msg = "salvage mutations must not be empty"
        raise ValueError(msg)
    canonical = canonical_mutations(cleaned)
    parent_label = parent_variant.label if parent_variant is not None else "WT"
    base_label = label.strip() or f"{parent_label}-salvage"
    unique_label = _unique_label(session, base_label)
    derived_dna = dna if dna is not None else _derive_salvage_dna(session, plan, parent_variant, cleaned)
    variant = Variant(
        label=unique_label,
        mutations=canonical,
        dna=derived_dna,
        sequence_hash=sequence_hash(derived_dna),
        status="salvage",
        verification="sequenced" if sequence_verified else "none",
        origin="salvage",
        plasmid_id=plan.base_plasmid_id,
        cds_id=plan.target_cds_id,
    )
    session.add(variant)
    session.flush()
    body = f"Salvage from step {step_id}: observed {canonical}" if step_id is not None else f"Salvage: {canonical}"
    if clone_label:
        body += f"; clone {clone_label}"
    session.add(Note(subject_type="variant", subject_id=str(variant.id), body=body))
    session.flush()
    _ = VariantRef  # imported for type parity with other helpers
    return variant


def _existing_construct(session: Session, plan: MutagenesisPlan, mutations: list[str]) -> Variant | None:
    """Return a real (achieved/verified/salvage) construct with exactly ``mutations`` on the plan's plasmid."""
    canonical = canonical_mutations(mutations)
    for row in session.exec(
        select(Variant).where(Variant.plasmid_id == plan.base_plasmid_id, Variant.mutations == canonical)
    ).all():
        if row.status in ("achieved", "verified", "salvage"):
            return row
    return None


def create_salvage(
    engine: Engine,
    *,
    plan_id: int,
    parent_variant_id: int | None,
    mutations: list[str] | str | tuple[str, ...],
    label: str = "",
    dna: str | None = None,
    sequence_verified: bool = True,
    clone_label: str = "",
    step_id: int | None = None,
) -> Variant:
    """
    Create a salvage construct variant for a plan.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param parent_variant_id: the parent variant id (or ``None`` for the base plasmid).
    :param mutations: the confirmed mutation set.
    :param label: optional label (default ``<parent>-salvage`` uniquified).
    :param dna: optional explicit DNA sequence (derived when omitted).
    :param sequence_verified: whether the clone was sequenced.
    :param clone_label: optional physical clone label.
    :param step_id: optional origin step id for the note.
    :return: the new salvage :class:`Variant`.
    :raises ValueError: if the plan is missing or mutations are empty.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        parent = session.get(Variant, parent_variant_id) if parent_variant_id is not None else None
        return _create_salvage_in_session(
            session,
            plan,
            parent,
            _canonical_list(mutations),
            label=label,
            dna=dna,
            sequence_verified=sequence_verified,
            clone_label=clone_label,
            step_id=step_id,
        )


def record_outcome_and_apply(
    engine: Engine,
    step_id: int,
    *,
    outcome: str,
    observed_mutations: str = "",
    unexpected_mutations: str = "",
    sequence_verified: bool = False,
    clone_label: str = "",
    recorded_by: str = "",
    note: str = "",
    create_salvage: bool | None = None,
    salvage_label: str = "",
) -> tuple[StepOutcome, Any, Variant | None]:
    """
    Record a step outcome and apply its effects in one transaction.

    Updates the step status, the child variant's status/verification, optionally
    creates a salvage construct, records an optional step note, and re-evaluates
    plan completion.

    :param engine: the database engine.
    :param step_id: the step id.
    :param outcome: ``achieved``, ``partial``, ``failed`` or ``skipped``.
    :param observed_mutations: observed (present) mutation string.
    :param unexpected_mutations: unexpected mutation string.
    :param sequence_verified: whether the clone was sequenced.
    :param clone_label: optional physical clone label.
    :param recorded_by: author of the note.
    :param note: optional step note body.
    :param create_salvage: store the clone without the failed mutations in the databank. ``None`` (default)
        does so automatically for a partial outcome; ``False`` opts out.
    :param salvage_label: optional salvage label.
    :return: ``(outcome_row, outcome_result, salvage_variant_or_None)``.
    :raises ValueError: for an old-version step, an archived plan, a non-writable
        step, or an invalid outcome/observation.
    """
    from primut.planning.outcomes import OutcomeInput, evaluate_outcome

    with get_session(engine) as session:
        step, plan = _writable_step(session, step_id)
        result = evaluate_outcome(
            OutcomeInput(
                outcome=outcome,
                intended=tuple(_canonical_list(step.mutations_added)),
                observed=tuple(_canonical_list(observed_mutations)),
                unexpected=tuple(_canonical_list(unexpected_mutations)),
                sequence_verified=sequence_verified,
            )
        )
        row = StepOutcome(
            step_id=step_id,
            outcome=outcome,
            observed_mutations=canonical_mutations(_canonical_list(observed_mutations)),
            unexpected_mutations=canonical_mutations(list(result.unexpected)),
            sequence_verified=sequence_verified,
            clone_label=clone_label,
            recorded_by=recorded_by,
        )
        session.add(row)
        step.status = result.step_status
        step.modified_at = datetime.now()
        session.add(step)
        child = session.get(Variant, step.child_variant_id)
        salvage_variant: Variant | None = None
        wants_salvage = bool(result.salvage_mutations) if create_salvage is None else create_salvage
        if wants_salvage:
            if not result.salvage_mutations:
                msg = "a salvage construct needs a partial outcome with observed mutations"
                raise ValueError(msg)
            parent = session.get(Variant, step.parent_variant_id) if step.parent_variant_id is not None else None
            # The construct carries the parent's mutations plus what actually worked in this step.
            parent_mutations = _canonical_list(parent.mutations) if parent is not None else []
            salvage_set = _canonical_list([*parent_mutations, *result.salvage_mutations])
            salvage_variant = _existing_construct(session, plan, salvage_set)
            if salvage_variant is None:
                salvage_variant = _create_salvage_in_session(
                    session,
                    plan,
                    parent,
                    salvage_set,
                    label=salvage_label,
                    sequence_verified=sequence_verified,
                    clone_label=clone_label,
                    step_id=step_id,
                )
        if child is not None:
            child.status = result.child_status
            child.verification = result.child_verification
            child.modified_at = datetime.now()
            session.add(child)
        if note:
            session.add(Note(subject_type="step", subject_id=str(step_id), body=note, author=recorded_by))
        session.flush()
        _reevaluate_completion(session, plan)
        session.flush()
        return row, result, salvage_variant


def _writable_step(session: Session, step_id: int) -> tuple[PlanStep, MutagenesisPlan]:
    """Return a step of the plan's current version that may still record an outcome."""
    step = session.get(PlanStep, step_id)
    if step is None:
        msg = f"step {step_id} not found"
        raise ValueError(msg)
    version = session.get(PlanVersion, step.plan_version_id)
    if version is None:
        msg = f"plan version {step.plan_version_id} not found"
        raise ValueError(msg)
    plan = session.get(MutagenesisPlan, version.plan_id)
    if plan is None:
        msg = f"plan {version.plan_id} not found"
        raise ValueError(msg)
    current = session.exec(
        select(PlanVersion).where(PlanVersion.plan_id == plan.id, PlanVersion.version == plan.current_version)
    ).first()
    if current is None or current.id != version.id:
        msg = "step belongs to an older plan version; record the outcome on the current version"
        raise ValueError(msg)
    if plan.status == "archived":
        msg = "archived plans cannot record outcomes"
        raise ValueError(msg)
    if step.status in _READ_ONLY_STEP_STATUSES:
        msg = f"step {step_id} is {step.status} and no longer writable"
        raise ValueError(msg)
    return step, plan


def _reevaluate_completion(session: Session, plan: MutagenesisPlan) -> None:
    """Mark the plan completed when every target exists as a clone, and active again otherwise."""
    target_rows = session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan.id)).all()
    if not target_rows:
        return
    all_done = True
    for target in target_rows:
        variant = session.get(Variant, target.variant_id)
        if variant is None or not (variant.status in ("achieved", "verified") or variant.verification != "none"):
            all_done = False
            break
    if all_done and plan.status != "completed":
        plan.status = "completed"
        plan.modified_at = datetime.now()
        session.add(plan)
    elif not all_done and plan.status == "completed":
        plan.status = "active"
        plan.modified_at = datetime.now()
        session.add(plan)
    session.flush()


def _promote_planned_match(
    session: Session, version_id: int, mutations: list[str], *, verified: bool, recorded_by: str = ""
) -> Variant | None:
    """
    Mark a still-planned variant of the plan as achieved when a traced clone has exactly ``mutations``.

    The clone physically exists (it was derived from a signed variant), so the plan's own target with the
    same mutations does not have to be built again.
    """
    canonical = canonical_mutations(mutations)
    for planned in session.exec(
        select(PlanStep).where(PlanStep.plan_version_id == version_id, PlanStep.status == "planned")
    ).all():
        child = session.get(Variant, planned.child_variant_id)
        if child is None or child.status != "planned" or child.mutations != canonical or planned.id is None:
            continue
        child.status = "verified" if verified else "achieved"
        child.verification = "sequenced" if verified else "none"
        child.modified_at = datetime.now()
        planned.status = "achieved"
        planned.modified_at = datetime.now()
        session.add(child)
        session.add(planned)
        session.add(
            StepOutcome(
                step_id=planned.id,
                outcome="achieved",
                observed_mutations=canonical_mutations(_canonical_list(planned.mutations_added)),
                recorded_by=recorded_by,
            )
        )
        session.flush()
        return child
    return None


@dataclass(frozen=True)
class VariantOutcomeResult:
    """What recording the result of a signed variant changed."""

    steps: tuple[tuple[int, str], ...]
    """``(step id, new status)`` for every step on the path, in build order."""
    actual: tuple[str, ...]
    """The mutations of the clone that really exists."""
    clone: Variant | None
    """The databank construct for the signed variant (achieved, or salvage without the failed mutations)."""
    warnings: tuple[str, ...] = ()


def record_variant_outcome(
    engine: Engine,
    step_id: int,
    *,
    outcome: str,
    failed_mutations: Sequence[str] = (),
    sequence_verified: bool = True,
    clone_label: str = "",
    recorded_by: str = "",
    note: str = "",
) -> VariantOutcomeResult:
    """
    Record the result of a variant that was sequenced, and trace it back through the plan graph.

    Only the final variant is sequenced. ``failed_mutations`` (any mutation of that variant) are
    assigned to the steps that introduced them and carried down the stored graph, so the
    intermediate clones are derived as well: every mutation that did not fail counts as achieved,
    each clone with a failed mutation goes into the databank without it.

    :param engine: the database engine.
    :param step_id: the step whose child variant was sequenced.
    :param outcome: ``achieved``, ``failed`` or ``skipped``.
    :param failed_mutations: the mutations that failed (required for ``failed``).
    :param sequence_verified: whether the signed variant was sequenced.
    :param clone_label: optional physical clone label.
    :param recorded_by: author of the note.
    :param note: optional step note.
    :return: the :class:`VariantOutcomeResult`.
    :raises ValueError: for an invalid outcome, an unknown failed mutation or a non-writable step.
    """
    from primut.planning.outcomes import PathStep, trace_failed_mutations

    if outcome not in ("achieved", "failed", "skipped"):
        msg = f"invalid outcome {outcome!r}; expected achieved, failed or skipped"
        raise ValueError(msg)
    failed = _canonical_list(list(failed_mutations)) if outcome == "failed" else []
    if outcome == "failed" and not failed:
        msg = "select at least one failed mutation"
        raise ValueError(msg)
    with get_session(engine) as session:
        step, plan = _writable_step(session, step_id)
        signed_child = session.get(Variant, step.child_variant_id)
        if outcome == "skipped":
            session.add(StepOutcome(step_id=step_id, outcome="skipped", recorded_by=recorded_by))
            step.status = "skipped"
            step.modified_at = datetime.now()
            session.add(step)
            if signed_child is not None:
                signed_child.status = "planned"
                signed_child.verification = "none"
                session.add(signed_child)
            if note:
                session.add(Note(subject_type="step", subject_id=str(step_id), body=note, author=recorded_by))
            session.flush()
            _reevaluate_completion(session, plan)
            return VariantOutcomeResult(((step_id, "skipped"),), (), None)

        steps = list(session.exec(select(PlanStep).where(PlanStep.plan_version_id == step.plan_version_id)).all())
        by_child = {s.child_variant_id: s for s in steps}
        chain = [step]
        while chain[-1].parent_variant_id is not None:
            above = by_child.get(chain[-1].parent_variant_id)
            if above is None or above.status in _READ_ONLY_STEP_STATUSES or above in chain:
                break
            chain.append(above)
        chain.reverse()
        root_parent = session.get(Variant, chain[0].parent_variant_id) if chain[0].parent_variant_id else None
        path = []
        children: list[Variant] = []
        for member in chain:
            child = session.get(Variant, member.child_variant_id)
            if child is None or member.id is None:
                msg = f"step {member.id} has no child variant"
                raise ValueError(msg)
            children.append(child)
            path.append(
                PathStep(
                    member.id, tuple(_canonical_list(member.mutations_added)), tuple(_canonical_list(child.mutations))
                )
            )
        traced = trace_failed_mutations(
            path, failed, _canonical_list(root_parent.mutations) if root_parent is not None else []
        )

        warnings: list[str] = []
        clone: Variant | None = None
        for member, child, result in zip(chain, children, traced, strict=True):
            signed = member.id == step_id
            verified = sequence_verified and signed
            if not signed and member.status in ("achieved", "partial", "failed") and member.status != result.status:
                warnings.append(f"step to {child.label} was recorded as {member.status}, now {result.status}")
            member.status = result.status
            member.modified_at = datetime.now()
            session.add(member)
            if result.status == "achieved":
                child.status = "verified" if verified else "achieved"
                child.verification = "sequenced" if verified else "none"
                real: Variant | None = child
            else:
                child.status = "planned"
                child.verification = "none"
                real = None
                if result.actual and result.gained:
                    real = _existing_construct(session, plan, list(result.actual))
                    if real is None:
                        real = _promote_planned_match(
                            session,
                            member.plan_version_id,
                            list(result.actual),
                            verified=verified,
                            recorded_by=recorded_by,
                        )
                    if real is None:
                        real = _create_salvage_in_session(
                            session,
                            plan,
                            None,
                            list(result.actual),
                            label=",".join(result.actual),
                            sequence_verified=verified,
                            clone_label=clone_label if signed else "",
                            step_id=member.id,
                        )
                elif result.actual:
                    real = _existing_construct(session, plan, list(result.actual))
            if verified and real is not None and real.verification == "none":
                # The sequenced clone is this construct: it is no longer merely derived.
                real.verification = "sequenced"
                if real.status == "achieved":
                    real.status = "verified"
                session.add(real)
            child.modified_at = datetime.now()
            session.add(child)
            session.add(
                StepOutcome(
                    step_id=member.id or 0,
                    outcome=result.status,
                    # The sequenced variant records the clone as found; derived steps record what they added.
                    observed_mutations=canonical_mutations(list(result.actual if signed else result.observed)),
                    sequence_verified=verified,
                    clone_label=clone_label if signed else "",
                    recorded_by=recorded_by,
                )
            )
            if signed:
                clone = real
        if note:
            session.add(Note(subject_type="step", subject_id=str(step_id), body=note, author=recorded_by))
        session.flush()
        _reevaluate_completion(session, plan)
        return VariantOutcomeResult(
            tuple((m.id or 0, r.status) for m, r in zip(chain, traced, strict=True)),
            traced[-1].actual,
            clone,
            tuple(warnings),
        )


def recorded_failed_mutations(engine: Engine, step_id: int) -> list[str]:
    """
    Return the failed mutations recorded when the variant of ``step_id`` was signed as failed.

    Reconstructed from the latest outcome of the step: the mutations of the variant that are
    missing from the clone that was found (limited to those introduced along its path).

    :param engine: the database engine.
    :param step_id: the signed step.
    :return: the failed mutations (empty when nothing failed or nothing was recorded).
    """
    with get_session(engine) as session:
        step = session.get(PlanStep, step_id)
        if step is None:
            return []
        latest = session.exec(
            select(StepOutcome).where(StepOutcome.step_id == step_id).order_by(col(StepOutcome.id).desc())
        ).first()
        if latest is None or latest.outcome not in ("partial", "failed"):
            return []
        steps = list(session.exec(select(PlanStep).where(PlanStep.plan_version_id == step.plan_version_id)).all())
        by_child = {s.child_variant_id: s for s in steps}
        introduced: set[str] = set(_canonical_list(step.mutations_added))
        cursor = step
        while cursor.parent_variant_id is not None and cursor.parent_variant_id in by_child:
            cursor = by_child[cursor.parent_variant_id]
            introduced |= set(_canonical_list(cursor.mutations_added))
        child = session.get(Variant, step.child_variant_id)
        planned = set(_canonical_list(child.mutations)) if child is not None else set()
        found = set(_canonical_list(latest.observed_mutations))
        from primut.core.mutation import natural_sort_key

        return sorted((planned - found) & introduced, key=natural_sort_key)


def list_step_outcomes(engine: Engine, plan_version_id: int) -> dict[int, StepOutcome]:
    """
    Return the latest outcome per step for a plan version.

    :param engine: the database engine.
    :param plan_version_id: the plan version id.
    :return: mapping of step id -> latest :class:`StepOutcome`.
    """
    with get_session(engine) as session:
        step_ids = list(session.exec(select(PlanStep.id).where(PlanStep.plan_version_id == plan_version_id)).all())
        latest: dict[int, StepOutcome] = {}
        for step_id in step_ids:
            if step_id is None:
                continue
            row = session.exec(
                select(StepOutcome)
                .where(StepOutcome.step_id == step_id)
                .order_by(cast("Column[int | None]", StepOutcome.id).desc())
            ).first()
            if row is not None:
                latest[int(step_id)] = row
        return latest


def restart_candidates(engine: Engine, plan_id: int, failed_step_id: int) -> list[RestartCandidate]:
    """
    List restart-point candidates for amending a failed step.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param failed_step_id: the failed/partial step id.
    :return: the candidate list (unranked; see ``planning.amend.rank_restart_candidates``).
    """
    from primut.core.mutation import natural_sort_key, variant_key
    from primut.planning.amend import RestartCandidate
    from primut.planning.model import VariantRef

    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        step = session.get(PlanStep, failed_step_id)
        version = session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
        ).first()
        if version is None:
            return []
        steps = list(session.exec(select(PlanStep).where(PlanStep.plan_version_id == version.id)).all())
        referenced_ids: set[int] = set()
        for s in steps:
            referenced_ids.add(s.child_variant_id)
            if s.parent_variant_id is not None:
                referenced_ids.add(s.parent_variant_id)
        failed_ancestors = _ancestor_ids(step.parent_variant_id, steps) if step is not None else set()
        candidates: list[RestartCandidate] = []

        def add_variant(variant: Variant, *, external: bool = False) -> None:
            mutations = tuple(_canonical_list(variant.mutations))
            if not mutations:
                return
            candidates.append(
                RestartCandidate(
                    key=variant_key(list(mutations)),
                    label=variant.label,
                    mutations=mutations,
                    status=variant.status,
                    verification=variant.verification,
                    origin=variant.origin,
                    is_ancestor=variant.id in failed_ancestors,
                    is_parent=step is not None and variant.id == step.parent_variant_id,
                    external=external,
                    variant_id=variant.id,
                )
            )

        # Base plasmid (WT) last-ish (ranking handles order).
        candidates.append(
            RestartCandidate(
                key="", label="WT (base plasmid)", mutations=(), status="achieved", verification="none", origin="root"
            )
        )
        # Plan-referenced variants + plan salvage.
        plan_variants: list[Variant] = []
        for vid in sorted(referenced_ids, key=lambda v: v or 0):
            variant = session.get(Variant, vid)
            if variant is not None and variant.mutations:
                plan_variants.append(variant)
        seen_ids: set[int] = set()
        for variant in plan_variants:
            if variant.id in seen_ids:
                continue
            if step is not None and variant.id == step.child_variant_id:
                # The failed step's child is not a restart candidate unless achieved/verified.
                if not (variant.status in ("achieved", "verified") or variant.verification != "none"):
                    continue
            seen_ids.add(int(variant.id or 0))
            add_variant(variant)
        salvage_rows = list(
            session.exec(
                select(Variant).where(
                    Variant.status == "salvage",
                    Variant.plasmid_id == plan.base_plasmid_id,
                    Variant.cds_id == plan.target_cds_id,
                )
            ).all()
        )
        for variant in salvage_rows:
            if variant.id in seen_ids:
                continue
            seen_ids.add(int(variant.id or 0))
            add_variant(variant)
        # Databank/external achieved/verified constructs of the same plasmid/CDS.
        external_rows = list(
            session.exec(
                select(Variant).where(
                    (Variant.status == "achieved") | (Variant.verification != "none"),
                    Variant.plasmid_id == plan.base_plasmid_id,
                    Variant.cds_id == plan.target_cds_id,
                )
            ).all()
        )
        for variant in external_rows:
            if variant.id in seen_ids:
                continue
            seen_ids.add(int(variant.id or 0))
            add_variant(variant, external=True)
        # Synthetic observed partial-clone candidate.
        if step is not None:
            latest = session.exec(
                select(StepOutcome)
                .where(StepOutcome.step_id == failed_step_id)
                .order_by(cast("Column[int | None]", StepOutcome.id).desc())
            ).first()
            if latest is not None and latest.outcome == "partial" and latest.sequence_verified:
                observed = tuple(
                    sorted(
                        set(_canonical_list(latest.observed_mutations))
                        | set(_canonical_list(latest.unexpected_mutations)),
                        key=natural_sort_key,
                    )
                )
                if observed:
                    key = variant_key(list(observed))
                    if not any(c.key == key and c.from_observed for c in candidates):
                        candidates.append(
                            RestartCandidate(
                                key=key,
                                label=f"salvage-from-step-{failed_step_id}",
                                mutations=observed,
                                status="salvage",
                                verification="sequenced",
                                origin="observed",
                                from_observed=True,
                            )
                        )
        _ = VariantRef
        return candidates


def _ancestor_ids(parent_id: int | None, steps: list[PlanStep]) -> set[int]:
    """Return the set of variant ids that are ancestors of ``parent_id`` (including it)."""
    result: set[int] = set()
    by_child = {s.child_variant_id: s for s in steps}
    current = parent_id
    while current is not None and current not in result:
        result.add(int(current))
        step = by_child.get(current)
        current = step.parent_variant_id if step is not None else None
    return result


def _descendant_ids(child_id: int, steps: list[PlanStep]) -> set[int]:
    """Return the set of variant ids produced below ``child_id`` (including it)."""
    by_parent: dict[int | None, list[PlanStep]] = {}
    for s in steps:
        by_parent.setdefault(s.parent_variant_id, []).append(s)
    result: set[int] = {int(child_id)}
    stack = [child_id]
    while stack:
        current = stack.pop()
        for step in by_parent.get(current, []):
            if step.child_variant_id not in result:
                result.add(int(step.child_variant_id))
                stack.append(step.child_variant_id)
    return result


def activate_plan(engine: Engine, plan_id: int) -> MutagenesisPlan | None:
    """
    Activate a plan (set its lifecycle status to ``active``).

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the updated plan, or ``None`` if not found.
    """
    return update_plan_status(engine, plan_id, "active")


def complete_if_done(engine: Engine, plan_id: int) -> MutagenesisPlan | None:
    """
    Mark a plan ``completed`` when every target is achieved or verified.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the updated plan, or the plan unchanged if targets remain.
    """
    done, total = plan_targets_progress(engine, plan_id)
    if total > 0 and done == total:
        return update_plan_status(engine, plan_id, "completed")
    return get_plan(engine, plan_id)


def plan_targets_progress(engine: Engine, plan_id: int) -> tuple[int, int]:
    """
    Count a plan's achieved-or-verified targets.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: ``(done_targets, total_targets)``; ``(0, 0)`` when the plan has no targets.
    """
    with get_session(engine) as session:
        target_rows = list(session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all())
        if not target_rows:
            return (0, 0)
        done = 0
        for row in target_rows:
            variant = session.get(Variant, row.variant_id)
            if variant is not None and (variant.status == "achieved" or variant.verification != "none"):
                done += 1
        return (done, len(target_rows))


def record_exports(engine: Engine, plan_id: int, records: list[dict[str, Any]]) -> None:
    """
    Store the last export records in ``MutagenesisPlan.settings_json["exports"]``.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param records: the export record dictionaries (format, path, timestamp, version, hash).
    :raises ValueError: if the plan does not exist.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        if plan is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        stored = json.loads(plan.settings_json or "{}")
        stored["exports"] = records
        plan.settings_json = json.dumps(stored)
        session.add(plan)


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


def existing_variant_notes(engine: Engine, plan_id: int) -> dict[int, str]:
    """
    Describe the plan's variants that already existed before this plan, for the variant notes.

    A variant counts when it is achieved (or verified) and this plan does not build it itself, i.e. it was
    reused. The note names the other project(s) that built it, or ``databank`` when no project did.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: ``{variant_id: "existing, project: A, B"}`` for the plan's reused target variants.
    """
    produced = {step.child_variant_id for step in current_version_steps(engine, plan_id)}
    with get_session(engine) as session:
        target_ids = [t.variant_id for t in session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all()]
        variants = {vid: session.get(Variant, vid) for vid in target_ids if vid not in produced}
        existing = [
            vid
            for vid, variant in variants.items()
            if variant is not None and (variant.status in ("achieved", "verified") or variant.verification != "none")
        ]
        projects = variant_projects(session, existing, exclude_plan_id=plan_id)
    return {vid: f"existing, project: {', '.join(projects.get(vid, ())) or 'databank'}" for vid in existing}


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


def add_step(
    engine: Engine,
    plan_version_id: int,
    *,
    round_number: int,
    order_in_round: int = 0,
    parent_variant_id: int | None,
    child_variant_id: int,
    mutations_added: str,
    primer_set_json: str = "{}",
    mode: str = "standard",
    status: str = "planned",
) -> PlanStep:
    """
    Add a mutagenesis step (parent variant -> child variant) to a plan version.

    Validates that the version exists, that the parent and child variants
    exist, that ``round_number`` is at least 1, that ``mutations_added`` is
    non-empty, and that no other step in the same version targets the same
    child variant. ``mutations_added`` is canonicalised.

    :param engine: the database engine.
    :param plan_version_id: id of the plan version the step belongs to.
    :param round_number: the round of the step (must be >= 1).
    :param order_in_round: ordering of the step within its round.
    :param parent_variant_id: id of the parent variant, or ``None`` for the first round.
    :param child_variant_id: id of the child variant produced by the step.
    :param mutations_added: mutations introduced by this step (canonicalised).
    :param primer_set_json: serialized primer set used for the step.
    :param mode: the mutagenesis mode of the step.
    :param status: initial step status (validated).
    :return: the new :class:`PlanStep` row.
    :raises ValueError: if the version, a variant, or the status is invalid, if
        ``round_number`` is below 1, if ``mutations_added`` is empty, or if
        another step in the same version already targets the child variant.
    """
    if status not in STEP_STATUSES:
        msg = f"invalid step status {status!r}; expected one of {STEP_STATUSES}"
        raise ValueError(msg)
    canonical = canonical_mutations(mutations_added)
    if not canonical:
        msg = "mutations_added must not be empty"
        raise ValueError(msg)
    with get_session(engine) as session:
        if session.get(PlanVersion, plan_version_id) is None:
            msg = f"plan version {plan_version_id} not found"
            raise ValueError(msg)
        if parent_variant_id is not None and session.get(Variant, parent_variant_id) is None:
            msg = f"parent variant {parent_variant_id} not found"
            raise ValueError(msg)
        if session.get(Variant, child_variant_id) is None:
            msg = f"child variant {child_variant_id} not found"
            raise ValueError(msg)
        if round_number < 1:
            msg = f"round_number must be >= 1, got {round_number}"
            raise ValueError(msg)
        existing = session.exec(
            select(PlanStep)
            .where(PlanStep.plan_version_id == plan_version_id, PlanStep.child_variant_id == child_variant_id)
            .limit(1)
        ).first()
        if existing is not None:
            msg = f"child variant {child_variant_id} already targeted by another step in version {plan_version_id}"
            raise ValueError(msg)
        step = PlanStep(
            plan_version_id=plan_version_id,
            round_number=round_number,
            order_in_round=order_in_round,
            parent_variant_id=parent_variant_id,
            child_variant_id=child_variant_id,
            mutations_added=canonical,
            primer_set_json=primer_set_json,
            mode=mode,
            status=status,
        )
        session.add(step)
        session.flush()
        return step


def get_step(engine: Engine, step_id: int) -> PlanStep | None:
    """
    Fetch a plan step by id.

    :param engine: the database engine.
    :param step_id: the step id.
    :return: the :class:`PlanStep`, or ``None`` if not found.
    """
    with get_session(engine) as session:
        return session.get(PlanStep, step_id)


def list_steps(engine: Engine, plan_version_id: int) -> list[PlanStep]:
    """
    List the steps of a plan version, ordered by round, order in round, id.

    :param engine: the database engine.
    :param plan_version_id: the plan version id.
    :return: the version's :class:`PlanStep` records.
    """
    with get_session(engine) as session:
        return list(
            session.exec(
                select(PlanStep)
                .where(PlanStep.plan_version_id == plan_version_id)
                .order_by(
                    cast("Column[int]", PlanStep.round_number),
                    cast("Column[int]", PlanStep.order_in_round),
                    cast("Column[int | None]", PlanStep.id),
                )
            ).all()
        )


def _apply_in_cds(sequence: str, mutations: list[str], cds: CodingSequence | None) -> str:
    """Apply protein-level ``mutations`` to the codons of ``cds`` inside the full ``sequence``."""
    from primut.core.mutation import apply_mutations_in_cds, parse_mutation

    if cds is None:
        return sequence  # unknown CDS: leave the sequence unchanged
    parsed = [parse_mutation(m) for m in mutations]
    return apply_mutations_in_cds(sequence, parsed, cds.start, cds.end, cds.strand)


def step_template_sequences(engine: Engine, plan_id: int) -> tuple[dict[int, str], bool]:
    """
    Return the parent-construct sequence of every step of a plan's current version.

    The parent construct is the variant's stored DNA when present, otherwise the
    plan's base plasmid with the parent's mutations applied inside the target
    CDS. First-round steps use the base plasmid.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: ``({step_id: parent sequence}, base plasmid is circular)``.
    """
    with get_session(engine) as session:
        plan = session.get(MutagenesisPlan, plan_id)
        plasmid = session.get(Plasmid, plan.base_plasmid_id) if plan is not None else None
        if plan is None or plasmid is None:
            return {}, False
        cds = session.get(CodingSequence, plan.target_cds_id)
        version = session.exec(
            select(PlanVersion).where(PlanVersion.plan_id == plan_id, PlanVersion.version == plan.current_version)
        ).first()
        if version is None:
            return {}, False
        steps = session.exec(select(PlanStep).where(PlanStep.plan_version_id == version.id)).all()
        by_parent: dict[int | None, str] = {None: plasmid.sequence}
        result: dict[int, str] = {}
        for step in steps:
            if step.id is None:
                continue
            if step.parent_variant_id not in by_parent:
                parent = session.get(Variant, step.parent_variant_id) if step.parent_variant_id is not None else None
                if parent is not None and parent.dna:
                    sequence = parent.dna
                elif parent is not None:
                    sequence = _apply_in_cds(plasmid.sequence, _canonical_list(parent.mutations), cds)
                else:
                    sequence = plasmid.sequence
                by_parent[step.parent_variant_id] = sequence
            result[step.id] = by_parent[step.parent_variant_id]
        return result, plasmid.topology == "circular"


def update_step_primers(engine: Engine, step_id: int, primers: tuple[Any, ...] | list[Any]) -> PlanStep | None:
    """
    Replace the primer pairs stored on a plan step (manual primer edits).

    The step's ``needs_manual_design`` flag is cleared when primers are given;
    other stored fields (warnings) are kept.

    :param engine: the database engine.
    :param step_id: the step id.
    :param primers: the new :class:`~primut.planning.model.PrimerPair` list.
    :return: the updated :class:`PlanStep`, or ``None`` if not found.
    """
    from primut.planning.primer_design import StepPrimerResult, step_primers_from_json, step_primers_to_json

    with get_session(engine) as session:
        step = session.get(PlanStep, step_id)
        if step is None:
            return None
        _old, needs_manual, warnings = step_primers_from_json(step.primer_set_json)
        step.primer_set_json = step_primers_to_json(
            StepPrimerResult(
                primers=tuple(primers),
                needs_manual_design=needs_manual and not primers,
                warnings=warnings,
            )
        )
        session.add(step)
        session.commit()
        session.refresh(step)
        return step


def update_step_status(engine: Engine, step_id: int, status: str) -> PlanStep | None:
    """
    Change a step's status.

    :param engine: the database engine.
    :param step_id: the step id.
    :param status: the new status (validated against the step statuses).
    :return: the updated :class:`PlanStep`, or ``None`` if not found.
    :raises ValueError: if the status is not a valid step status.
    """
    if status not in STEP_STATUSES:
        msg = f"invalid step status {status!r}; expected one of {STEP_STATUSES}"
        raise ValueError(msg)
    with get_session(engine) as session:
        step = session.get(PlanStep, step_id)
        if step is None:
            return None
        step.status = status
        step.modified_at = datetime.now()
        session.add(step)
        return step


def record_outcome(
    engine: Engine,
    step_id: int,
    *,
    outcome: str,
    observed_mutations: str = "",
    unexpected_mutations: str = "",
    sequence_verified: bool = False,
    clone_label: str = "",
    recorded_by: str = "",
    note_id: int | None = None,
) -> StepOutcome:
    """
    Record the outcome of an executed step and update the step's status.

    The outcome row and the step status update happen in the same
    transaction. The child variant's status is intentionally left untouched;
    the execution/planner layer owns that decision. An existing
    ``achieved``/``partial``/``failed`` status may be re-recorded (a
    correction), but a ``superseded`` or ``satisfied`` step is no longer
    writable.

    :param engine: the database engine.
    :param step_id: the step the outcome belongs to.
    :param outcome: one of ``achieved``, ``partial``, ``failed``, ``skipped``.
    :param observed_mutations: mutations actually observed (canonicalised).
    :param unexpected_mutations: unexpected mutations observed (canonicalised).
    :param sequence_verified: whether the sequence was verified.
    :param clone_label: label of the clone the outcome was recorded from.
    :param recorded_by: who recorded the outcome.
    :param note_id: optional id of a note attached to the outcome.
    :return: the new :class:`StepOutcome` row.
    :raises ValueError: if the step does not exist, the outcome is invalid, or
        the step is ``superseded`` or ``satisfied``.
    """
    if outcome not in OUTCOMES:
        msg = f"invalid outcome {outcome!r}; expected one of {OUTCOMES}"
        raise ValueError(msg)
    with get_session(engine) as session:
        step = session.get(PlanStep, step_id)
        if step is None:
            msg = f"step {step_id} not found"
            raise ValueError(msg)
        if step.status in _READ_ONLY_STEP_STATUSES:
            msg = (
                f"step {step_id} is {step.status} and no longer writable; "
                "record the outcome on the step of the version that supersedes it"
            )
            raise ValueError(msg)
        row = StepOutcome(
            step_id=step_id,
            outcome=outcome,
            observed_mutations=canonical_mutations(observed_mutations),
            unexpected_mutations=canonical_mutations(unexpected_mutations),
            sequence_verified=sequence_verified,
            clone_label=clone_label,
            recorded_by=recorded_by,
            note_id=note_id,
        )
        session.add(row)
        step.status = outcome
        step.modified_at = datetime.now()
        session.add(step)
        session.flush()
        return row


def get_outcome(engine: Engine, step_id: int) -> StepOutcome | None:
    """
    Fetch the latest outcome recorded for a step.

    If more than one outcome exists for the step, the one with the highest id
    (the most recently inserted) is returned.

    :param engine: the database engine.
    :param step_id: the step id.
    :return: the latest :class:`StepOutcome`, or ``None`` if none exists.
    """
    with get_session(engine) as session:
        return session.exec(
            select(StepOutcome)
            .where(StepOutcome.step_id == step_id)
            .order_by(cast("Column[int | None]", StepOutcome.id).desc())
            .limit(1)
        ).first()


def create_amendment(
    engine: Engine,
    *,
    plan_id: int,
    base_version_id: int,
    new_version_id: int,
    failed_step_id: int | None = None,
    restart_variant_id: int | None = None,
    retained_mutations: str = "",
    abandoned_mutations: str = "",
    reason: str = "",
) -> Amendment:
    """
    Record an amendment: a new plan version created from a base version.

    Validates that both versions belong to the plan, that they are different
    versions, that the failed step (if given) belongs to the base version, and
    that the restart variant (if given) exists. The retained and abandoned
    mutations are canonicalised. No version is created here; the caller is
    expected to have created the new version first.

    :param engine: the database engine.
    :param plan_id: the plan being amended.
    :param base_version_id: id of the version the amendment branches from.
    :param new_version_id: id of the new version the amendment points to.
    :param failed_step_id: optional id of the step that failed, on the base version.
    :param restart_variant_id: optional id of the variant to restart from.
    :param retained_mutations: mutations kept across the amendment (canonicalised).
    :param abandoned_mutations: mutations dropped by the amendment (canonicalised).
    :param reason: free-form reason for the amendment.
    :return: the new :class:`Amendment` row.
    :raises ValueError: if the plan, either version, the failed step, or the
        restart variant does not exist or does not belong to the given plan or
        base version, or if the two versions are the same.
    """
    with get_session(engine) as session:
        if session.get(MutagenesisPlan, plan_id) is None:
            msg = f"plan {plan_id} not found"
            raise ValueError(msg)
        base = session.get(PlanVersion, base_version_id)
        if base is None or base.plan_id != plan_id:
            msg = f"base version {base_version_id} not found on plan {plan_id}"
            raise ValueError(msg)
        new_version = session.get(PlanVersion, new_version_id)
        if new_version is None or new_version.plan_id != plan_id:
            msg = f"new version {new_version_id} not found on plan {plan_id}"
            raise ValueError(msg)
        if base_version_id == new_version_id:
            msg = f"base and new version must differ, both are {base_version_id}"
            raise ValueError(msg)
        if failed_step_id is not None:
            step = session.get(PlanStep, failed_step_id)
            if step is None or step.plan_version_id != base_version_id:
                msg = f"failed step {failed_step_id} not found on base version {base_version_id}"
                raise ValueError(msg)
        if restart_variant_id is not None and session.get(Variant, restart_variant_id) is None:
            msg = f"restart variant {restart_variant_id} not found"
            raise ValueError(msg)
        amendment = Amendment(
            plan_id=plan_id,
            base_version_id=base_version_id,
            new_version_id=new_version_id,
            failed_step_id=failed_step_id,
            restart_variant_id=restart_variant_id,
            retained_mutations=canonical_mutations(retained_mutations),
            abandoned_mutations=canonical_mutations(abandoned_mutations),
            reason=reason,
        )
        session.add(amendment)
        session.flush()
        return amendment


def list_amendments(engine: Engine, plan_id: int) -> list[Amendment]:
    """
    List the amendments of a plan, oldest first.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :return: the plan's :class:`Amendment` records, ordered by creation time.
    """
    with get_session(engine) as session:
        return list(
            session.exec(
                select(Amendment)
                .where(Amendment.plan_id == plan_id)
                .order_by(
                    cast("Column[datetime]", Amendment.created_at),
                    cast("Column[int | None]", Amendment.id),
                )
            ).all()
        )
