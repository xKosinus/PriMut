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
from datetime import datetime
from typing import TYPE_CHECKING, Any, cast

from sqlalchemy import Column, func
from sqlalchemy.engine import Engine
from sqlmodel import select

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
    from primut.io.plasmid_io import sequence_hash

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
        plasmid = Plasmid(
            name=plasmid_name,
            sequence=sequence,
            topology=topology,
            sequence_hash=sequence_hash(sequence),
        )
        session.add(plasmid)
        session.flush()
        cds = CodingSequence(
            plasmid_id=plasmid.id or 0,
            name=cds_name,
            start=cds_start,
            end=cds_end,
            is_target=True,
        )
        session.add(cds)
        session.flush()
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
        status=node.status or "planned",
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


def _store_settings(plan: MutagenesisPlan, settings_json: str | None, graph: Any) -> None:
    """Merge ``settings_json`` (optional) and the serialised graph into plan.settings_json."""
    stored: dict[str, Any] = {}
    if settings_json is not None:
        stored = json.loads(settings_json) if settings_json.strip() else {}
    elif plan.settings_json:
        stored = json.loads(plan.settings_json)
    stored["graph"] = graph.to_dict()
    plan.settings_json = json.dumps(stored)


def save_plan_graph(
    engine: Engine,
    plan_id: int,
    graph: PlanGraph,
    *,
    settings_json: str | None = None,
    description: str | None = None,
    plan_note: str | None = None,
) -> PlanVersion:
    """
    Persist a plan graph onto the plan in one transaction.

    A ``draft`` plan's current version is replaced in place; any other plan
    status gets a new ``PlanVersion(reason="replan")`` while earlier versions
    stay untouched. The full graph JSON is stored in ``settings_json["graph"]``.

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
        if plan.status != "draft":
            existing_sets: set[str] = set()
            for target_row in session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all():
                variant = session.get(Variant, target_row.variant_id)
                if variant is not None:
                    existing_sets.add(canonical_mutations(variant.mutations))
            new_sets = {canonical_mutations(list(t.mutations)) for t in graph.targets}
            if existing_sets != new_sets:
                msg = "changing a plan's target set requires a branch or a new plan"
                raise ValueError(msg)
        version_id = version.id or 0
        _write_graph_rows(session, version_id, plan, graph, replace_targets=plan.status == "draft")
        _store_settings(plan, settings_json, graph)
        if description is not None:
            plan.description = description
        plan.modified_at = datetime.now()
        session.add(plan)
        if plan_note:
            session.add(Note(subject_type="plan", subject_id=str(plan_id), body=plan_note))
        session.flush()
        return version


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
    from primut.io.plasmid_io import sequence_hash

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
        plasmid = Plasmid(
            name=plasmid_name,
            sequence=sequence,
            topology=topology,
            sequence_hash=sequence_hash(sequence),
        )
        session.add(plasmid)
        session.flush()
        cds = CodingSequence(
            plasmid_id=plasmid.id or 0,
            name=cds_name,
            start=cds_start,
            end=cds_end,
            is_target=True,
        )
        session.add(cds)
        session.flush()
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
        _store_settings(plan, settings_json, graph)
        session.add(plan)
        if plan_note:
            session.add(Note(subject_type="plan", subject_id=str(plan.id), body=plan_note))
        return plan


def load_plan_graph(engine: Engine, plan_id: int, version: int | None = None) -> PlanGraph | None:
    """
    Load a plan's saved graph.

    Returns ``None`` when the version has no steps (legacy/unplanned plans).
    Uses the stored graph JSON for the current version, otherwise reconstructs
    a minimal graph from the ``PlanTarget``/``PlanStep`` rows.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param version: version number (defaults to the plan's current version).
    :return: the :class:`PlanGraph`, or ``None``.
    :raises ValueError: if the plan does not exist.
    """
    from primut.planning.model import GraphNode, GraphRound, GraphStep, PlanGraph, VariantRef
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
        steps = list(session.exec(select(PlanStep).where(PlanStep.plan_version_id == plan_version.id)).all())
        if not steps:
            return None
        if version_number == plan.current_version:
            stored = json.loads(plan.settings_json or "{}").get("graph")
            if stored:
                return PlanGraph.from_dict(stored)
        root = VariantRef("", "WT", (), "achieved", "root")
        nodes_map: dict[str, GraphNode] = {"": GraphNode("", "root", "WT", (), 0, "achieved")}
        variant_ids: set[int] = set()
        variant_cache: dict[int, Variant] = {}
        for step in steps:
            if step.parent_variant_id is not None:
                variant_ids.add(step.parent_variant_id)
            variant_ids.add(step.child_variant_id)
        for vid in variant_ids:
            variant = session.get(Variant, vid)
            if variant is not None:
                variant_cache[vid] = variant
        target_rows = list(session.exec(select(PlanTarget).where(PlanTarget.plan_id == plan_id)).all())
        target_ids = {row.variant_id for row in target_rows}
        for vid in target_ids:
            if vid not in variant_cache:
                variant = session.get(Variant, vid)
                if variant is not None:
                    variant_cache[vid] = variant

        def ref(variant: Variant) -> VariantRef:
            mutations = tuple(canonical_mutations(variant.mutations).split(",")) if variant.mutations else ()
            from primut.core.mutation import variant_key

            return VariantRef(variant_key(list(mutations)), variant.label, mutations, variant.status, variant.origin)

        node_rounds: dict[int, int] = {}
        for step in steps:
            node_rounds[step.child_variant_id] = step.round_number
        for vid, variant in variant_cache.items():
            key = ref(variant).key
            if vid in target_ids:
                kind = "target"
            elif variant.status in ("achieved", "verified"):
                kind = "reuse"
            else:
                kind = "intermediate"
            nodes_map[key] = GraphNode(
                key, kind, variant.label, ref(variant).mutations, node_rounds.get(vid, 0), variant.status
            )
        graph_steps: list[GraphStep] = []
        for step in steps:
            child = variant_cache.get(step.child_variant_id)
            parent = variant_cache.get(step.parent_variant_id) if step.parent_variant_id is not None else None
            child_key = ref(child).key if child is not None else str(step.child_variant_id)
            parent_key = ref(parent).key if parent is not None else None
            primers, needs_manual, warnings = step_primers_from_json(step.primer_set_json)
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
                    warnings=warnings,
                )
            )
        rounds = tuple(
            GraphRound(rn, tuple(s.child_key for s in graph_steps if s.round_number == rn))
            for rn in sorted({s.round_number for s in graph_steps})
        )
        targets = tuple(
            ref(variant_cache[row.variant_id])
            for row in sorted(target_rows, key=lambda r: r.target_index)
            if row.variant_id in variant_cache
        )
        return PlanGraph(
            root=root,
            nodes=tuple(nodes_map.values()),
            steps=tuple(graph_steps),
            rounds=rounds,
            targets=targets,
            estimated_reactions=len(graph_steps),
            estimated_rounds=max((s.round_number for s in graph_steps), default=0),
        )


def list_available_constructs(engine: Engine, *, base_plasmid_id: int, cds_id: int) -> list[AvailableConstruct]:
    """
    List databank variants that may be reused for a plasmid/CDS.

    A variant is available when its status is ``achieved`` or its verification
    is not ``none`` and it belongs to the same plasmid or CDS.

    :param engine: the database engine.
    :param base_plasmid_id: the base plasmid id.
    :param cds_id: the target CDS id.
    :return: the :class:`AvailableConstruct` list.
    """
    from primut.core.mutation import mutation_position, variant_key
    from primut.planning.model import AvailableConstruct, VariantRef

    with get_session(engine) as session:
        statement = select(Variant).where((Variant.status == "achieved") | (Variant.verification != "none"))
        statement = statement.where((Variant.plasmid_id == base_plasmid_id) | (Variant.cds_id == cds_id))
        rows = list(session.exec(statement).all())
        result: list[AvailableConstruct] = []
        for row in rows:
            canonical = canonical_mutations(row.mutations)
            mutations = tuple(sorted(canonical.split(","), key=mutation_position)) if canonical else ()
            ref = VariantRef(
                key=variant_key(list(mutations)),
                label=row.label,
                mutations=mutations,
                status="achieved" if row.status == "achieved" else "verified",
                source="databank",
            )
            result.append(AvailableConstruct(variant=ref, origin="databank"))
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
