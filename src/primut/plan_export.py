"""
Build a :class:`~primut.protocol_model.Protocol` from a plan's relational rows.

The single bridge from ``io.plan_io`` rows (plan, version, graph rows, targets,
outcomes, notes, amendments) to the pure protocol model used by every exporter.
"""

from __future__ import annotations

import json
import re
from datetime import datetime

from sqlalchemy.engine import Engine

from primut.io import note_io, plan_io, plasmid_io, variant_io
from primut.io.models import Variant
from primut.planning.model import GraphStep, PlanGraph
from primut.protocol_model import (
    AmendmentInfo,
    NoteInfo,
    OutcomeInfo,
    PrimerInfo,
    Protocol,
    ProtocolRound,
    ProtocolStep,
    ProtocolVariant,
    ReuseInfo,
)

__all__ = ["build_protocol", "protocol_slug"]


def protocol_slug(title: str) -> str:
    """
    Return a filesystem-friendly slug for a protocol title.

    :param title: the plan title.
    :return: lowercase letters/digits/underscore with the other runs as ``-``.
    """
    slug = re.sub(r"[^a-z0-9_-]+", "-", title.strip().lower()).strip("-")
    return slug or "plan"


def _variant_list(mutations: str) -> list[str]:
    """Split a canonical mutation string into a list."""
    return [m.strip() for m in (mutations or "").split(",") if m.strip()]


def _variant(variant: Variant) -> ProtocolVariant:
    """Map a Variant row to a :class:`ProtocolVariant`."""
    mutations = _variant_list(variant.mutations or "")
    return ProtocolVariant(
        label=variant.label,
        mutations=mutations,
        status=variant.status or "",
        verification=variant.verification or "",
        source=variant.origin or "",
    )


def _step_primers(step: GraphStep, parent_label: str, child_label: str) -> list[PrimerInfo]:
    """Map a step's primer pairs to :class:`PrimerInfo` records."""
    return [
        PrimerInfo(
            round_number=step.round_number,
            parent=parent_label,
            child=child_label,
            mutations=list(pair.mutations),
            forward=pair.forward,
            reverse=pair.reverse,
            forward_tm=pair.forward_tm,
            reverse_tm=pair.reverse_tm,
            forward_gc=pair.forward_gc,
            reverse_gc=pair.reverse_gc,
            warnings=list(pair.warnings),
        )
        for pair in step.primers
    ]


def _steps_by_round(graph: PlanGraph) -> list[ProtocolRound]:
    """Group the graph's steps into :class:`ProtocolRound` records."""
    labels = {node.node_id: node.label for node in graph.nodes}
    labels.setdefault(graph.root.key, graph.root.label)
    rounds: dict[int, list[ProtocolStep]] = {}
    for step in sorted(graph.steps, key=lambda s: (s.round_number, s.order_in_round)):
        parent_label = labels.get(step.parent_key, step.parent_key) if step.parent_key is not None else graph.root.label
        child_label = labels.get(step.child_key, step.child_key)
        rounds.setdefault(step.round_number, []).append(
            ProtocolStep(
                round_number=step.round_number,
                parent_variant=parent_label,
                new_variant=child_label,
                mutations_added=list(step.mutations_added),
                status=step.status,
                warnings=list(step.warnings),
                primers=_step_primers(step, parent_label, child_label),
            )
        )
    return [ProtocolRound(round_number=rn, steps=steps) for rn, steps in sorted(rounds.items())]


def _notes_for_plan(
    engine: Engine,
    plan_id: int,
    target_variants: list[tuple[int, str]],
    step_rows: list[tuple[int, str]],
) -> list[NoteInfo]:
    """
    Collect plan, target-variant, and step notes as :class:`NoteInfo` records.

    Variant and step notes carry the construct label as ``subject_id`` so
    exports (variant CSV, step notes) can match them by label.
    """
    notes: list[NoteInfo] = []

    def add(engine_subject: str, subject_id: int | str, subject_label: str) -> None:
        for note in note_io.list_notes(engine, engine_subject, subject_id):
            notes.append(
                NoteInfo(
                    subject=engine_subject,
                    subject_id=subject_label,
                    body=note.body,
                    author=note.author,
                    tags=note.tags,
                )
            )

    add("plan", plan_id, str(plan_id))
    for vid, label in target_variants:
        add("variant", vid, label)
    for sid, label in step_rows:
        add("step", sid, label)
    return notes


def _amendment_infos(engine: Engine, plan_id: int) -> list[AmendmentInfo]:
    """List the plan's amendments as :class:`AmendmentInfo` records."""
    versions = {v.id: v for v in plan_io.list_versions(engine, plan_id)}
    infos: list[AmendmentInfo] = []
    for amendment in plan_io.list_amendments(engine, plan_id):
        base = versions.get(amendment.base_version_id)
        new = versions.get(amendment.new_version_id)
        restart_label = "WT"
        if amendment.restart_variant_id is not None:
            variant = variant_io.get_variant_by_id(engine, amendment.restart_variant_id)
            if variant is not None:
                restart_label = variant.label
        infos.append(
            AmendmentInfo(
                version=new.version if new is not None else 0,
                base_version=base.version if base is not None else 0,
                restart_label=restart_label,
                retained=amendment.retained_mutations,
                abandoned=amendment.abandoned_mutations,
                reason=amendment.reason or "",
            )
        )
    return infos


def build_protocol(engine: Engine, plan_id: int, version: int | None = None) -> Protocol:
    """
    Build the protocol model for a plan version from its relational rows.

    :param engine: the database engine.
    :param plan_id: the plan id.
    :param version: version number (defaults to the plan's current version).
    :return: the :class:`Protocol`.
    :raises ValueError: if the plan or version does not exist.
    """
    plan = plan_io.get_plan(engine, plan_id)
    if plan is None:
        msg = f"plan {plan_id} not found"
        raise ValueError(msg)
    version_number = plan.current_version if version is None else version
    plan_version = plan_io.get_version(engine, plan_id, version_number)
    if plan_version is None:
        msg = f"plan {plan_id} version {version_number} not found"
        raise ValueError(msg)
    graph = plan_io.load_plan_graph(engine, plan_id, version_number)
    stored = json.loads(plan.settings_json or "{}")

    final_variants: list[ProtocolVariant] = []
    target_variants: list[tuple[int, str]] = []
    for row in plan_io.list_targets(engine, plan_id):
        variant = variant_io.get_variant_by_id(engine, row.variant_id)
        if variant is not None:
            final_variants.append(_variant(variant))
            target_variants.append((row.variant_id, variant.label))
    all_variants: list[ProtocolVariant] = list(final_variants)
    seen_labels = {v.label for v in all_variants}
    if graph is not None:
        for node in graph.nodes:
            if node.kind in ("root", "reuse"):
                continue
            if node.label in seen_labels:
                continue
            seen_labels.add(node.label)
            all_variants.append(ProtocolVariant(label=node.label, mutations=list(node.mutations), status=node.status))

    rounds = _steps_by_round(graph) if graph is not None else []
    step_rows = plan_io.list_steps(engine, plan_version.id) if plan_version.id is not None else []
    step_note_rows: list[tuple[int, str]] = []
    step_label_by_id: dict[int, str] = {}
    for step_row in step_rows:
        if step_row.id is None:
            continue
        child = variant_io.get_variant_by_id(engine, step_row.child_variant_id)
        child_label = child.label if child is not None else str(step_row.child_variant_id)
        step_note_rows.append((step_row.id, child_label))
        step_label_by_id[step_row.id] = child_label

    outcomes_by_step = plan_io.list_step_outcomes(engine, plan_version.id) if plan_version.id is not None else {}
    outcomes: list[OutcomeInfo] = []
    step_outcome_by_label: dict[str, tuple[str, str]] = {}
    for step_row in step_rows:
        outcome = outcomes_by_step.get(step_row.id or 0)
        if outcome is None:
            continue
        child = variant_io.get_variant_by_id(engine, step_row.child_variant_id)
        child_label = child.label if child is not None else str(step_row.child_variant_id)
        outcomes.append(
            OutcomeInfo(
                step_label=child_label,
                outcome=outcome.outcome,
                observed=outcome.observed_mutations,
                unexpected=outcome.unexpected_mutations,
                clone_label=outcome.clone_label,
                verified=bool(outcome.sequence_verified),
            )
        )
        step_outcome_by_label[child_label] = (outcome.outcome, outcome.clone_label or "")
    for rnd in rounds:
        for proto_step in rnd.steps:
            found = step_outcome_by_label.get(proto_step.new_variant)
            if found is not None:
                proto_step.outcome, proto_step.clone_label = found

    plasmid = plasmid_io.get_plasmid(engine, plan.base_plasmid_id)
    cds_rows = plasmid_io.list_cds(engine, plan.base_plasmid_id)
    cds_row = next((row for row in cds_rows if row.id == plan.target_cds_id), None)
    parent_name = ""
    if plan.parent_plan_id is not None:
        parent = plan_io.get_plan(engine, plan.parent_plan_id)
        if parent is not None:
            parent_name = parent.name

    label_prefix = str(stored.get("label_prefix", "")) or (graph.label_prefix if graph is not None else "")
    mode = graph.steps[0].mode if graph is not None and graph.steps else str(stored.get("mode", "standard"))
    reuse: list[ReuseInfo] = []
    labels = {node.node_id: node.label for node in graph.nodes} if graph is not None else {}
    if graph is not None:
        for record in graph.reuse:
            reuse.append(
                ReuseInfo(
                    construct=labels.get(record.construct_key, record.construct_key),
                    source=record.source,
                    reused_by=list(record.reused_by),
                    reactions_saved=record.reactions_saved,
                    projects=list(record.projects),
                )
            )
    warnings = [w.message for w in graph.warnings] if graph is not None else []
    notes = _notes_for_plan(engine, plan_id, target_variants, step_note_rows)
    step_notes_by_label: dict[str, list[str]] = {}
    for note in notes:
        if note.subject == "step":
            step_notes_by_label.setdefault(note.subject_id, []).append(note.body)
    for rnd in rounds:
        for proto_step in rnd.steps:
            proto_step.notes = list(step_notes_by_label.get(proto_step.new_variant, []))
    return Protocol(
        plan_id=plan.id or 0,
        plan_version=version_number,
        title=plan.name,
        status=plan.status,
        base_plasmid_name=plasmid.name if plasmid is not None else "",
        target_cds_name=cds_row.name if cds_row is not None else "",
        parent_plan_name=parent_name,
        variant_prefix=label_prefix,
        final_variants=final_variants,
        all_variants=all_variants,
        rounds=rounds,
        amendments=_amendment_infos(engine, plan_id),
        notes=notes,
        outcomes=outcomes,
        reuse=reuse,
        warnings=warnings,
        label_prefix=label_prefix,
        generated_at=datetime.now().isoformat(timespec="seconds"),
        mode=mode,
    )
