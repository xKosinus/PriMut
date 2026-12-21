"""
Pure review summary for the plan review screen and the plan overview tab.

:func:`summarise` converts a :class:`PlanGraph` into plain rows and figures:
the inputs summary, the rounds table, the reuse summary, satisfied targets,
warnings, and the cost estimate. No Qt, no database.
"""

from __future__ import annotations

from dataclasses import dataclass

from primut.planning.model import PlanGraph, PlanWarning


@dataclass(frozen=True)
class RoundRow:
    """One row of the rounds table (one plan step)."""

    round_number: int
    step_index: int
    parent: str
    child: str
    mutations: str
    primers: str
    status: str
    warning: str


@dataclass(frozen=True)
class ReuseRow:
    """One reused construct in the reuse summary."""

    label: str
    source: str
    reused_by: tuple[str, ...]
    reactions_saved: int


@dataclass(frozen=True)
class ReviewSummary:
    """Everything the review screen shows about a planned graph."""

    inputs: dict[str, str]
    rows: tuple[RoundRow, ...] = ()
    reuse: tuple[ReuseRow, ...] = ()
    satisfied_targets: tuple[str, ...] = ()
    warnings: tuple[PlanWarning, ...] = ()
    estimated_reactions: int = 0
    estimated_rounds: int = 0
    primer_count: int = 0
    manual_steps: int = 0
    excluded_reuse: tuple[str, ...] = ()


def summarise(graph: PlanGraph) -> ReviewSummary:
    """
    Summarise a plan graph for review.

    :param graph: the plan graph.
    :return: the :class:`ReviewSummary`.
    """
    labels = {node.node_id: node.label for node in graph.nodes}
    labels.setdefault(graph.root.key, graph.root.label)
    target_keys = {t.key for t in graph.targets}
    input_settings = graph.settings
    inputs = {
        "base_plasmid": getattr(graph, "base_plasmid_name", "") or graph.root.label,
        "target_cds": getattr(graph, "target_cds_name", ""),
        "targets": str(len(graph.targets)),
        "codon_table": input_settings.codon_table,
        "mode": graph.steps[0].mode if graph.steps else "standard",
        "primer_pairs_per_step": str(input_settings.primer_pairs_per_reaction),
    }
    rows: list[RoundRow] = []
    primer_count = 0
    manual_steps = 0
    for step in sorted(graph.steps, key=lambda s: (s.round_number, s.order_in_round)):
        parent_label = labels.get(step.parent_key, step.parent_key) if step.parent_key is not None else graph.root.label
        child_label = labels.get(step.child_key, step.child_key)
        if step.needs_manual_design:
            primers_text = "manual"
            manual_steps += 1
        elif step.primers:
            primer_count += len(step.primers)
            pairs = [f"F/{p.forward_tm:.0f}°C R/{p.reverse_tm:.0f}°C" for p in step.primers]
            primers_text = "; ".join(pairs)
        else:
            primers_text = "—"
        warning_parts = list(step.warnings)
        if step.needs_manual_design and not warning_parts:
            warning_parts.append("manual primer design needed")
        rows.append(
            RoundRow(
                round_number=step.round_number,
                step_index=step.order_in_round,
                parent=parent_label,
                child=child_label,
                mutations=", ".join(step.mutations_added),
                primers=primers_text,
                status=step.status,
                warning="; ".join(warning_parts),
            )
        )
    reuse_rows = tuple(
        ReuseRow(
            label=labels.get(r.construct_key, r.construct_key),
            source=r.source,
            reused_by=r.reused_by,
            reactions_saved=r.reactions_saved,
        )
        for r in graph.reuse
    )
    satisfied = tuple(t.label for t in graph.targets if t.key in target_keys and t.source == "reuse")
    return ReviewSummary(
        inputs=inputs,
        rows=tuple(rows),
        reuse=reuse_rows,
        satisfied_targets=satisfied,
        warnings=graph.warnings,
        estimated_reactions=graph.estimated_reactions,
        estimated_rounds=graph.estimated_rounds,
        primer_count=primer_count,
        manual_steps=manual_steps,
        excluded_reuse=graph.excluded_reuse,
    )
