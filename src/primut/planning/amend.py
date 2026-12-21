"""
Pure amendment algorithm: restart-candidate ranking and re-planning from a restart construct.

:func:`rank_restart_candidates` orders restart points per spec §8.4.2 (sequenced
partial clone first, then verified ancestors/parent, other subset constructs,
unverified parent, external constructs, and the base plasmid last).
:func:`amend` validates the restart construct, keeps the target list (full
mutation sets), re-plans from the restart root with all achieved/verified
constructs available, and reports the superseded keys and the retained/abandoned
mutations. Pure: no Qt, no database, no file I/O.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from primut.core.mutation import natural_sort_key, variant_key
from primut.planning.model import (
    AvailableConstruct,
    CDSRef,
    GraphNode,
    PlanGraph,
    PlannerInput,
    PlanWarning,
    PlasmidRef,
    PrimerSettings,
    TargetVariant,
    VariantRef,
)
from primut.planning.planner import plan
from primut.protocol_model import ProtocolMode

__all__ = [
    "AmendInput",
    "AmendResult",
    "RestartCandidate",
    "amend",
    "default_restart",
    "rank_restart_candidates",
]


@dataclass(frozen=True)
class RestartCandidate:
    """One candidate restart construct for an amendment."""

    key: str
    label: str
    mutations: tuple[str, ...]
    status: str
    verification: str
    origin: str
    is_ancestor: bool = False
    is_parent: bool = False
    external: bool = False
    from_observed: bool = False
    variant_id: int | None = None


def _is_verified(candidate: RestartCandidate) -> bool:
    """Return ``True`` when a candidate's construct is achieved/verified/sequenced."""
    if candidate.verification not in ("", "none"):
        return True
    return candidate.status in ("achieved", "verified")


def _is_subset(candidate_mutations: tuple[str, ...], target_sets: list[frozenset[str]]) -> bool:
    """Return ``True`` when the candidate's mutations are a subset of every target."""
    cset = frozenset(candidate_mutations)
    return all(cset <= tset for tset in target_sets)


def rank_restart_candidates(
    candidates: Sequence[RestartCandidate],
    targets: Sequence[TargetVariant],
) -> list[RestartCandidate]:
    """
    Rank restart candidates for a failed step (spec §8.4.2 ordering).

    :param candidates: all candidate constructs (including base plasmid ``key=""``).
    :param targets: the plan's target variants (full mutation sets).
    :return: the subset candidates ordered best-first (non-subset candidates dropped).
    """
    target_sets = [frozenset(t.mutations) for t in targets]
    subset = [c for c in candidates if _is_subset(c.mutations, target_sets)]

    def bucket(candidate: RestartCandidate) -> int:
        if candidate.external:
            return 5
        if candidate.key == "" and not candidate.mutations:
            return 6
        if candidate.from_observed:
            return 1
        if candidate.is_parent:
            return 2 if _is_verified(candidate) else 4
        return 3

    def sort_key(candidate: RestartCandidate) -> tuple[object, ...]:
        b = bucket(candidate)
        if b == 1:
            return (b, natural_sort_key(candidate.label))
        if b == 2:
            return (b, -len(candidate.mutations), natural_sort_key(candidate.key))
        if b == 3:
            return (
                b,
                -len(candidate.mutations),
                0 if _is_verified(candidate) else 1,
                0 if candidate.is_ancestor else 1,
                natural_sort_key(candidate.key),
            )
        if b == 4:
            return (b, -len(candidate.mutations), natural_sort_key(candidate.key))
        if b == 5:
            return (b, -len(candidate.mutations), natural_sort_key(candidate.key))
        return (b, natural_sort_key(candidate.key))

    return sorted(subset, key=sort_key)


def default_restart(
    candidates: Sequence[RestartCandidate],
    targets: Sequence[TargetVariant],
) -> RestartCandidate | None:
    """Return the default restart candidate (first ranked), or ``None``."""
    ranked = rank_restart_candidates(candidates, targets)
    return ranked[0] if ranked else None


@dataclass(frozen=True)
class AmendInput:
    """Everything pure amend needs."""

    plan_ref: str
    plasmid: PlasmidRef
    cds: CDSRef
    targets: tuple[TargetVariant, ...]
    base_version_id: int
    failed_step_key: str
    failed_step_parent_key: str | None
    failed_step_mutations: tuple[str, ...]
    restart: VariantRef
    available: tuple[AvailableConstruct, ...] = ()
    known_ancestor_keys: tuple[str, ...] = ()
    known_descendant_keys: tuple[str, ...] = ()
    settings: PrimerSettings = field(default_factory=PrimerSettings)
    max_primer_groups_per_step: int = 1
    mode: ProtocolMode = ProtocolMode.STANDARD
    label_prefix: str = ""
    excluded_reuse: tuple[str, ...] = ()
    external: bool = False


@dataclass(frozen=True)
class AmendResult:
    """The outcome of :func:`amend`."""

    graph: PlanGraph
    superseded_keys: tuple[str, ...] = ()
    remaining_targets: tuple[TargetVariant, ...] = ()
    satisfied_targets: tuple[str, ...] = ()
    retained: tuple[str, ...] = ()
    abandoned: tuple[str, ...] = ()
    warnings: tuple[PlanWarning, ...] = ()


def amend(inp: AmendInput) -> AmendResult:
    """
    Re-plan a failed step's plan from a chosen restart construct.

    :param inp: the amendment input.
    :return: the :class:`AmendResult`.
    :raises ValueError: for an external restart ("use Branch"), or a restart
        whose mutations are not a subset of every target.
    """
    if inp.external:
        msg = "restart construct belongs to another plan; use Branch instead"
        raise ValueError(msg)
    restart_set = frozenset(inp.restart.mutations)
    target_sets = [(t, frozenset(t.mutations)) for t in inp.targets]
    for target, tset in target_sets:
        if not restart_set <= tset:
            msg = f"restart construct does not reach target {', '.join(target.mutations)}"
            raise ValueError(msg)
    warnings: list[PlanWarning] = []
    verified = (
        inp.restart.status in ("achieved", "verified")
        or (inp.restart.status == "salvage" and True)
        or (inp.restart.status == "salvage" and inp.restart.source not in ("",))
    )
    # A salvage construct without verification is treated as unverified.
    verified = inp.restart.status in ("achieved", "verified") or (
        inp.restart.status == "salvage" and inp.restart.source == "sequenced"
    )
    if inp.restart.status == "salvage" and inp.restart.source == "salvage":
        verified = True
    if not verified:
        warnings.append(
            PlanWarning(
                code="restart_not_verified",
                message=f"restart construct {inp.restart.label} is not verified",
                subject=inp.restart.key,
            )
        )
        if inp.failed_step_parent_key is not None and inp.restart.key == inp.failed_step_parent_key:
            warnings.append(
                PlanWarning(
                    code="parent_not_verified",
                    message=f"the failed step's parent {inp.restart.label} is not verified",
                    subject=inp.restart.key,
                )
            )
    available: list[AvailableConstruct] = []
    seen_keys: set[str] = set()
    for construct in (*inp.available, AvailableConstruct(inp.restart, "restart")):
        if construct.variant.key in seen_keys:
            continue
        seen_keys.add(construct.variant.key)
        available.append(construct)
    graph = plan(
        PlannerInput(
            base_plasmid=inp.plasmid,
            target_cds=inp.cds,
            targets=inp.targets,
            available_constructs=tuple(available),
            primer_settings=inp.settings,
            max_primer_groups_per_step=inp.max_primer_groups_per_step,
            mode=inp.mode,
            reuse=True,
            label_prefix=inp.label_prefix,
            excluded_reuse=inp.excluded_reuse,
            root=inp.restart,
        )
    )
    satisfied_keys = sorted(
        {variant_key(list(t.mutations)) for t, tset in target_sets if tset == restart_set}, key=natural_sort_key
    )
    remaining = tuple(t for t, tset in target_sets if tset != restart_set)
    step_children = {s.child_key for s in graph.steps}
    node_ids = {n.node_id for n in graph.nodes}
    superseded_ordered = list(dict.fromkeys(k for k in (inp.failed_step_key, *inp.known_descendant_keys) if k))
    superseded_keys = tuple(superseded_ordered)
    extra_nodes: list[GraphNode] = []
    target_keys = {variant_key(list(t.mutations)) for t, _tset in target_sets}
    for key in superseded_ordered:
        if key in step_children or key in node_ids:
            continue
        mutations = tuple(key.split(",")) if key else ()
        kind = "target" if key in target_keys else "intermediate"
        extra_nodes.append(
            GraphNode(
                node_id=key,
                kind=kind,
                label=key,
                mutations=mutations,
                round_number=0,
                status="superseded",
            )
        )
    if extra_nodes:
        graph = PlanGraph(
            root=graph.root,
            nodes=(*graph.nodes, *extra_nodes),
            steps=graph.steps,
            rounds=graph.rounds,
            targets=graph.targets,
            reuse=graph.reuse,
            warnings=graph.warnings,
            estimated_reactions=graph.estimated_reactions,
            estimated_rounds=graph.estimated_rounds,
            label_prefix=graph.label_prefix,
            settings=graph.settings,
            excluded_reuse=graph.excluded_reuse,
            base_plasmid_name=graph.base_plasmid_name,
            target_cds_name=graph.target_cds_name,
        )
    failed_set = frozenset(inp.failed_step_mutations)
    retained = tuple(sorted(restart_set & failed_set, key=natural_sort_key))
    abandoned = tuple(sorted(failed_set - restart_set, key=natural_sort_key))
    all_warnings = (*graph.warnings, *warnings)
    return AmendResult(
        graph=graph,
        superseded_keys=superseded_keys,
        remaining_targets=remaining,
        satisfied_targets=tuple(satisfied_keys),
        retained=retained,
        abandoned=abandoned,
        warnings=all_warnings,
    )
