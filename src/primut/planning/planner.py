"""
The pure, deterministic build-order planner.

:func:`plan` turns a :class:`PlannerInput` into a :class:`PlanGraph`: it
normalises the target mutation sets, collects reusable constructs, greedily
adds shared intermediates that save reactions, chooses each target's parent,
batches mutations into primer groups per step, designs primers against the
actual parent sequence, assigns topological rounds, and reports warnings and
the reaction/round estimate. No Qt, no database, no file I/O.
"""

from __future__ import annotations

from itertools import combinations

from primut.core.mutation import (
    Mutation,
    apply_mutations_in_cds,
    merge_close_mutations,
    mutation_to_string,
    natural_sort_key,
    parse_mutation,
    split_by_max_nt_changes,
    variant_key,
)
from primut.planning.model import (
    AvailableConstruct,
    CDSRef,
    GraphNode,
    GraphRound,
    GraphStep,
    PlanGraph,
    PlannerInput,
    PlanWarning,
    PrimerPair,
    ReuseRecord,
    TargetVariant,
    VariantRef,
)
from primut.planning.primer_design import design_step_primers, window_from_sequence

__all__ = ["plan"]


def _sorted_mutations(mutations: set[str] | frozenset[str] | list[str] | tuple[str, ...]) -> tuple[str, ...]:
    """Return mutations sorted by their numeric position (deterministic)."""
    return tuple(sorted(mutations, key=natural_sort_key))


def _target_key(mutations: tuple[str, ...]) -> str:
    """Return the canonical variant key for a mutation tuple."""
    return variant_key(list(mutations))


def _parent_sequence(
    base_sequence: str,
    cds: CDSRef,
    parent_mutations: tuple[str, ...],
    codon_overrides: dict[int, str] | None,
) -> str:
    """Return the parent's full plasmid sequence with its mutations applied inside the target CDS."""
    if not parent_mutations:
        return base_sequence
    parsed: list[Mutation] = [parse_mutation(m) for m in parent_mutations]
    return apply_mutations_in_cds(
        base_sequence, parsed, cds.start, cds.end, cds.strand, codon_overrides=codon_overrides
    )


def _design_step(
    added: tuple[str, ...],
    parent_mutations: tuple[str, ...],
    inp: PlannerInput,
    codon_overrides: dict[int, str] | None,
) -> tuple[tuple[str, ...], tuple[PrimerPair, ...], bool, tuple[str, ...]]:
    """Design primers for one step; return (mutations_added, primers, needs_manual, warnings)."""
    parent_seq = _parent_sequence(inp.base_plasmid.sequence, inp.target_cds, parent_mutations, codon_overrides)
    window = window_from_sequence(parent_seq, inp.target_cds, inp.base_plasmid.topology)
    result = design_step_primers(
        list(added),
        parent_seq,
        inp.target_cds,
        window,
        inp.primer_settings,
        codon_overrides=codon_overrides,
    )
    return added, result.primers, result.needs_manual_design, result.warnings


def _primer_groups(
    mutations: tuple[str, ...],
    parent_mutations: tuple[str, ...],
    inp: PlannerInput,
    codon_overrides: dict[int, str] | None,
) -> list[tuple[str, ...]]:
    """Group a target's added mutations into primer groups (merge + split)."""
    parsed = [parse_mutation(m) for m in mutations]
    parent_seq = _parent_sequence(inp.base_plasmid.sequence, inp.target_cds, parent_mutations, codon_overrides)
    window = window_from_sequence(parent_seq, inp.target_cds, inp.base_plasmid.topology)
    groups: list[tuple[str, ...]] = []
    for merged in merge_close_mutations(parsed, inp.primer_settings.merge_distance_nt):
        for split in split_by_max_nt_changes(
            window.sequence,
            merged,
            inp.primer_settings.max_nt_changes,
            window.flank_bases // 3,
            codon_overrides=codon_overrides,
        ):
            groups.append(tuple(mutation_to_string(m) for m in sorted(split, key=lambda m: m[1])))
    return groups


def _collect_reuse(
    inp: PlannerInput,
    target_sets: dict[str, frozenset[str]],
    excluded_warnings: list[PlanWarning],
) -> dict[str, AvailableConstruct]:
    """Return reusable available constructs keyed by variant key (subset of some target)."""
    candidates: dict[str, AvailableConstruct] = {}
    excluded = set(inp.excluded_reuse)
    for construct in inp.available_constructs:
        variant = construct.variant
        if variant.status not in ("achieved", "verified"):
            continue
        if variant.key in excluded or variant.canonical in excluded:
            excluded_warnings.append(
                PlanWarning(
                    code="reuse_rejected",
                    message=f"reuse of construct {variant.label or variant.key} was excluded",
                    subject=variant.key,
                )
            )
            continue
        if not variant.mutations:
            continue
        if any(variant.mutation_set <= tset for tset in target_sets.values()):
            candidates[variant.key] = construct
    return candidates


def _find_shared(
    unsolved: dict[str, frozenset[str]],
    reuse_keys: set[str],
) -> list[tuple[str, frozenset[str]]]:
    """Return intermediate subsets (key, mutation set) that save reactions, greedily chosen."""
    all_mutations = sorted(set().union(*unsolved.values()) if unsolved else set(), key=natural_sort_key)
    candidates: set[frozenset[str]] = set()
    if len(all_mutations) <= 12:
        for size in range(1, len(all_mutations) + 1):
            for combo in combinations(all_mutations, size):
                subset = frozenset(combo)
                containing = [key for key, tset in unsolved.items() if subset <= tset]
                if len(containing) >= 2:
                    candidates.add(subset)
    else:
        shared_all: set[str] = set().union(*unsolved.values()) if unsolved else set()
        intersection: set[str] = set(shared_all)
        for tset in unsolved.values():
            intersection &= tset
        ordered = sorted(intersection, key=natural_sort_key)
        for size in range(1, min(4, len(ordered)) + 1):
            for combo in combinations(ordered, size):
                candidates.add(frozenset(combo))
    target_sets = set(unsolved.values())
    built: list[tuple[str, frozenset[str]]] = []
    built_sets: set[frozenset[str]] = set()
    while True:
        best: tuple[tuple[int, int, int, list[str | int]], frozenset[str]] | None = None
        for subset in candidates:
            if subset in built_sets or subset in target_sets:
                continue
            key = _target_key(_sorted_mutations(subset))
            if key in reuse_keys:
                continue
            matching = [tset for tset in unsolved.values() if subset <= tset]
            saved = len(matching) - 1
            if saved <= 0:
                continue
            score = (-saved, -len(matching), len(subset), natural_sort_key(key))
            if best is None or score < best[0]:
                best = (score, subset)
        if best is None:
            break
        subset = best[1]
        built_sets.add(subset)
        built.append((_target_key(_sorted_mutations(subset)), subset))
    return built


def _pick_parent(
    target_set: frozenset[str],
    available: dict[str, tuple[frozenset[str], str]],
) -> str | None:
    """
    Pick the largest proper subset of ``target_set`` among available nodes.

    ``available`` maps node key -> (mutation set, kind priority: reuse <
    intermediate < root). Returns the node key or ``None`` for the root.
    """
    best: tuple[tuple[int, int, list[str | int]], str] | None = None
    for key, (mset, kind) in available.items():
        if not mset < target_set:
            continue
        rank = 0 if kind == "reuse" else 1 if kind == "intermediate" else 2
        score = (-len(mset), rank, natural_sort_key(key))
        if best is None or score < best[0]:
            best = (score, key)
    if best is None:
        return None
    return None if best[1] == "" else best[1]


def plan(inp: PlannerInput) -> PlanGraph:
    """
    Build a deterministic plan graph from the planner input.

    :param inp: the planner input (base plasmid, CDS, targets, constructs, settings).
    :return: the :class:`PlanGraph`.
    :raises ValueError: for empty targets, duplicate target sets, a target
        identical to the root, or an invalid target mutation.
    """
    if not inp.targets:
        msg = "at least one target is required"
        raise ValueError(msg)
    root = inp.root or VariantRef("", "WT", (), "achieved", "root")
    root_set = root.mutation_set
    targets: list[tuple[str, TargetVariant, frozenset[str]]] = []
    seen_keys: set[str] = set()
    wt_targets: list[TargetVariant] = []
    for target in inp.targets:
        mutations = _sorted_mutations(set(target.mutations))
        if not mutations:
            if target.label.upper() == "WT":
                wt_targets.append(TargetVariant(label=target.label, mutations=(), note=target.note))
                continue
            msg = f"target {target.label!r} is identical to the root (empty mutation list)"
            raise ValueError(msg)
        key = _target_key(mutations)
        if key in seen_keys:
            msg = f"duplicate target mutation set {key}"
            raise ValueError(msg)
        seen_keys.add(key)
        targets.append(
            (
                key,
                TargetVariant(
                    label=target.label, mutations=mutations, codon_overrides=target.codon_overrides, note=target.note
                ),
                frozenset(mutations),
            )
        )
    targets.sort(key=lambda item: natural_sort_key(item[0]))
    target_sets = {key: tset for key, _t, tset in targets}
    target_labels = {key: (inp.label_prefix + (t.label or key)) for key, t, _tset in targets}
    overrides_for = {key: t.codon_overrides for key, t, _tset in targets}
    if wt_targets:
        target_sets[""] = frozenset()
        target_labels[""] = inp.label_prefix + wt_targets[0].label

    excluded_warnings: list[PlanWarning] = []
    reuse_candidates: dict[str, AvailableConstruct] = {}
    if inp.reuse:
        reuse_candidates = _collect_reuse(inp, target_sets, excluded_warnings)

    # A target equal to the root or a reuse candidate is satisfied (no step).
    root_satisfied: set[str] = {key for key, tset in target_sets.items() if key != "" and tset == root_set}
    satisfied: set[str] = set(root_satisfied)
    for key, tset in target_sets.items():
        for variant in (c.variant for c in reuse_candidates.values()):
            if variant.mutation_set == tset:
                satisfied.add(key)
                break
    unsolved: dict[str, frozenset[str]] = {key: tset for key, tset in target_sets.items() if key not in satisfied}

    # Shared intermediates among unsolved targets.
    shared = _find_shared(unsolved, set(reuse_candidates)) if len(unsolved) >= 2 else []

    # Step construction helpers.
    steps: list[GraphStep] = []
    node_kind: dict[str, str] = {root.key: "root"}
    node_mutations: dict[str, tuple[str, ...]] = {root.key: root.mutations}
    node_label: dict[str, str] = {root.key: root.label}
    node_status: dict[str, str] = {root.key: root.status}
    node_round: dict[str, int] = {root.key: 0}
    warnings: list[PlanWarning] = list(excluded_warnings)

    # Available parents: key -> (mutation set, kind)
    available_parents: dict[str, tuple[frozenset[str], str]] = {root.key: (root_set, "root")}
    for construct in reuse_candidates.values():
        variant = construct.variant
        available_parents[variant.key] = (variant.mutation_set, "reuse")
        node_kind[variant.key] = "reuse"
        node_mutations[variant.key] = variant.mutations
        node_label[variant.key] = variant.label
        node_status[variant.key] = variant.status
        node_round[variant.key] = 0

    def add_step(
        parent_key: str | None,
        child_key: str,
        child_mutations: tuple[str, ...],
        added: tuple[str, ...],
        kind: str,
        label: str,
        overrides: dict[int, str] | None,
        status: str = "planned",
    ) -> None:
        parent_mutations = () if parent_key is None else node_mutations[parent_key]
        _added, primers, needs_manual, step_warnings = _design_step(added, parent_mutations, inp, overrides)
        step_round = 0 if parent_key is None else node_round.get(parent_key, 0) + 1
        node_kind[child_key] = "target" if child_key in target_sets else kind
        node_mutations[child_key] = child_mutations
        node_label[child_key] = label
        node_status[child_key] = status
        node_round[child_key] = step_round
        if needs_manual:
            warnings.append(
                PlanWarning(
                    code="primer_design_failed",
                    message=f"primer design failed for step to {child_key}; manual design needed",
                    subject=child_key,
                )
            )
            warnings.extend(
                PlanWarning(code="primer_design_failed", message=w, subject=child_key) for w in step_warnings[1:]
            )
        steps.append(
            GraphStep(
                round_number=step_round,
                order_in_round=0,
                parent_key=parent_key,
                child_key=child_key,
                mutations_added=added,
                primers=primers,
                mode=inp.mode.value,
                status=status,
                needs_manual_design=needs_manual,
                notes="",
                warnings=step_warnings,
            )
        )

    # Documentation: list how every reused (achieved) construct is built from WT. These steps are
    # already done, so they carry status "achieved" and are not counted as open reactions.
    history_keys: set[str] = set()
    if inp.document_history and not root_set:
        history_parents: dict[str, tuple[frozenset[str], str]] = {root.key: (root_set, "root")}
        for construct in sorted(
            reuse_candidates.values(), key=lambda c: (len(c.variant.mutations), natural_sort_key(c.variant.key))
        ):
            variant = construct.variant
            parent_key = _pick_parent(variant.mutation_set, history_parents)
            parent_set = root_set if parent_key is None else history_parents[parent_key][0]
            add_step(
                parent_key,
                variant.key,
                variant.mutations,
                _sorted_mutations(variant.mutation_set - parent_set),
                kind="reuse",
                label=variant.label,
                overrides=None,
                status="achieved",
            )
            node_status[variant.key] = variant.status  # "verified" stays "verified"
            history_parents[variant.key] = (variant.mutation_set, "reuse")
            history_keys.add(variant.key)

    # Build shared intermediates in order (each from its best available parent).
    for key, subset in shared:
        relevant = [overrides_for[tkey] for tkey, tset in unsolved.items() if subset <= tset]
        merged_overrides: dict[int, str] = {}
        conflicting = False
        for overrides in relevant:
            for position, codon in (overrides or {}).items():
                if position in merged_overrides and merged_overrides[position] != codon:
                    conflicting = True
                merged_overrides[position] = codon
        if conflicting:
            continue
        parent_key = _pick_parent(subset, available_parents)
        parent_set = root_set if parent_key is None else available_parents[parent_key][0]
        added = _sorted_mutations(set(subset) - set(parent_set))
        add_step(
            parent_key,
            key,
            _sorted_mutations(subset),
            added,
            kind="intermediate",
            label=key,
            overrides=merged_overrides or None,
        )
        available_parents[key] = (subset, "intermediate")

    # Build each unsolved target.
    for key, _target, tset in targets:
        if key in satisfied:
            continue
        overrides = overrides_for[key]
        parent_key = _pick_parent(tset, available_parents)
        parent_set = root_set if parent_key is None else available_parents[parent_key][0]
        added_all = _sorted_mutations(set(tset) - set(parent_set))
        parent_muts = () if parent_key is None else node_mutations[parent_key]
        groups = _primer_groups(added_all, parent_muts, inp, overrides)
        if len(groups) > 1 and any(len(g) > 1 for g in groups):
            warnings.append(
                PlanWarning(
                    code="close_mutations_merged",
                    message=f"close mutations in {key} were merged into {len(groups)} primer group(s)",
                    subject=key,
                )
            )
        batch_size = max(1, inp.max_primer_groups_per_step)
        batches = [groups[i : i + batch_size] for i in range(0, len(groups), batch_size)]
        current_parent = parent_key
        current_set = set(parent_set)
        for index, batch in enumerate(batches):
            batch_added = _sorted_mutations([m for g in batch for m in g])
            is_last = index == len(batches) - 1
            if is_last:
                child_key = key
                child_mutations = _sorted_mutations(tset)
                child_label = target_labels[key]
                kind = "target"
            else:
                child_set = current_set | set(batch_added)
                child_key = _target_key(_sorted_mutations(child_set))
                child_mutations = _sorted_mutations(child_set)
                child_label = child_key
                kind = "intermediate"
            add_step(
                current_parent,
                child_key,
                child_mutations,
                batch_added,
                kind=kind,
                label=child_label,
                overrides=overrides,
            )
            available_parents[child_key] = (frozenset(child_mutations), node_kind[child_key])
            current_parent = child_key
            current_set = set(child_mutations)

    # A shared intermediate is only worth a reaction if something is built from it. When every target ends up
    # starting from a reused construct, the intermediate has no child: drop it (and anything only it fed).
    while True:
        used_parents = {s.parent_key for s in steps if s.parent_key is not None}
        orphans = [
            s
            for s in steps
            if s.status == "planned"
            and s.child_key not in target_sets
            and s.child_key not in reuse_candidates
            and s.child_key not in used_parents
        ]
        if not orphans:
            break
        for orphan in orphans:
            steps.remove(orphan)
            for table in (node_kind, node_mutations, node_label, node_status, node_round):
                table.pop(orphan.child_key, None)

    # Targets that were satisfied by reuse still need nodes.
    reuse_records: dict[str, tuple[str, set[str]]] = {}
    for key, _target, tset in targets:
        if key not in satisfied or key in root_satisfied:
            continue
        match = next(c.variant for c in reuse_candidates.values() if c.variant.mutation_set == tset)
        node_kind[match.key] = "target"
        node_mutations.setdefault(match.key, match.mutations)
        node_label[match.key] = target_labels[key]
        node_status[match.key] = match.status
        node_round.setdefault(match.key, 0)
        source, used = reuse_records.get(match.key, (reuse_candidates[match.key].origin, set()))
        used.add(key)
        reuse_records[match.key] = (source, used)

    # Reuse records for constructs used as parents or satisfying targets.
    for step in steps:
        if step.parent_key is not None and step.parent_key in reuse_candidates:
            construct = reuse_candidates[step.parent_key]
            source, used = reuse_records.get(step.parent_key, (construct.origin, set()))
            used.add(step.child_key)
            reuse_records[step.parent_key] = (source, used)

    reuse = tuple(
        ReuseRecord(
            construct_key=key,
            source=source,
            reused_by=_sorted_mutations(used),
            reactions_saved=len(used),
            projects=reuse_candidates[key].projects if key in reuse_candidates else (),
        )
        for key, (source, used) in sorted(reuse_records.items(), key=lambda item: natural_sort_key(item[0]))
    )

    # Order steps within rounds deterministically.
    ordered_steps: list[GraphStep] = []
    rounds_map: dict[int, list[GraphStep]] = {}
    for step in steps:
        rounds_map.setdefault(step.round_number, []).append(step)
    for round_number in sorted(rounds_map):
        group = sorted(rounds_map[round_number], key=lambda s: natural_sort_key(s.child_key))
        for order, step in enumerate(group):
            ordered_steps.append(
                GraphStep(
                    round_number=step.round_number,
                    order_in_round=order,
                    parent_key=step.parent_key,
                    child_key=step.child_key,
                    mutations_added=step.mutations_added,
                    primers=step.primers,
                    mode=step.mode,
                    status=step.status,
                    needs_manual_design=step.needs_manual_design,
                    notes=step.notes,
                    warnings=step.warnings,
                )
            )
    rounds = tuple(
        GraphRound(
            round_number=round_number,
            step_keys=tuple(s.child_key for s in ordered_steps if s.round_number == round_number),
        )
        for round_number in sorted(rounds_map)
    )

    # Emit a node for every key referenced by steps, reuse records, and targets.
    referenced: set[str] = set(node_kind) | {root.key}
    for step in ordered_steps:
        if step.parent_key is not None:
            referenced.add(step.parent_key)
        referenced.add(step.child_key)
    for key, _target, _tset in targets:
        referenced.add(key)
        for construct in reuse_candidates.values():
            if construct.variant.mutation_set == _tset:
                referenced.add(construct.variant.key)
    for key in list(node_kind):
        if key == root.key:
            node_kind[key] = "target" if (root.key and key in target_sets) else "root"
        elif key in target_sets:
            node_kind[key] = "target"
    nodes = tuple(
        GraphNode(
            node_id=key,
            kind=node_kind[key],
            label=node_label.get(key, key),
            mutations=node_mutations.get(key, ()),
            round_number=node_round.get(key, 0),
            status=node_status.get(key, "planned"),
        )
        for key in sorted(referenced, key=natural_sort_key)
    )
    target_ref_list = [
        VariantRef(
            key=key,
            label=target_labels[key],
            mutations=_sorted_mutations(tset),
            status="achieved" if key in satisfied else "planned",
            source=("root" if key in root_satisfied else "reuse") if key in satisfied else "planned",
        )
        for key, _target, tset in targets
    ]
    if wt_targets:
        target_ref_list.insert(
            0, VariantRef(key="", label=target_labels[""], mutations=(), status="achieved", source="root")
        )
    target_refs = tuple(target_ref_list)
    # Only open steps count as work still to do; rounds are measured from the achieved constructs.
    open_steps = [s for s in ordered_steps if s.status != "achieved"]
    open_round: dict[str, int] = {}
    for step in open_steps:
        open_round[step.child_key] = 0 if step.parent_key is None else open_round.get(step.parent_key, 0) + 1
    estimated_rounds = max(open_round.values(), default=0)
    return PlanGraph(
        root=root,
        nodes=nodes,
        steps=tuple(ordered_steps),
        rounds=rounds,
        targets=target_refs,
        reuse=reuse,
        warnings=tuple(warnings),
        estimated_reactions=len(open_steps),
        estimated_rounds=estimated_rounds,
        label_prefix=inp.label_prefix,
        settings=inp.primer_settings,
        excluded_reuse=inp.excluded_reuse,
        base_plasmid_name=inp.base_plasmid.name,
        target_cds_name=inp.target_cds.name,
    )
