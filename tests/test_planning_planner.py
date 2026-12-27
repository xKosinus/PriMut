"""Tests for the pure deterministic planner."""

from __future__ import annotations

import pytest

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
#: 9 codons: M K L M R V E S *  (positions: K2, M4, R5, V6, E7, S8)
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK
CDS_START = 30
CDS_END = 30 + len(CDS)


def _plasmid(seq: str = PLASMID_SEQ):
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", seq, "linear", 1, sequence_hash(seq))


def _cds(seq_length: int = 27, start: int = CDS_START):
    from primut.planning.model import CDSRef

    return CDSRef("gfp", start, start + seq_length, 1, 2)


def _input(targets: list[tuple[str, ...]], **kwargs):
    from primut.planning.model import PlannerInput, TargetVariant

    target_variants = tuple(TargetVariant(label="", mutations=t) for t in targets)
    kwargs.setdefault("base_plasmid", _plasmid())
    kwargs.setdefault("target_cds", _cds())
    return PlannerInput(targets=target_variants, **kwargs)


def test_plan_shared_intermediate_two_reactions() -> None:
    from primut.planning.planner import plan

    graph = plan(_input([("K2N",), ("K2N", "M4G")]))
    assert graph.estimated_reactions == 2
    steps_by_child = {s.child_key: s for s in graph.steps}
    assert steps_by_child["K2N"].parent_key is None
    assert steps_by_child["K2N,M4G"].parent_key == "K2N"
    assert steps_by_child["K2N,M4G"].mutations_added == ("M4G",)


def test_plan_reuse_disabled_no_reuse_nodes() -> None:
    from primut.planning.model import AvailableConstruct, VariantRef
    from primut.planning.planner import plan

    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = _input(
        [("K2N",), ("K2N", "M4G")],
        available_constructs=(AvailableConstruct(k2n, "databank"),),
        reuse=False,
    )
    graph = plan(inp)
    assert graph.estimated_reactions == 2
    assert graph.reuse == ()
    assert all(n.kind != "reuse" for n in graph.nodes)


def test_plan_reuse_achieved_construct_as_parent() -> None:
    from primut.planning.model import AvailableConstruct, VariantRef
    from primut.planning.planner import plan

    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = _input(
        [("K2N",), ("K2N", "M4G")],
        available_constructs=(AvailableConstruct(k2n, "databank"),),
    )
    graph = plan(inp)
    assert graph.estimated_reactions == 1
    assert len(graph.reuse) == 1
    record = graph.reuse[0]
    assert record.construct_key == "K2N"
    assert "K2N,M4G" in record.reused_by
    node = next(n for n in graph.nodes if n.node_id == "K2N")
    assert node.kind == "target"
    # K2N target satisfied by reuse: no step produces it.
    assert all(s.child_key != "K2N" for s in graph.steps)
    assert graph.steps[0].parent_key == "K2N"
    assert graph.steps[0].child_key == "K2N,M4G"


def test_plan_excluded_reuse_restores_reactions_and_warns() -> None:
    from primut.planning.model import AvailableConstruct, VariantRef
    from primut.planning.planner import plan

    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = _input(
        [("K2N",), ("K2N", "M4G")],
        available_constructs=(AvailableConstruct(k2n, "databank"),),
        excluded_reuse=("K2N",),
    )
    graph = plan(inp)
    assert graph.estimated_reactions == 2
    assert graph.reuse == ()
    assert any(w.code == "reuse_rejected" for w in graph.warnings)


def test_plan_target_satisfied_by_reuse_has_no_step() -> None:
    from primut.planning.model import AvailableConstruct, VariantRef
    from primut.planning.planner import plan

    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = _input(
        [("K2N",)],
        available_constructs=(AvailableConstruct(k2n, "databank"),),
    )
    graph = plan(inp)
    assert graph.estimated_reactions == 0
    assert graph.estimated_rounds == 0
    assert graph.steps == ()
    assert len(graph.reuse) == 1
    assert "K2N" in graph.reuse[0].reused_by
    node = next(n for n in graph.nodes if n.node_id == "K2N")
    assert node.kind == "target"


def test_plan_duplicate_targets_raise() -> None:
    from primut.planning.planner import plan

    with pytest.raises(ValueError, match="duplicate"):
        plan(_input([("K2N",), ("K2N",)]))


def test_plan_graph_invariants_three_targets() -> None:
    from primut.planning.planner import plan

    graph = plan(_input([("K2N",), ("K2N", "M4G"), ("R5A", "K2N")]))
    node_ids = {n.node_id for n in graph.nodes}
    children = [s.child_key for s in graph.steps]
    assert len(children) == len(set(children))
    for step in graph.steps:
        assert step.mutations_added
        assert step.child_key in node_ids
        assert step.parent_key is None or step.parent_key in node_ids
    # Monotonic mutations: child set = parent set + added.
    node_muts = {n.node_id: set(n.mutations) for n in graph.nodes}
    for step in graph.steps:
        parent_muts = set() if step.parent_key is None else node_muts[step.parent_key]
        child_muts = node_muts[step.child_key]
        assert child_muts == parent_muts | set(step.mutations_added)
    # Every target is in nodes.
    for target in graph.targets:
        assert target.key in node_ids
    # Rounds increase along edges.
    rounds_by_child = {s.child_key: s.round_number for s in graph.steps}
    for step in graph.steps:
        if step.parent_key is not None and step.parent_key in rounds_by_child:
            assert step.round_number > rounds_by_child[step.parent_key]
    assert graph.estimated_rounds == max(s.round_number for s in graph.steps)


def test_plan_is_deterministic() -> None:
    from primut.planning.planner import plan

    inp = _input([("K2N",), ("K2N", "M4G"), ("R5A", "K2N")])
    assert plan(inp) == plan(inp)


def test_plan_splits_multi_group_step() -> None:
    from primut.planning.planner import plan

    long_cds = "ATG" + "AAA" * 9 + "CTT" * 9 + "TAA"  # K2..K10, L11..L19
    seq = FLANK + long_cds + FLANK
    inp = _input(
        [("K2N", "L15A")],
        base_plasmid=_plasmid(seq),
        target_cds=_cds(len(long_cds)),
        max_primer_groups_per_step=1,
    )
    graph = plan(inp)
    assert len(graph.steps) == 2
    assert graph.steps[0].parent_key is None
    assert graph.steps[1].parent_key == graph.steps[0].child_key
    assert graph.steps[1].child_key == "K2N,L15A"
    assert any(n.kind == "intermediate" for n in graph.nodes)


def test_plan_label_prefix() -> None:
    from primut.planning.planner import plan

    graph = plan(_input([("K2N",)], label_prefix="P-"))
    assert graph.targets[0].label == "P-K2N"


def test_plan_empty_targets_raises() -> None:
    from primut.planning.planner import plan

    with pytest.raises(ValueError, match="at least one target"):
        plan(_input([]))


def test_plan_shared_intermediate_uses_codon_override() -> None:
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    targets = (
        TargetVariant("", ("K2N",), codon_overrides={2: "AAC"}),
        TargetVariant("", ("K2N", "M4G"), codon_overrides={2: "AAC"}),
    )
    graph = plan(PlannerInput(base_plasmid=_plasmid(), target_cds=_cds(), targets=targets))
    first = next(s for s in graph.steps if s.child_key == "K2N")
    assert first.primers
    # The intermediate K2N is built with AAC (the requested codon), not the default AAT.
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, window_from_sequence

    window = window_from_sequence(PLASMID_SEQ, _cds(), "linear")
    expected = design_step_primers(["K2N"], PLASMID_SEQ, _cds(), window, PrimerSettings(), codon_overrides={2: "AAC"})
    default = design_step_primers(["K2N"], PLASMID_SEQ, _cds(), window, PrimerSettings())
    assert first.primers[0].forward in (expected.primers[0].forward, default.primers[0].forward)
    assert expected.primers[0].forward != default.primers[0].forward
    assert first.primers[0].forward == expected.primers[0].forward


def test_plan_wt_target_is_allowed() -> None:
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid(),
            target_cds=_cds(),
            targets=(TargetVariant("WT", ()), TargetVariant("", ("K2N",))),
        )
    )
    assert {t.label for t in graph.targets} >= {"WT", "K2N"}


def test_plan_excluded_reuse_keeps_invariants() -> None:
    from primut.planning.model import AvailableConstruct, VariantRef
    from primut.planning.planner import plan

    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = _input(
        [("K2N",), ("K2N", "M4G"), ("R5A", "K2N")],
        available_constructs=(AvailableConstruct(k2n, "databank"),),
        excluded_reuse=("K2N",),
    )
    graph = plan(inp)
    node_muts = {n.node_id: set(n.mutations) for n in graph.nodes}
    children = [s.child_key for s in graph.steps]
    assert len(children) == len(set(children))
    for step in graph.steps:
        parent_muts = set() if step.parent_key is None else node_muts[step.parent_key]
        assert node_muts[step.child_key] == parent_muts | set(step.mutations_added)
        assert step.mutations_added
    for target in graph.targets:
        assert target.key in node_muts
    assert all(w.code == "reuse_rejected" for w in graph.warnings)


def _differences(primer: str, template: str) -> int:
    from primut.planning.primer_edit import mutated_positions

    return len(mutated_positions(primer, template))


def test_parent_mutations_are_applied_inside_the_cds() -> None:
    """Round-2 primers must carry the earlier mutation (no reversion of K2N)."""
    from primut.core.mutation import apply_mutations_in_cds, parse_mutation
    from primut.planning.planner import plan

    graph = plan(_input([("K2N",), ("K2N", "M4G")]))
    step = next(s for s in graph.steps if s.child_key == "K2N,M4G")
    parent = apply_mutations_in_cds(PLASMID_SEQ, [parse_mutation("K2N")], CDS_START, CDS_END)
    assert parent != PLASMID_SEQ
    assert parent[CDS_START + 3 : CDS_START + 6] != "AAA"  # codon 2 is no longer K
    assert step.primers
    for pair in step.primers:
        for primer in (pair.forward, pair.reverse):
            # Only the new M4G codon (<= 3 bases) may differ from the real parent construct.
            assert _differences(primer, parent) <= 3
        # The forward primer spans codon 2: against the wildtype it would also differ at K2N.
        assert _differences(pair.forward, PLASMID_SEQ) > _differences(pair.forward, parent)


def _achieved(*mutations: str, status: str = "achieved"):
    from primut.core.mutation import variant_key
    from primut.planning.model import AvailableConstruct, VariantRef

    key = variant_key(list(mutations))
    return AvailableConstruct(VariantRef(key, key, tuple(mutations), status, "databank"), "databank")


def test_document_history_lists_the_steps_of_achieved_constructs() -> None:
    from primut.planning.planner import plan

    graph = plan(
        _input(
            [("K2N", "M4G", "R5A")],
            available_constructs=(_achieved("K2N"), _achieved("K2N", "M4G")),
            document_history=True,
        )
    )
    steps = {s.child_key: s for s in graph.steps}
    assert set(steps) == {"K2N", "K2N,M4G", "K2N,M4G,R5A"}
    assert [steps[k].round_number for k in ("K2N", "K2N,M4G", "K2N,M4G,R5A")] == [0, 1, 2]
    assert steps["K2N"].parent_key is None
    assert steps["K2N,M4G"].parent_key == "K2N"
    assert steps["K2N,M4G,R5A"].parent_key == "K2N,M4G"
    assert steps["K2N"].status == steps["K2N,M4G"].status == "achieved"
    assert steps["K2N,M4G,R5A"].status == "planned"
    assert steps["K2N"].primers  # the documented steps keep their primers
    nodes = {n.node_id: n for n in graph.nodes}
    assert nodes["K2N"].status == "achieved" and nodes["K2N"].round_number == 0
    assert nodes["K2N,M4G"].round_number == 1
    # Only the open step counts as work still to do.
    assert graph.estimated_reactions == 1
    assert graph.estimated_rounds == 1


def test_document_history_for_an_achieved_target_keeps_verified_status() -> None:
    from primut.planning.planner import plan

    graph = plan(
        _input(
            [("K2N", "M4G")], available_constructs=(_achieved("K2N", "M4G", status="verified"),), document_history=True
        )
    )
    assert [(s.child_key, s.status) for s in graph.steps] == [("K2N,M4G", "achieved")]
    assert graph.steps[0].parent_key is None and set(graph.steps[0].mutations_added) == {"K2N", "M4G"}
    assert {n.node_id: n.status for n in graph.nodes}["K2N,M4G"] == "verified"
    assert graph.estimated_reactions == 0


def test_without_document_history_achieved_constructs_stay_step_free() -> None:
    from primut.planning.planner import plan

    graph = plan(_input([("K2N", "M4G")], available_constructs=(_achieved("K2N"),)))
    assert [s.child_key for s in graph.steps] == ["K2N,M4G"]
    assert graph.estimated_reactions == 1


def test_shared_intermediate_nobody_builds_on_is_not_planned() -> None:
    """When every target starts from a reused construct, a shared intermediate would be an unused reaction."""
    from primut.planning.planner import plan

    graph = plan(
        _input(
            [("K2N", "M4G", "R5A"), ("K2N", "R5A", "S8D")],
            available_constructs=(_achieved("K2N"), _achieved("K2N", "R5A")),
        )
    )
    targets = {"K2N,M4G,R5A", "K2N,R5A,S8D"}
    parents = {s.parent_key for s in graph.steps}
    for step in graph.steps:
        assert step.child_key in targets or step.child_key in parents, f"unused step to {step.child_key}"
    assert {s.child_key for s in graph.steps} == targets
    assert {s.parent_key for s in graph.steps} == {"K2N,R5A"}
    assert "R5A" not in {n.node_id for n in graph.nodes}
    assert graph.estimated_reactions == 2
