"""Tests for the pure branch algorithm."""

from __future__ import annotations

import pytest

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid():
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, sequence_hash(PLASMID_SEQ))


def _cds():
    from primut.planning.model import CDSRef

    return CDSRef("gfp", 30, 30 + len(CDS), 1, 2)


def _fork(mutations: tuple[str, ...]):
    from primut.core.mutation import variant_key
    from primut.planning.model import VariantRef

    return VariantRef(variant_key(list(mutations)), variant_key(list(mutations)), mutations, "achieved", "databank")


def test_branch_roots_at_fork() -> None:
    from primut.planning.branch import BranchInput, branch
    from primut.planning.model import TargetVariant

    inp = BranchInput(
        plasmid=_plasmid(),
        cds=_cds(),
        fork=_fork(("K2N",)),
        targets=(TargetVariant("", ("K2N", "M4G")),),
    )
    graph = branch(inp)
    assert graph.root.key == "K2N"
    assert graph.estimated_reactions == 1
    assert graph.steps[0].parent_key == "K2N"
    assert graph.steps[0].mutations_added == ("M4G",)


def test_branch_rejects_target_without_fork_mutations() -> None:
    from primut.planning.branch import BranchInput, branch
    from primut.planning.model import TargetVariant

    with pytest.raises(ValueError, match="fork"):
        branch(
            BranchInput(
                plasmid=_plasmid(),
                cds=_cds(),
                fork=_fork(("K2N",)),
                targets=(TargetVariant("", ("R5A",)),),
            )
        )


def test_branch_fork_equal_to_target_is_satisfied() -> None:
    from primut.planning.branch import BranchInput, branch
    from primut.planning.model import TargetVariant

    graph = branch(
        BranchInput(
            plasmid=_plasmid(),
            cds=_cds(),
            fork=_fork(("K2N",)),
            targets=(TargetVariant("", ("K2N",)),),
        )
    )
    assert graph.estimated_reactions == 0
    assert graph.steps == ()
    assert any(t.key == "K2N" for t in graph.targets)


def test_planner_accepts_target_equal_to_root() -> None:
    from primut.planning.model import PlannerInput, TargetVariant
    from primut.planning.planner import plan

    graph = plan(
        PlannerInput(
            base_plasmid=_plasmid(),
            target_cds=_cds(),
            targets=(TargetVariant("", ("K2N",)),),
            root=_fork(("K2N",)),
        )
    )
    assert graph.estimated_reactions == 0
    assert graph.steps == ()
    assert any(t.key == "K2N" and t.status == "achieved" for t in graph.targets)
