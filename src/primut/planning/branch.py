"""
Pure branch algorithm: plan a new campaign rooted at an existing construct.

Pure: no Qt, no database, no file I/O.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from primut.planning.model import (
    AvailableConstruct,
    CDSRef,
    PlanGraph,
    PlannerInput,
    PlasmidRef,
    PrimerSettings,
    TargetVariant,
    VariantRef,
)
from primut.planning.planner import plan
from primut.protocol_model import ProtocolMode

__all__ = ["BranchInput", "branch"]


@dataclass(frozen=True)
class BranchInput:
    """Everything pure branch needs."""

    plasmid: PlasmidRef
    cds: CDSRef
    fork: VariantRef
    targets: tuple[TargetVariant, ...]
    available: tuple[AvailableConstruct, ...] = ()
    settings: PrimerSettings = field(default_factory=PrimerSettings)
    max_primer_groups_per_step: int = 1
    mode: ProtocolMode = ProtocolMode.STANDARD
    label_prefix: str = ""


def branch(inp: BranchInput) -> PlanGraph:
    """
    Plan a new graph rooted at the fork construct.

    :param inp: the branch input.
    :return: the planned :class:`PlanGraph`.
    :raises ValueError: if a target does not contain the fork's mutations.
    """
    fork_set = frozenset(inp.fork.mutations)
    for target in inp.targets:
        if not fork_set <= frozenset(target.mutations):
            msg = f"target {', '.join(target.mutations)} does not contain the fork mutations"
            raise ValueError(msg)
    return plan(
        PlannerInput(
            base_plasmid=inp.plasmid,
            target_cds=inp.cds,
            targets=inp.targets,
            available_constructs=inp.available,
            primer_settings=inp.settings,
            max_primer_groups_per_step=inp.max_primer_groups_per_step,
            mode=inp.mode,
            reuse=True,
            label_prefix=inp.label_prefix,
            root=inp.fork,
        )
    )
