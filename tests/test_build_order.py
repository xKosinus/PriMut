"""Tests for primut.core.build_order."""

from __future__ import annotations

from primut.core.build_order import BuildOrderPlanner


class TestBuildOrder:
    def test_single_variant(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B"]],
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            skip_databank=True,
        )
        protocol = planner.plan()
        assert protocol.reaction_count == 1
        assert len(protocol.rounds) == 1
        assert protocol.rounds[0].round_number == 1

    def test_shared_mutation_reuse(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}, {"mutations": ["C2D"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B", "C2D"], ["A1B"]],
            max_mutations_per_step=2,
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            skip_databank=True,
        )
        protocol = planner.plan()
        # Both variants share A1B, so the single-mutation variant reuses the
        # shared construct instead of building its own.
        assert protocol.reaction_count == 2
        labels = {v.label for v in protocol.final_variants}
        # The two targets map to two distinct final constructs (one shared).
        assert len(labels) == 2

    def test_no_shared_mutations(self) -> None:
        # Two targets that share no mutation must each be built independently
        # from the wild type — no intermediate is shared between them.
        primer_sets = [{"mutations": ["A1B"]}, {"mutations": ["C2D"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B"], ["C2D"]],
            max_mutations_per_step=1,
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            skip_databank=True,
        )
        protocol = planner.plan()
        # Each single-mutation target is one independent reaction.
        assert protocol.reaction_count == 2
        # Both steps parent off the wild type (no shared intermediate).
        parents = {step.parent_variant for round_ in protocol.rounds for step in round_.steps}
        assert parents == {"wildtype"}

    def test_empty_variant_list(self) -> None:
        planner = BuildOrderPlanner(
            variant_input=[],
            variant_prefix="P-",
            primer_sets=[],
            skip_databank=True,
        )
        protocol = planner.plan()
        assert protocol.reaction_count == 0
        assert protocol.is_empty

    def test_databank_reuse(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}, {"mutations": ["C2D"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B", "C2D"], ["A1B"]],
            max_mutations_per_step=1,
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            existing_databank={"3FCR-4M-01": "A1B"},
            skip_databank=False,
        )
        protocol = planner.plan()
        # The A1B target is already in the databank, so it is recorded as existing.
        assert len(protocol.existing_variants) == 1
        # Only the C2D step needs to be planned.
        assert protocol.reaction_count == 1
        # The new step uses the existing variant as its parent.
        step = protocol.rounds[0].steps[0]
        assert step.parent_variant == "3FCR-4M-01"

    def test_skip_databank(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}, {"mutations": ["C2D"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B"]],
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            existing_databank={"3FCR-4M-01": "A1B"},
            skip_databank=True,
        )
        protocol = planner.plan()
        # skip_databank means the existing variant is ignored.
        assert protocol.reaction_count == 1

    def test_all_in_databank(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B"]],
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            existing_databank={"3FCR-4M-01": "A1B"},
        )
        protocol = planner.plan()
        assert protocol.reaction_count == 0
        assert protocol.is_empty

    def test_colony_mode(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B"]],
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            skip_databank=True,
            mode="colony_based",
        )
        protocol = planner.plan()
        assert protocol.mode == "colony_based"

    def test_protocol_serialisable(self) -> None:
        primer_sets = [{"mutations": ["A1B"]}, {"mutations": ["C2D"]}]
        planner = BuildOrderPlanner(
            variant_input=[["A1B", "C2D"], ["A1B"]],
            variant_prefix="3FCR-4M-",
            primer_sets=primer_sets,
            skip_databank=True,
        )
        protocol = planner.plan()
        data = protocol.to_dict()
        assert "rounds" in data
        json_str = protocol.to_json()
        assert "rounds" in json_str
