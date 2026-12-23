"""Tests for the pure planning-layer dataclasses."""

from __future__ import annotations


def test_variant_ref_canonical_and_mutation_set() -> None:
    from primut.planning.model import VariantRef

    ref = VariantRef("k", "pET-V1", ("A1G", "L2P"), "planned", "planned")
    assert ref.canonical == "A1G,L2P"
    assert ref.mutation_set == frozenset({"A1G", "L2P"})


def test_primer_settings_defaults_match_spec() -> None:
    from primut.planning.model import PrimerSettings

    s = PrimerSettings()
    assert s.min_length == 30
    assert s.min_extension == 15
    assert s.max_length == 45
    assert s.target_tm == 68.0
    assert s.min_tm == 55.0
    assert s.max_tm_diff == 3.0
    assert s.merge_distance_nt == 21
    assert s.max_nt_changes == 6
    assert s.gc_optimal == (40.0, 60.0)
    assert s.gc_acceptable == (60.0, 70.0)
    assert s.primer_pairs_per_reaction == 1
    assert s.codon_table == "standard"


def test_plan_graph_to_dict_from_dict_round_trip() -> None:
    from primut.planning.model import (
        CDSRef,
        GraphNode,
        GraphRound,
        GraphStep,
        PlanGraph,
        PlasmidRef,
        PrimerPair,
        PrimerSettings,
        ReuseRecord,
        VariantRef,
    )

    root = VariantRef("", "WT", (), "achieved", "root")
    target = VariantRef("K2N", "K2N", ("K2N",), "planned", "planned")
    pair = PrimerPair(
        forward="ATGC",
        reverse="GCAT",
        forward_tm=60.0,
        reverse_tm=60.5,
        forward_gc=50.0,
        reverse_gc=50.0,
        mutations=("K2N",),
        binding_start=0,
        binding_end=4,
        overlap_start=1,
        overlap_end=3,
        warnings=("w",),
        manual=False,
    )
    cds = CDSRef("gfp", 0, 9, 1, 2)
    plasmid = PlasmidRef("p", "pET", "ATGAAATAG", "circular", 1, "abc")
    graph = PlanGraph(
        root=root,
        nodes=(
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode("K2N", "target", "K2N", ("K2N",), 1, "planned"),
        ),
        steps=(
            GraphStep(
                round_number=1,
                order_in_round=0,
                parent_key=None,
                child_key="K2N",
                mutations_added=("K2N",),
                primers=(pair,),
                mode="standard",
                status="planned",
                needs_manual_design=False,
                notes="",
                warnings=("w",),
            ),
        ),
        rounds=(GraphRound(1, ("K2N",)),),
        targets=(target,),
        reuse=(ReuseRecord("old", "databank", ("K2N",), 1),),
        warnings=(),
        estimated_reactions=1,
        estimated_rounds=1,
        label_prefix="P-",
        settings=PrimerSettings(),
        excluded_reuse=("old",),
    )
    data = graph.to_dict()
    # JSON-compatible payload.
    import json

    encoded = json.dumps(data)
    decoded = json.loads(encoded)
    restored = PlanGraph.from_dict(decoded)
    assert restored == graph
    # Context fields of the input are not part of the graph.
    assert cds.name == "gfp"
    assert plasmid.name == "pET"


def test_primer_pair_per_primer_mutations_round_trip() -> None:
    from primut.planning.model import PrimerPair

    pair = PrimerPair("A", "T", 60.0, 60.0, 50.0, 50.0, ("H153F", "G160D"), 0, 1, 0, 1)
    assert pair.covered_mutations("fwd") == ("H153F", "G160D")  # legacy fallback
    pair = PrimerPair(
        "A", "T", 60.0, 60.0, 50.0, 50.0, ("H153F", "G160D"), 0, 1, 0, 1,
        overlap_tm=61.5, forward_mutations=("G160D",), reverse_mutations=("H153F",),
    )  # fmt: skip
    again = PrimerPair.from_dict(pair.to_dict())
    assert again == pair
    assert again.covered_mutations("fwd") == ("G160D",)
    assert again.covered_mutations("rev") == ("H153F",)
