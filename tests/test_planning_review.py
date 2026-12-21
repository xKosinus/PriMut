"""Tests for the pure review summary."""

from __future__ import annotations

FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTATGCGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _graph():
    from primut.planning.model import AvailableConstruct, PlannerInput, PlasmidRef, TargetVariant, VariantRef
    from primut.planning.planner import plan

    plasmid = PlasmidRef("p", "pET", PLASMID_SEQ, "linear", 1, "hash")
    from primut.planning.model import CDSRef

    cds = CDSRef("gfp", 30, 30 + len(CDS), 1, 2)
    k2n = VariantRef("K2N", "K2N", ("K2N",), "achieved", "databank")
    inp = PlannerInput(
        base_plasmid=plasmid,
        target_cds=cds,
        targets=(TargetVariant("", ("K2N", "M4G")),),
        available_constructs=(AvailableConstruct(k2n, "databank"),),
    )
    return plan(inp)


def test_summarise_matches_graph() -> None:
    from primut.planning.review import summarise

    graph = _graph()
    summary = summarise(graph)
    assert summary.estimated_reactions == graph.estimated_reactions
    assert summary.estimated_rounds == graph.estimated_rounds
    assert len(summary.rows) == len(graph.steps)
    assert summary.manual_steps == 0
    assert summary.primer_count == sum(len(s.primers) for s in graph.steps)


def test_summarise_inputs_and_reuse() -> None:
    from primut.planning.review import summarise

    graph = _graph()
    summary = summarise(graph)
    assert summary.inputs["base_plasmid"] == "pET"
    assert summary.inputs["target_cds"] == "gfp"
    assert summary.inputs["targets"] == "1"
    assert summary.inputs["mode"] == "standard"
    assert summary.inputs["primer_pairs_per_step"] == "1"
    assert summary.inputs["codon_table"] == "standard"
    assert summary.reuse and summary.reuse[0].reactions_saved >= 1


def test_summarise_manual_step() -> None:
    from primut.planning.model import GraphNode, GraphStep, PlanGraph, VariantRef
    from primut.planning.review import summarise

    graph = PlanGraph(
        root=VariantRef("", "WT", (), "achieved", "root"),
        nodes=(
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode("K2N", "target", "K2N", ("K2N",), 1, "planned"),
        ),
        steps=(
            GraphStep(1, 0, None, "K2N", ("K2N",), needs_manual_design=True, warnings=("primer design failed: x",)),
        ),
        rounds=(),
        targets=(VariantRef("K2N", "K2N", ("K2N",), "planned", "planned"),),
    )
    summary = summarise(graph)
    assert summary.manual_steps == 1
    assert summary.rows[0].primers == "manual"
    assert "manual" in summary.rows[0].warning.lower() or summary.rows[0].warning
