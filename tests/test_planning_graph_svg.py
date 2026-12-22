"""Tests for the pure graph layout and SVG renderer."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class _Palette:
    bg: str = "#111"
    bg_secondary: str = "#222"
    fg: str = "#fff"
    fg_secondary: str = "#ccc"
    accent: str = "#39f"
    border: str = "#555"
    success: str = "#2a2"
    warning: str = "#cc2"
    error: str = "#c33"
    modified: str = "#f80"


def _graph(**kwargs):
    from primut.planning.model import (
        GraphNode,
        GraphRound,
        GraphStep,
        PlanGraph,
        VariantRef,
    )

    root = VariantRef("", "WT", (), "achieved", "root")
    target = VariantRef("K2N", "K2N", ("K2N",), "planned", "planned")
    second = VariantRef("K2N,M4G", "K2N,M4G", ("K2N", "M4G"), "planned", "planned")
    steps = kwargs.pop(
        "steps",
        (
            GraphStep(1, 0, None, "K2N", ("K2N",)),
            GraphStep(2, 0, "K2N", "K2N,M4G", ("M4G",)),
        ),
    )
    nodes = kwargs.pop(
        "nodes",
        (
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode("K2N", "intermediate", "K2N", ("K2N",), 1, "planned"),
            GraphNode("K2N,M4G", "target", "K2N,M4G", ("K2N", "M4G"), 2, "planned"),
        ),
    )
    return PlanGraph(
        root=root,
        nodes=nodes,
        steps=steps,
        rounds=(
            GraphRound(1, tuple(s.child_key for s in steps if s.round_number == 1)),
            GraphRound(2, tuple(s.child_key for s in steps if s.round_number == 2)),
        ),
        targets=(target, second),
        estimated_reactions=len(steps),
        estimated_rounds=max((s.round_number for s in steps), default=0),
        **kwargs,
    )


def test_layout_columns_by_round() -> None:
    from primut.planning.graph_svg import layout

    result = layout(_graph())
    boxes = {b.node_id: b for b in result.nodes}
    assert set(boxes) == {"", "K2N", "K2N,M4G"}
    assert len(result.nodes) == 3
    assert boxes[""].x < boxes["K2N"].x < boxes["K2N,M4G"].x
    assert result.width > boxes["K2N,M4G"].x
    for parent, child, label in result.edges:
        assert parent in boxes
        assert child in boxes
        assert label


def test_render_svg_contains_labels_legend_and_cues() -> None:
    from primut.planning.graph_svg import graph_svg, layout

    graph = _graph()
    svg = graph_svg(graph, _Palette())
    assert svg.startswith("<svg")
    assert svg.endswith("</svg>")
    for node in graph.nodes:
        assert node.label in svg
    assert "legend" in svg.lower() or ("root" in svg.lower() and "target" in svg.lower())
    # root rounded rect cue
    assert "rx=" in svg
    # needs-manual edge dashed
    from primut.planning.model import GraphNode, GraphStep, PlanGraph, VariantRef

    manual_step = GraphStep(1, 0, None, "K2N", ("K2N",), needs_manual_design=True)
    manual_graph = PlanGraph(
        root=VariantRef("", "WT", (), "achieved", "root"),
        nodes=(
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode("K2N", "target", "K2N", ("K2N",), 1, "planned"),
        ),
        steps=(manual_step,),
        rounds=(),
        targets=(VariantRef("K2N", "K2N", ("K2N",), "planned", "planned"),),
    )
    manual_svg = graph_svg(manual_graph, _Palette())
    assert "manual" in manual_svg
    assert "stroke-dasharray" in manual_svg
    # long mutation list elided
    long_label = ",".join(f"A{i}G" for i in range(1, 12))
    long_graph = PlanGraph(
        root=VariantRef("", "WT", (), "achieved", "root"),
        nodes=(
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode(long_label, "target", long_label, tuple(long_label.split(",")), 1, "planned"),
        ),
        steps=(GraphStep(1, 0, None, long_label, tuple(long_label.split(","))),),
        rounds=(),
        targets=(VariantRef(long_label, long_label, tuple(long_label.split(",")), "planned", "planned"),),
    )
    long_svg = graph_svg(long_graph, _Palette())
    assert "…" in long_svg
    assert layout(long_graph) is not None


def test_reuse_node_has_dashed_cue() -> None:
    from primut.planning.graph_svg import graph_svg
    from primut.planning.model import GraphNode, GraphStep, PlanGraph, VariantRef

    graph = PlanGraph(
        root=VariantRef("", "WT", (), "achieved", "root"),
        nodes=(
            GraphNode("", "root", "WT", (), 0, "achieved"),
            GraphNode("K2N", "reuse", "K2N", ("K2N",), 0, "achieved"),
            GraphNode("K2N,M4G", "target", "K2N,M4G", ("K2N", "M4G"), 1, "planned"),
        ),
        steps=(GraphStep(1, 0, "K2N", "K2N,M4G", ("M4G",)),),
        rounds=(),
        targets=(VariantRef("K2N,M4G", "K2N,M4G", ("K2N", "M4G"), "planned", "planned"),),
    )
    svg = graph_svg(graph, _Palette())
    assert "reuse" in svg.lower()
    assert "stroke-dasharray" in svg


def test_hit_test() -> None:
    from primut.planning.graph_svg import hit_test, layout

    result = layout(_graph())
    box = result.nodes[0]
    assert hit_test(result, box.x + box.width / 2, box.y + box.height / 2) == box.node_id
    assert hit_test(result, -50.0, -50.0) is None


def test_node_frame_colour_follows_status() -> None:
    from primut.planning.graph_svg import STATUS_COLOURS, graph_svg, layout
    from primut.planning.model import GraphNode, GraphStep, PlanGraph, VariantRef

    def make(status: str) -> PlanGraph:
        return PlanGraph(
            root=VariantRef("", "WT", (), "achieved", "root"),
            nodes=(GraphNode("V1", "target", "V1", ("K2N",), 1, status),),
            steps=(GraphStep(1, 0, None, "V1", ("K2N",)),),
            rounds=(),
            targets=(VariantRef("V1", "V1", ("K2N",), status, "planned"),),
        )

    expected = {
        "planned": STATUS_COLOURS["planned"],
        "achieved": STATUS_COLOURS["achieved"],
        "verified": STATUS_COLOURS["achieved"],
        "failed": STATUS_COLOURS["failed"],
        "partial": STATUS_COLOURS["partial"],
        "skipped": STATUS_COLOURS["skipped"],
    }
    for status, colour in expected.items():
        graph = make(status)
        assert layout(graph).nodes[0].status == status
        svg = graph_svg(graph, _Palette())
        assert f'stroke="{colour}"' in svg, (status, colour)
    assert STATUS_COLOURS["planned"] != STATUS_COLOURS["achieved"] != STATUS_COLOURS["failed"]
    assert STATUS_COLOURS["skipped"] != STATUS_COLOURS["planned"]


def test_layout_orders_nodes_to_avoid_crossing_edges() -> None:
    from primut.planning.graph_svg import layout
    from primut.planning.model import GraphNode, GraphStep, PlanGraph, VariantRef

    # Two parents in round 0 (reuse nodes) with deliberately inverted label order:
    # sorted by label, "A-parent" would sit above "B-parent", while its child
    # "B-child" precedes "A-child" alphabetically -> edges would cross.
    root = VariantRef("", "WT", (), "achieved", "root")
    nodes = (
        GraphNode("", "root", "WT", (), 0, "achieved"),
        GraphNode("P1", "reuse", "A-parent", ("K2N",), 0, "achieved"),
        GraphNode("P2", "reuse", "B-parent", ("M4G",), 0, "achieved"),
        GraphNode("P1,M4G", "target", "B-child", ("K2N", "M4G"), 1, "planned"),
        GraphNode("P2,R5A", "target", "A-child", ("M4G", "R5A"), 1, "planned"),
    )
    steps = (
        GraphStep(1, 0, "P1", "P1,M4G", ("M4G",)),
        GraphStep(1, 1, "P2", "P2,R5A", ("R5A",)),
    )
    graph = PlanGraph(
        root=root,
        nodes=nodes,
        steps=steps,
        rounds=(),
        targets=(
            VariantRef("P1,M4G", "B-child", ("K2N", "M4G"), "planned", "planned"),
            VariantRef("P2,R5A", "A-child", ("M4G", "R5A"), "planned", "planned"),
        ),
    )
    result = layout(graph)
    boxes = {b.node_id: b for b in result.nodes}
    crossings = 0
    edges = result.edges
    for i in range(len(edges)):
        p1, c1, _ = edges[i]
        for j in range(i + 1, len(edges)):
            p2, c2, _ = edges[j]
            if p1 == p2 or c1 == c2:
                continue
            dy_p = boxes[p1].y - boxes[p2].y
            dy_c = boxes[c1].y - boxes[c2].y
            if dy_p * dy_c < 0:
                crossings += 1
    assert crossings == 0, [(e, boxes[e[0]].y, boxes[e[1]].y) for e in edges]
