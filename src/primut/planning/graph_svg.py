"""
Pure layered DAG layout and SVG renderer for plan graphs.

:func:`layout` places nodes in columns by round and returns hit boxes plus
edges; :func:`render_svg` draws the graph with shape + line style + text label
cues (never colour alone); :func:`hit_test` maps a point to the node under it
(for the interactive detail-page graph). No Qt, no database.
"""

from __future__ import annotations

import html
import math
from dataclasses import dataclass
from typing import Protocol

from primut.core.mutation import natural_sort_key
from primut.planning.model import GraphNode, PlanGraph

#: Column width and row height of the layered layout.
COL_WIDTH = 200
ROW_HEIGHT = 90
NODE_WIDTH = 160
NODE_HEIGHT = 60
MARGIN = 20
#: Maximum characters of an edge's mutation label before elision.
LABEL_LIMIT = 24

#: Frame colour per node status (planned grey, achieved/verified green, failed red,
#: partial orange, skipped dark grey).
STATUS_COLOURS: dict[str, str] = {
    "planned": "#9ca3af",
    "achieved": "#22c55e",
    "verified": "#22c55e",
    "failed": "#ef4444",
    "partial": "#f97316",
    "skipped": "#4b5563",
}


def status_colour(status: str) -> str:
    """Return the frame colour for a node status (planned grey when unknown)."""
    return STATUS_COLOURS.get(status, STATUS_COLOURS["planned"])


_KIND_ORDER = {"root": 0, "reuse": 1, "intermediate": 2, "target": 3}


class PaletteProtocol(Protocol):
    """Structural type for a colour palette (mirrors ``gui.theme.ColorPalette``)."""

    bg: str
    bg_secondary: str
    fg: str
    fg_secondary: str
    accent: str
    border: str
    success: str
    warning: str
    error: str
    modified: str


@dataclass(frozen=True)
class NodeBox:
    """The layout box of one graph node."""

    node_id: str
    x: float
    y: float
    width: float
    height: float
    kind: str
    label: str
    status: str = "planned"
    projects: tuple[str, ...] = ()
    existing: bool = False


@dataclass(frozen=True)
class GraphLayout:
    """Positions of all nodes and the edges between them."""

    width: int
    height: int
    nodes: tuple[NodeBox, ...] = ()
    edges: tuple[tuple[str, str, str], ...] = ()


def _elide(text: str, limit: int = LABEL_LIMIT) -> str:
    """Shorten ``text`` to ``limit`` characters with an ellipsis."""
    return text if len(text) <= limit else text[: limit - 1] + "…"


def _ordered_columns(graph: PlanGraph) -> dict[int, list[GraphNode]]:
    """
    Order nodes within each round to reduce edge crossings (barycenter heuristic).

    Nodes in round ``r > 0`` are sorted by the mean row position of their
    parents in round ``r - 1``; source nodes (round 0, e.g. reuse constructs)
    are then sorted by the mean row of the nodes they lead to. Two sweeps make
    the ordering stable for typical plan graphs. Ties break on kind then label.
    """
    columns: dict[int, list[GraphNode]] = {}
    for node in graph.nodes:
        columns.setdefault(node.round_number, []).append(node)
    for round_number in columns:
        columns[round_number] = sorted(
            columns[round_number],
            key=lambda n: (_KIND_ORDER.get(n.kind, 9), natural_sort_key(n.label), natural_sort_key(n.node_id)),
        )
    parent_map: dict[str, str] = {}
    children_map: dict[str, list[str]] = {}
    for step in graph.steps:
        parent = step.parent_key if step.parent_key is not None else graph.root.key
        parent_map[step.child_key] = parent
        children_map.setdefault(parent, []).append(step.child_key)

    def rows(round_number: int) -> dict[str, int]:
        return {node.node_id: index for index, node in enumerate(columns.get(round_number, []))}

    def _parent_barycentre(node: GraphNode, previous_rows: dict[str, int]) -> float:
        """Return the row of the node's parent (or past the last row when unknown)."""
        parent = parent_map.get(node.node_id)
        if parent is None:
            return float(len(previous_rows) + 1)
        return float(previous_rows.get(parent, len(previous_rows) + 1))

    rounds_sorted = sorted(columns)
    for _sweep in range(2):
        for round_number in rounds_sorted:
            if round_number <= 0:
                continue
            current_rows = rows(round_number - 1)
            columns[round_number] = sorted(
                columns[round_number],
                key=lambda n: (
                    _parent_barycentre(n, current_rows),
                    _KIND_ORDER.get(n.kind, 9),
                    natural_sort_key(n.label),
                    natural_sort_key(n.node_id),
                ),
            )
        if 0 in columns:
            next_rows = rows(1) if 1 in columns else {}
            columns[0] = sorted(
                columns[0],
                key=lambda n: (
                    sum(next_rows.get(child, len(next_rows) + 1) for child in children_map.get(n.node_id, []))
                    / max(len(children_map.get(n.node_id, [])), 1)
                    if children_map.get(n.node_id)
                    else len(next_rows) + 1,
                    _KIND_ORDER.get(n.kind, 9),
                    natural_sort_key(n.label),
                    natural_sort_key(n.node_id),
                ),
            )
    return columns


def layout(graph: PlanGraph) -> GraphLayout:
    """
    Lay out the plan graph by round, ordering nodes to avoid crossing arrows.

    :param graph: the plan graph.
    :return: the :class:`GraphLayout` (node boxes and edges).
    """
    columns = _ordered_columns(graph)
    max_round = max(columns, default=0)
    projects = {record.construct_key: record.projects for record in graph.reuse}
    boxes: list[NodeBox] = []
    max_rows = 0
    for round_number in sorted(columns):
        nodes = columns[round_number]
        max_rows = max(max_rows, len(nodes))
        for row, node in enumerate(nodes):
            boxes.append(
                NodeBox(
                    node_id=node.node_id,
                    x=float(MARGIN + round_number * COL_WIDTH),
                    y=float(MARGIN + row * ROW_HEIGHT),
                    width=float(NODE_WIDTH),
                    height=float(NODE_HEIGHT),
                    kind=node.kind,
                    label=node.label,
                    status=node.status,
                    projects=projects.get(node.node_id, ()),
                    existing=node.kind == "reuse" or node.node_id in projects,
                )
            )
    edges: list[tuple[str, str, str]] = []
    for step in graph.steps:
        parent = step.parent_key if step.parent_key is not None else graph.root.key
        label = _elide(", ".join(step.mutations_added))
        edges.append((parent, step.child_key, label))
    width = int(MARGIN * 2 + (max_round + 1) * COL_WIDTH)
    height = int(MARGIN * 2 + max(max_rows, 1) * ROW_HEIGHT)
    return GraphLayout(width=width, height=height, nodes=tuple(boxes), edges=tuple(edges))


def _esc(text: str) -> str:
    """Escape a string for safe inclusion in an SVG text node."""
    return html.escape(text, quote=True)


def _style(fill: str, stroke: str, stroke_width: float = 1.5, dash: str | None = None) -> str:
    """Build an SVG presentation-attribute string."""
    parts = [f'fill="{fill}"', f'stroke="{stroke}"', f'stroke-width="{stroke_width}"']
    if dash:
        parts.append(f'stroke-dasharray="{dash}"')
    return " ".join(parts)


def _svg_open(width: int, height: int, bg: str) -> str:
    """Open an SVG document with a fixed viewBox and a background rectangle."""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" role="img">'
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="{bg}"/>'
    )


def _rect(x: float, y: float, w: float, h: float, fill: str, stroke: str, *, rx: float = 0.0, style: str = "") -> str:
    """An SVG rectangle."""
    rx_attr = f' rx="{rx}"' if rx else ""
    return f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}"{rx_attr} {style}/>'


def _line(x1: float, y1: float, x2: float, y2: float, stroke: str, width: float = 1.5, dash: str | None = None) -> str:
    """An SVG line."""
    dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
    return (
        f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
        f'stroke="{stroke}" stroke-width="{width}"{dash_attr}/>'
    )


def _arrowhead(x1: float, y1: float, x2: float, y2: float, stroke: str, size: float = 7.0) -> str:
    """A small triangular arrowhead at the end of a line, pointing from (x1, y1) to (x2, y2)."""
    angle = math.degrees(math.atan2(y2 - y1, x2 - x1))
    return (
        f'<polygon points="{x2:.1f},{y2:.1f} {x2 - size:.1f},{y2 - size / 2:.1f} '
        f'{x2 - size:.1f},{y2 + size / 2:.1f}" fill="{stroke}" '
        f'transform="rotate({angle:.1f} {x2:.1f} {y2:.1f})"/>'
    )


def _text(
    x: float, y: float, text: str, fill: str, size: float = 11.0, anchor: str = "middle", weight: str = "normal"
) -> str:
    """An SVG text node."""
    weight_attr = f' font-weight="{weight}"' if weight != "normal" else ""
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size:.1f}" fill="{fill}" '
        f'text-anchor="{anchor}"{weight_attr} font-family="sans-serif">{_esc(text)}</text>'
    )


def _existing_overlay(box: NodeBox, palette: PaletteProtocol) -> str:
    """A translucent green tint marking a construct that already exists (built earlier, maybe in another project)."""
    return (
        f'<rect x="{box.x:.1f}" y="{box.y:.1f}" width="{box.width:.1f}" height="{box.height:.1f}" '
        f'fill="{palette.success}" fill-opacity="0.18"/>'
    )


def _existing_text(box: NodeBox, palette: PaletteProtocol, *, bold: bool = False) -> str:
    """The label of an existing construct with an "existing · project" caption below it."""
    caption = "existing · " + (", ".join(box.projects) if box.projects else "databank")
    label = _text(
        box.x + box.width / 2,
        box.y + box.height / 2 - 2,
        box.label,
        palette.fg,
        weight="bold" if bold else "normal",
    )
    note = _text(box.x + box.width / 2, box.y + box.height / 2 + 14, _elide(caption, 26), palette.success, size=9.5)
    return label + note


def _node_svg(box: NodeBox, palette: PaletteProtocol) -> str:
    """Render one node: kind-specific shape/line cue plus a status-coloured frame."""
    fill = palette.bg_secondary
    label_y = box.y + box.height / 2 + 4
    status_stroke = status_colour(box.status)
    if box.kind == "root":
        rect = _rect(
            box.x,
            box.y,
            box.width,
            box.height,
            fill,
            palette.accent,
            rx=12.0,
            style=_style(fill, palette.accent, 2.0),
        )
        text = _text(box.x + box.width / 2, label_y, box.label, palette.fg, weight="bold")
        return rect + text
    if box.kind == "reuse":
        outer = _rect(
            box.x,
            box.y,
            box.width,
            box.height,
            fill,
            status_stroke,
            style=_style(fill, status_stroke, 1.5, "6 3"),
        )
        inner = _rect(
            box.x + 4,
            box.y + 4,
            box.width - 8,
            box.height - 8,
            "none",
            status_stroke,
            rx=4.0,
            style=_style("none", status_stroke, 1.0),
        )
        return outer + _existing_overlay(box, palette) + inner + _existing_text(box, palette)
    if box.kind == "target":
        rect = _rect(box.x, box.y, box.width, box.height, fill, status_stroke, style=_style(fill, status_stroke, 2.5))
        if box.existing:
            return rect + _existing_overlay(box, palette) + _existing_text(box, palette, bold=True)
        text = _text(box.x + box.width / 2, label_y, box.label, palette.fg, weight="bold")
        return rect + text
    rect = _rect(box.x, box.y, box.width, box.height, fill, status_stroke, style=_style(fill, status_stroke, 1.5))
    text = _rect_text(box, label_y, box.label, palette.fg)
    return rect + text


def _rect_text(box: NodeBox, label_y: float, label: str, fill: str) -> str:
    """Render the centred node label text."""
    return _text(box.x + box.width / 2, label_y, label, fill)


def _legend(palette: PaletteProtocol, height: int) -> str:
    """A small text legend naming the node kinds and the manual cue."""
    items = ("root", "reuse (existing, green)", "intermediate", "target", "manual")
    parts = [_text(MARGIN, height - 8, "Legend: " + " · ".join(items), palette.fg_secondary, size=10.0, anchor="start")]
    return "".join(parts)


def render_svg(graph: PlanGraph, graph_layout: GraphLayout, palette: PaletteProtocol) -> str:
    """
    Render the laid-out graph to an SVG document.

    :param graph: the plan graph (for manual-step flags).
    :param graph_layout: the layout from :func:`layout`.
    :param palette: the colour palette.
    :return: the SVG markup string.
    """
    boxes = {b.node_id: b for b in graph_layout.nodes}
    manual_children = {s.child_key for s in graph.steps if s.needs_manual_design}
    parts: list[str] = [_svg_open(graph_layout.width, graph_layout.height, palette.bg)]
    for parent, child, label in graph_layout.edges:
        p = boxes.get(parent)
        c = boxes.get(child)
        if p is None or c is None:
            continue
        x1, y1 = p.x + p.width, p.y + p.height / 2
        x2, y2 = c.x, c.y + c.height / 2
        manual = child in manual_children
        dash = "5 3" if manual else None
        colour = palette.warning if manual else palette.border
        parts.append(_line(x1, y1, x2, y2, colour, 1.5, dash))
        parts.append(_arrowhead(x1, y1, x2, y2, colour))
        mid_x, mid_y = (x1 + x2) / 2, (y1 + y2) / 2 - 4
        edge_text = f"{label} (manual)" if manual else label
        parts.append(_text(mid_x, mid_y, edge_text, palette.fg_secondary, size=9.5))
    for box in graph_layout.nodes:
        parts.append(_node_svg(box, palette))
    parts.append(_legend(palette, graph_layout.height))
    parts.append("</svg>")
    return "".join(parts)


def graph_svg(graph: PlanGraph, palette: PaletteProtocol) -> str:
    """
    Lay out and render the plan graph in one call.

    :param graph: the plan graph.
    :param palette: the colour palette.
    :return: the SVG markup string.
    """
    return render_svg(graph, layout(graph), palette)


def hit_test(graph_layout: GraphLayout, x: float, y: float) -> str | None:
    """
    Return the id of the node whose box contains ``(x, y)``, or ``None``.

    :param graph_layout: the layout from :func:`layout`.
    :param x: the x coordinate.
    :param y: the y coordinate.
    :return: the node id or ``None``.
    """
    for box in graph_layout.nodes:
        if box.x <= x <= box.x + box.width and box.y <= y <= box.y + box.height:
            return box.node_id
    return None
