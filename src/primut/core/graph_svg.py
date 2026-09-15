"""
Pure-stdlib SVG generation for PriMut's design and assembly strategy diagrams.

The selection page renders three small graphs that explain how PriMut works:

* **Primer design** — a single-target overlap-extension (Q5 SDM) primer pair.
* **Build order** — how intermediate variants are reused to reach every target
  with the fewest reactions.
* **SLiCE assembly** — fragments joined end-to-end by overlapping primers
  (linear and circular assemblies).

Everything is plain string construction over a small data model, so the module
has no I/O and no GUI dependency and is trivially unit-testable. The diagrams
always pair a shape, a line style, and a text label — never colour alone — so
they remain legible under the colourblind-safe palettes.
"""

from __future__ import annotations

import html
import math
from collections.abc import Sequence
from typing import Protocol


class PaletteProtocol(Protocol):
    """Structural type for a colour palette (any object exposing these attrs)."""

    bg: str
    fg: str
    accent: str
    success: str
    warning: str
    modified: str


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


def _svg_close() -> str:
    """Close an SVG document."""
    return "</svg>"


def _rect(
    x: float, y: float, w: float, h: float, fill: str, stroke: str, rx: float = 6, dash: str | None = None
) -> str:
    """A rounded rectangle node."""
    return (
        f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" {_style(fill, stroke, dash=dash)}/>'
    )


def _line(x1: float, y1: float, x2: float, y2: float, stroke: str, width: float = 1.5, dash: str | None = None) -> str:
    """A straight connector line (no arrowhead)."""
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" {_style(stroke, stroke, width, dash)}/>'


def _path(d: str, stroke: str, width: float = 1.5, fill: str = "none", dash: str | None = None) -> str:
    """A stroked path (used for arrow connectors)."""
    return f'<path d="{d}" {_style(fill, stroke, width, dash)}/>'


def _arrow(x1: float, y1: float, x2: float, y2: float, stroke: str, dash: str | None = None) -> str:
    """A directed connector with a filled arrowhead."""
    return _path(f"M {x1:.1f} {y1:.1f} L {x2:.1f} {y2:.1f}", stroke, dash=dash) + _arrowhead(x1, y1, x2, y2, stroke)


def _arrowhead(x1: float, y1: float, x2: float, y2: float, stroke: str, size: float = 7.0) -> str:
    """Compute a filled triangular arrowhead pointing from (x1, y1) to (x2, y2)."""
    length = math.hypot(x2 - x1, y2 - y1)
    if length == 0:
        return ""
    ux, uy = (x2 - x1) / length, (y2 - y1) / length
    px, py = -uy, ux
    tip_x, tip_y = x2 - ux * size, y2 - uy * size
    base_x, base_y = tip_x, tip_y
    left_x, left_y = base_x + px * size * 0.5, base_y + py * size * 0.5
    right_x, right_y = base_x - px * size * 0.5, base_y - py * size * 0.5
    return (
        f'<polygon points="{left_x:.1f},{left_y:.1f} {right_x:.1f},{right_y:.1f} {x2:.1f},{y2:.1f}" '
        f'fill="{stroke}" stroke="none"/>'
    )


def _text(
    x: float, y: float, text: str, fill: str, size: float = 11.0, anchor: str = "middle", weight: str = "normal"
) -> str:
    """A text node with an optional weight."""
    weight_attr = f' font-weight="{weight}"' if weight != "normal" else ""
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size:.1f}" fill="{fill}" '
        f'text-anchor="{anchor}"{weight_attr} font-family="sans-serif">{_esc(text)}</text>'
    )


def _node(
    x: float,
    y: float,
    label: str,
    fill: str,
    stroke: str,
    fg: str,
    w: float = 118.0,
    h: float = 34.0,
    dash: str | None = None,
) -> str:
    """A labelled rounded-rectangle node with a centred text label."""
    return _rect(x, y, w, h, fill, stroke, dash=dash) + _text(x + w / 2, y + h / 2 + 4, label, fill=fg, weight="normal")


def _title(x: float, y: float, text: str, fill: str, size: float = 13.0) -> str:
    """A bold diagram title."""
    return _text(x, y, text, size=size, fill=fill, anchor="start", weight="bold")


def _legend(
    items: Sequence[tuple[str, str]],
    x: float,
    y: float,
    fg: str,
    palette: PaletteProtocol,
    swatch_w: float = 14.0,
    swatch_h: float = 12.0,
) -> str:
    """
    A horizontal legend: a coloured swatch followed by a text label.

    :param items: ``(palette_attr, label)`` pairs, where ``palette_attr`` is the
        name of a colour attribute on ``palette``.
    :param x: the left x-coordinate of the first swatch.
    :param y: the top y-coordinate of the swatches.
    :param fg: the label text colour.
    :param palette: the palette object the swatch colours are read from.
    :param swatch_w: the swatch width.
    :param swatch_h: the swatch height.
    :return: the SVG markup for the legend.
    """
    parts: list[str] = []
    cursor = x
    for attr, label in items:
        swatch_fill = getattr(palette, attr, fg)
        parts.append(_rect(cursor, y, swatch_w, swatch_h, swatch_fill, swatch_fill, rx=2))
        parts.append(_text(cursor + swatch_w + 6, y + swatch_h - 1.5, label, size=10.0, fill=fg, anchor="start"))
        cursor += swatch_w + 8 + 7.5 * len(label) + 18
    return "".join(parts)


# ---------------------------------------------------------------------------
# Primer design (single-target overlap extension)
# ---------------------------------------------------------------------------


def primer_design_svg(palette: PaletteProtocol) -> str:
    """
    Render the primer-design (overlap extension) strategy as SVG.

    The diagram shows a target gene with an internal mutation site, and a
    forward and a reverse primer that anneal across the site with a short
    overlapping region. Labels make the roles explicit so no information is
    carried by colour alone.

    :param palette: a :class:`~primut.gui.theme.ColorPalette`-like object
        exposing ``bg``/``fg``/``accent``/``success``/``warning``/``modified``
        attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg = p.bg
    fg = p.fg
    accent = p.accent
    gene_fill = p.success
    mut_fill = p.modified
    width = 460
    height = 250

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 24, "Primer design — overlap extension (Q5 SDM)", fg, size=13.5))

    # Target gene (double-stranded)
    gx, gy, gw, gh = 60, 96, 340, 26
    out.append(_rect(gx, gy, gw, gh, gene_fill, gene_fill, rx=4))
    out.append(_text(gx + gw / 2, gy + gh / 2 + 4, "target gene (WT template)", size=11.5, fill=fg, weight="bold"))

    # Mutation site marker (diamond) at the centre of the gene
    cx, cy = gx + gw / 2, gy + gh / 2
    points = f"{cx},{cy - 16} {cx + 11},{cy} {cx},{cy + 16} {cx - 11},{cy}"
    diamond = f'<polygon points="{points}" fill="{mut_fill}" stroke="{fg}" stroke-width="1.2"/>'
    out.append(diamond)
    out.append(_text(cx, cy - 22, "mutation site", size=10.0, fill=fg))

    # Forward primer (top) and reverse primer (bottom), flanking the mutation
    fp_x, fp_y, fp_w = gx + 40, 60, 96
    out.append(_rect(fp_x, fp_y, fp_w, 14, accent, accent, rx=3))
    out.append(_text(fp_x + fp_w / 2, fp_y - 8, "forward primer", size=10.5, fill=fg))
    out.append(_arrow(fp_x + 14, fp_y + 14, cx - 14, gy - 2, accent))

    rp_x, rp_y, rp_w = gx + gw - 40 - 96, gy + gh + 12, 96
    out.append(_rect(rp_x, rp_y, rp_w, 14, accent, accent, rx=3))
    out.append(_text(rp_x + rp_w / 2, rp_y + 26, "reverse primer", size=10.5, fill=fg))
    out.append(_arrow(rp_x + rp_w - 14, rp_y, cx + 14, gy + gh + 2, accent))

    # Overlap region bracket under the mutation
    bracket = (
        f"M {cx - 26} {gy + gh + 40} L {cx - 26} {gy + gh + 34} L {cx + 26} {gy + gh + 34} L {cx + 26} {gy + gh + 40}"
    )
    out.append(
        _path(
            bracket,
            p.warning,
            1.5,
        )
    )
    out.append(_text(cx, gy + gh + 56, "short overlapping extension", size=10.0, fill=fg))

    out.append(_legend([("success", "gene"), ("modified", "mutation"), ("accent", "primer")], 60, height - 18, fg, p))
    out.append(_svg_close())
    return "".join(out)


# ---------------------------------------------------------------------------
# Build order (intermediate-variant reuse)
# ---------------------------------------------------------------------------


def build_order_svg(palette: PaletteProtocol) -> str:
    """
    Render the build-order (variant-reuse) strategy as SVG.

    A starting variant branches into a shared intermediate, which is then
    extended into multiple final targets. The shared intermediate is drawn with
    a dashed border to signal that it is built once and reused, while final
    targets are solid — so the reuse relationship is clear without colour.

    :param palette: a palette-like object exposing the colour attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg = p.bg
    fg = p.fg
    start_fill = p.success
    inter_fill = p.modified
    target_fill = p.accent
    width = 460
    height = 270

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 24, "Build order — reuse intermediates", fg, size=13.5))

    # Nodes
    start = (40, 150)
    inter = (180, 100)
    target_a = (340, 60)
    target_b = (340, 150)
    target_c = (340, 230)

    nw, nh = 96, 34
    out.append(_node(start[0], start[1], "WT / start", start_fill, start_fill, fg))
    out.append(_node(inter[0], inter[1], "intermediate", inter_fill, inter_fill, fg, dash="6 3"))
    out.append(_node(target_a[0], target_a[1], "target A", target_fill, target_fill, fg))
    out.append(_node(target_b[0], target_b[1], "target B", target_fill, target_fill, fg))
    out.append(_node(target_c[0], target_c[1], "target C", target_fill, target_fill, fg))

    # Connectors (arrows)
    out.append(_arrow(start[0] + nw, start[1] + nh / 2, inter[0], inter[1] + nh / 2, fg))
    out.append(_arrow(inter[0] + nw, inter[1] + nh * 0.25, target_a[0], target_a[1] + nh / 2, fg))
    out.append(_arrow(inter[0] + nw, inter[1] + nh / 2, target_b[0], target_b[1] + nh / 2, fg))
    out.append(_arrow(inter[0] + nw, inter[1] + nh * 0.75, target_c[0], target_c[1] + nh / 2, fg))

    # Reuse annotation
    out.append(_text(inter[0] + nw / 2, inter[1] + nh + 16, "built once, reused", size=10.0, fill=fg))
    out.append(_legend([("success", "start"), ("modified", "shared"), ("accent", "final")], 60, height - 18, fg, p))
    out.append(_svg_close())
    return "".join(out)


# ---------------------------------------------------------------------------
# SLiCE assembly (fragment joining)
# ---------------------------------------------------------------------------


def slice_svg(palette: PaletteProtocol) -> str:
    """
    Render the SLiCE assembly strategy as SVG.

    Fragments are drawn as adjacent blocks that join end-to-end through short
    overlaps; a circular assembly is shown as a ring of joined fragments.
    Overlaps are hatched and labelled so the join is legible without colour.

    :param palette: a palette-like object exposing the colour attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg = p.bg
    fg = p.fg
    frag_fill = p.accent
    overlap_fill = p.warning
    width = 460
    height = 270

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 24, "SLiCE assembly — join fragments", fg, size=13.5))

    # Linear assembly: three fragments with overlaps between them.
    y = 96
    fh = 34
    fx = 40
    fw = 92
    gap = 10
    overlap_w = 18
    for i in range(3):
        x = fx + i * (fw + gap)
        out.append(_rect(x, y, fw, fh, frag_fill, frag_fill, rx=4))
        out.append(_text(x + fw / 2, y + fh / 2 + 4, f"frag {i + 1}", size=10.5, fill=fg))
        if i < 2:
            ox = x + fw - overlap_w / 2
            out.append(_rect(ox, y - 4, overlap_w, fh + 8, overlap_fill, overlap_fill, rx=2))
            out.append(_text(ox + overlap_w / 2, y - 10, "overlap", size=9.5, fill=fg))

    # Circular assembly ring
    ring_cx, ring_cy, ring_r = 110, 200, 40
    out.append(_title(16, 150, "circular", fg, size=11.0))
    ring = (
        f'<circle cx="{ring_cx:.1f}" cy="{ring_cy:.1f}" r="{ring_r:.1f}" '
        f'fill="none" stroke="{frag_fill}" stroke-width="10"/>'
    )
    out.append(ring)
    # Overlap markers on the ring (four junctions)
    for k in range(4):
        angle = math.radians(45 + k * 90)
        jx = ring_cx + ring_r * math.cos(angle)
        jy = ring_cy + ring_r * math.sin(angle)
        out.append(
            f'<circle cx="{jx:.1f}" cy="{jy:.1f}" r="6" fill="{overlap_fill}" stroke="{fg}" stroke-width="1.2"/>'
        )
    out.append(_text(ring_cx, ring_cy + 4, "ring", size=10.0, fill=fg))

    # Right-side explanatory caption
    cap_x = 250
    out.append(_text(cap_x, 185, "Fragments join end-to-end through short", size=10.5, fill=fg, anchor="start"))
    out.append(_text(cap_x, 202, "overlapping primers (SLiCE / In-Fusion).", size=10.5, fill=fg, anchor="start"))
    out.append(_text(cap_x, 219, "Circular plasmids are a closed ring of", size=10.5, fill=fg, anchor="start"))
    out.append(_text(cap_x, 236, "joined fragments with no ends.", size=10.5, fill=fg, anchor="start"))

    out.append(_legend([("accent", "fragment"), ("warning", "overlap")], 40, height - 18, fg, p))
    out.append(_svg_close())
    return "".join(out)
