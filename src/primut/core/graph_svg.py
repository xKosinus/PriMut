"""
Pure-stdlib SVG generation for PriMut's design and assembly strategy diagrams.

The selection page renders three small graphs that explain how PriMut works:

* **Primer design** — a Kunkel-style overlap-extension (Q5 SDM): a double-
  stranded WT template with base-pair rungs, and forward/reverse primers whose
  5′ ends introduce the mutation and whose 3′ ends extend across the site.
* **Build order** — a directed acyclic graph (DAG) showing how a shared
  intermediate variant is built once and reused to reach every target with the
  fewest SDM reactions.
* **SLiCE / Gibson assembly** — the actual ligation operation: two fragments
  with complementary overlapping ends that anneal and are ligated, plus a
  circular (plasmid) ring assembly.

The diagrams use a consistent, publication-inspired molecular-biology style
(double-stranded DNA with Watson–Crick base-pair rungs, labelled primer bars
with 5′/3′ ends, extension arrows) so they are readable by a molecular-
biology student. Everything is plain string construction over a small data
model, so the module has no I/O and no GUI dependency and is trivially
unit-testable. The diagrams always pair a shape, a line style, and a text
label — never colour alone — so they remain legible under the colourblind-safe
palettes.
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
# Shared molecular primitives (consistent style across all three diagrams)
# ---------------------------------------------------------------------------

# Base-pair rungs use the standard Watson-Crick pairing. The two bases of a
# rung are always shown as text (A–T, G–C), so the sequence is legible without
# colour. This mirrors the convention in textbook / Wikipedia depictions of DNA.
_BASE_PAIRS = ("AT", "GC", "CG", "TA", "GC", "AT", "CG", "TA", "AT", "GC")


def _duplex(
    x: float,
    y: float,
    length: float,
    fg: str,
    strand_top: str,
    strand_bottom: str,
    rungs: int = 14,
    height: float = 22.0,
) -> str:
    """
    Draw a double-stranded DNA segment with base-pair rungs.

    Two horizontal strands (top 5'→3', bottom 3'→5') joined by vertical rungs
    labelled with Watson-Crick base pairs. This is the standard textbook /
    Wikipedia representation of a DNA fragment.

    :param x: left x-coordinate.
    :param y: top y-coordinate of the top strand.
    :param length: horizontal length of the fragment.
    :param fg: text/rung colour.
    :param strand_top: top strand colour.
    :param strand_bottom: bottom strand colour.
    :param rungs: number of base-pair rungs to draw.
    :param height: vertical gap between the two strands.
    :return: the SVG markup for the duplex.
    """
    top_y = y
    bot_y = y + height
    parts: list[str] = []
    parts.append(_line(x, top_y, x + length, top_y, strand_top, width=3.0))
    parts.append(_line(x, bot_y, x + length, bot_y, strand_bottom, width=3.0))
    # Direction labels at the left/right ends.
    parts.append(_text(x + 3, top_y - 6, "5′", size=9.0, fill=fg, anchor="start"))
    parts.append(_text(x + length - 3, top_y - 6, "3′", size=9.0, fill=fg, anchor="end"))
    parts.append(_text(x + 3, bot_y + 12, "3′", size=9.0, fill=fg, anchor="start"))
    parts.append(_text(x + length - 3, bot_y + 12, "5′", size=9.0, fill=fg, anchor="end"))
    margin = 10.0
    usable = length - 2 * margin
    for i in range(rungs):
        rx = x + margin + (usable * i / max(1, rungs - 1))
        parts.append(_line(rx, top_y, rx, bot_y, fg, width=1.0))
        pair = _BASE_PAIRS[i % len(_BASE_PAIRS)]
        mid_y = (top_y + bot_y) / 2
        parts.append(_text(rx - 3, mid_y + 3.5, pair[0], size=9.0, fill=fg, anchor="end"))
        parts.append(_text(rx + 3, mid_y + 3.5, pair[1], size=9.0, fill=fg, anchor="start"))
    return "".join(parts)


def _primer_bar(
    x: float,
    y: float,
    w: float,
    fill: str,
    fg: str,
    label: str,
    direction: str = "right",
) -> str:
    """
    Draw a labelled primer bar with an arrowhead indicating extension.

    :param x: left x-coordinate.
    :param y: top y-coordinate.
    :param w: bar width.
    :param fill: bar colour.
    :param fg: label text colour.
    :param label: the primer label (e.g. "Fwd").
    :param direction: ``"right"`` (extends →) or ``"left"`` (extends ←).
    :return: the SVG markup for the primer bar.
    """
    h = 12.0
    head = 8.0
    body_w = w - head
    if direction == "right":
        body_x, tip_points = x, (x + body_w, y, x + w, y + h / 2, x + body_w, y + h)
    else:
        body_x, tip_points = x + head, (x + head, y, x, y + h / 2, x + head, y + h)
    body = f'<rect x="{body_x:.1f}" y="{y:.1f}" width="{body_w:.1f}" height="{h:.1f}" fill="{fill}"/>'
    px1, py1, px2, py2, px3, py3 = tip_points
    tip = f'<polygon points="{px1:.1f},{py1:.1f} {px2:.1f},{py2:.1f} {px3:.1f},{py3:.1f}" fill="{fill}"/>'
    return body + tip + _text(x + w / 2, y + h / 2 + 3.5, label, size=10.0, fill=fg, anchor="middle")


# ---------------------------------------------------------------------------
# Primer design (overlap extension, Q5 SDM)
# ---------------------------------------------------------------------------


def primer_design_svg(palette: PaletteProtocol) -> str:
    """
    Render the primer-design (overlap extension, Q5 SDM) strategy as SVG.

    A double-stranded WT template is drawn with base-pair rungs. A forward and
    a reverse primer anneal across the mutation site; each primer's 5′ end
    carries the mutation, and the polymerase extends from the 3′ end across the
    overlap, copying the mutated template. This is the standard Kunkel-style
    overlap-extension SDM diagram.

    :param palette: a :class:`~primut.gui.theme.ColorPalette`-like object
        exposing ``bg``/``fg``/``accent``/``success``/``warning``/``modified``
        attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg, fg = p.bg, p.fg
    width, height = 520, 300

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 26, "Primer design — overlap-extension (Q5 SDM)", fg, size=15.0))
    subtitle = "WT template (duplex); the point mutation is introduced at the 5′ end of each primer"
    out.append(_text(16, 44, subtitle, size=10.0, fill=fg, anchor="start"))

    # Duplex template
    dx, dy, dlen = 40, 120, 440
    out.append(_duplex(dx, dy, dlen, fg, p.success, p.success, rungs=18))

    # Mutation site (diamond) centred on the template.
    cx, cy = dx + dlen / 2, dy + 11
    diamond_pts = f"{cx},{cy - 20} {cx + 12},{cy} {cx},{cy + 20} {cx - 12},{cy}"
    out.append(f'<polygon points="{diamond_pts}" fill="{p.modified}" stroke="{fg}" stroke-width="1.2"/>')
    out.append(_text(cx, cy - 28, "mutation site", size=10.5, fill=fg, weight="bold"))

    # Forward primer anneals to the bottom strand (drawn above), extends right.
    fwd_y = 70
    fwd_x = cx - 90
    out.append(_primer_bar(fwd_x, fwd_y, 150, p.accent, fg, "Fwd primer", direction="right"))
    out.append(_text(fwd_x + 2, fwd_y - 10, "5′ mut", size=9.0, fill=fg, anchor="start"))
    out.append(_text(fwd_x + 148, fwd_y - 10, "3′", size=9.0, fill=fg, anchor="end"))
    out.append(_arrow(fwd_x + 150, fwd_y + 6, cx + 90, dy - 2, p.accent))
    out.append(_text(fwd_x + 160, fwd_y + 10, "extension →", size=9.5, fill=fg, anchor="start"))

    # Reverse primer anneals to the top strand (drawn below), extends left.
    rev_y = dy + 44
    rev_x = cx - 60
    out.append(_primer_bar(rev_x, rev_y, 150, p.accent, fg, "Rev primer", direction="left"))
    out.append(_text(rev_x + 148, rev_y + 24, "5′ mut", size=9.0, fill=fg, anchor="end"))
    out.append(_text(rev_x + 2, rev_y + 24, "3′", size=9.0, fill=fg, anchor="start"))
    out.append(_arrow(rev_x, rev_y + 6, cx - 90, dy + 24, p.accent))
    out.append(_text(rev_x - 12, rev_y + 10, "← extension", size=9.5, fill=fg, anchor="end"))

    # Overlap annotation.
    overlap_note = "Primers overlap across the site; each 5′ end introduces the mutation."
    out.append(_text(cx, height - 34, overlap_note, size=9.5, fill=fg))
    primer_legend = [("success", "WT template"), ("modified", "mutation"), ("accent", "primer")]
    out.append(_legend(primer_legend, 40, height - 18, fg, p))
    out.append(_svg_close())
    return "".join(out)


# ---------------------------------------------------------------------------
# Build order (intermediate-variant reuse)
# ---------------------------------------------------------------------------


def build_order_svg(palette: PaletteProtocol) -> str:
    """
    Render the build-order (variant-reuse) strategy as SVG.

    A directed acyclic graph (DAG): the WT start variant is extended into a
    shared intermediate (dashed border = built once, reused), which is then
    extended into several final targets. Edges are labelled with the mutations
    added at each step, so the reuse relationship and the minimal-reaction
    strategy are explicit without colour.

    :param palette: a palette-like object exposing the colour attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg, fg = p.bg, p.fg
    width, height = 520, 320

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 26, "Build order — reuse intermediates (DAG)", fg, size=15.0))
    bo_subtitle = "Each arrow = one SDM reaction adding the labelled mutation(s); the dashed node is reused."
    out.append(_text(16, 44, bo_subtitle, size=9.5, fill=fg, anchor="start"))

    nw, nh = 104, 40
    start = (24, 150)
    inter = (196, 150)
    targets = [(380, 70, "Variant A"), (380, 150, "Variant B"), (380, 230, "Variant C")]

    # Start node
    out.append(_node(start[0], start[1], "WT (start)", p.success, p.success, fg, w=nw, h=nh))
    # Shared intermediate (dashed = reused)
    out.append(_node(inter[0], inter[1], "Intermediate", p.modified, p.modified, fg, w=nw, h=nh, dash="6 3"))
    out.append(_text(inter[0] + nw / 2, inter[1] - 10, "built once, reused ↓", size=9.0, fill=fg))
    # Final targets
    for tx, ty, label in targets:
        out.append(_node(tx, ty, label, p.accent, p.accent, fg, w=nw, h=nh))

    # Start → intermediate (adds mutations N123G + L58A)
    out.append(_arrow(start[0] + nw, start[1] + nh / 2, inter[0], inter[1] + nh / 2, fg))
    out.append(_text((start[0] + nw + inter[0]) / 2, start[1] + nh / 2 - 8, "N123G, L58A", size=8.5, fill=fg))

    # Intermediate → each target (adds one unique mutation each)
    extra = ["K2N", "R77C", "D99A"]
    for (tx, ty, _label), mut in zip(targets, extra, strict=True):
        out.append(_arrow(inter[0] + nw, inter[1] + nh / 2, tx, ty + nh / 2, fg))
        mid_x = (inter[0] + nw + tx) / 2
        mid_y = (inter[1] + ty + nh) / 2
        out.append(_text(mid_x, mid_y - 6, mut, size=8.5, fill=fg))

    out.append(_text(196, inter[1] + nh + 22, "shared backbone →", size=9.0, fill=fg, anchor="start"))
    out.append(_legend([("success", "start"), ("modified", "shared"), ("accent", "final")], 40, height - 18, fg, p))
    out.append(_svg_close())
    return "".join(out)


# ---------------------------------------------------------------------------
# SLiCE assembly (fragment joining)
# ---------------------------------------------------------------------------


def slice_svg(palette: PaletteProtocol) -> str:
    """
    Render the SLiCE / Gibson (In-Fusion) assembly strategy as SVG.

    Shows the operation a student recognises from the SLiCE and Gibson
    assembly papers: two double-stranded fragments whose ends are
    **complementary overlaps** (drawn as interlocking single-stranded overhangs),
    anneal and are ligated into a continuous product. A circular plasmid is
    shown as a closed ring of joined fragments. Overlaps are hatched and
    labelled so the join is legible without colour.

    :param palette: a palette-like object exposing the colour attributes.
    :return: the complete SVG document as a string.
    """
    p = palette
    bg, fg = p.bg, p.fg
    frag_fill = p.accent
    overlap_fill = p.warning
    width, height = 520, 340

    out = [_svg_open(width, height, bg)]
    out.append(_title(16, 26, "SLiCE / Gibson assembly — overlapping ligation", fg, size=15.0))
    slice_subtitle = "Fragment ends are complementary overlaps; they anneal and ligate into a continuous construct."
    out.append(_text(16, 44, slice_subtitle, size=9.5, fill=fg, anchor="start"))

    # --- Linear ligation: two duplex fragments with an interlocking overlap. ---
    y0 = 110
    gap_h = 20.0  # vertical distance between strands
    # Left fragment: spans x 40..210
    left_x, right_x = 40, 210
    # Right fragment: spans x 250..470, its left end overlaps the left fragment's right end.
    rx_start, rx_end = 250, 470
    overlap_start, overlap_end = 210, 250  # the 40px gap is bridged by the overlap overhangs.

    # Left fragment duplex (top strand 5'->3', bottom 3'->5')
    out.append(_line(left_x, y0, right_x, y0, frag_fill, width=3.0))
    out.append(_line(left_x, y0 + gap_h, right_x, y0 + gap_h, frag_fill, width=3.0))
    out.append(_text(left_x + 2, y0 - 6, "5′", size=9.0, fill=fg, anchor="start"))
    out.append(_text(left_x + 2, y0 + gap_h + 12, "3′", size=9.0, fill=fg, anchor="start"))
    for i in range(9):
        rx = left_x + 10 + i * 17
        if rx > right_x - 12:
            break
        out.append(_line(rx, y0, rx, y0 + gap_h, fg, width=1.0))
    out.append(_text((left_x + right_x) / 2, y0 + gap_h / 2 + 4, "Fragment 1", size=10.5, fill=fg))

    # Right fragment duplex
    out.append(_line(rx_start, y0, rx_end, y0, frag_fill, width=3.0))
    out.append(_line(rx_start, y0 + gap_h, rx_end, y0 + gap_h, frag_fill, width=3.0))
    out.append(_text(rx_end - 2, y0 - 6, "3′", size=9.0, fill=fg, anchor="end"))
    out.append(_text(rx_end - 2, y0 + gap_h + 12, "5′", size=9.0, fill=fg, anchor="end"))
    for i in range(11):
        rx = rx_start + 10 + i * 19
        if rx > rx_end - 12:
            break
        out.append(_line(rx, y0, rx, y0 + gap_h, fg, width=1.0))
    out.append(_text((rx_start + rx_end) / 2, y0 + gap_h / 2 + 4, "Fragment 2", size=10.5, fill=fg))

    # Overlap overhangs bridging the gap: top of left fragment's 3' overhang pairs
    # with bottom of right fragment's 5' overhang (and vice-versa) — the classic
    # Gibson/SLiCE complementary overlap. Drawn as two interlocking single strands.
    ov_top_y = y0 - 14
    ov_bot_y = y0 + gap_h + 14
    out.append(_line(right_x, y0, overlap_end, ov_top_y, overlap_fill, width=2.5))
    out.append(_line(overlap_end, ov_bot_y, rx_start, y0 + gap_h, overlap_fill, width=2.5))
    # Hatch the overlap region.
    ov_rect_x = overlap_start
    ov_rect_y = ov_top_y
    ov_rect_w = overlap_end - overlap_start + 2
    ov_rect_h = ov_bot_y - ov_top_y + 2
    out.append(
        f'<rect x="{ov_rect_x:.1f}" y="{ov_rect_y:.1f}" width="{ov_rect_w:.1f}" '
        f'height="{ov_rect_h:.1f}" fill="none" stroke="{overlap_fill}" '
        f'stroke-width="1.2" stroke-dasharray="4 3"/>'
    )
    ov_mid_x = (overlap_start + overlap_end) / 2
    out.append(_text(ov_mid_x, ov_top_y - 8, "complementary overlap", size=9.5, fill=fg, weight="bold"))

    # Ligation arrow below the overlap.
    out.append(_arrow(ov_mid_x - 26, ov_bot_y + 26, ov_mid_x + 26, ov_bot_y + 26, fg))
    out.append(_text(ov_mid_x, ov_bot_y + 44, "ligation → continuous product", size=9.5, fill=fg))

    # --- Circular plasmid assembly (ring of joined fragments). ---
    out.append(_title(16, 250, "circular (plasmid) assembly", fg, size=12.0))
    ring_cx, ring_cy, ring_r = 130, 300, 34
    out.append(
        f'<circle cx="{ring_cx:.1f}" cy="{ring_cy:.1f}" r="{ring_r:.1f}" '
        f'fill="none" stroke="{frag_fill}" stroke-width="9"/>'
    )
    # Junction markers (overlap/ligation sites) around the ring.
    for k in range(4):
        angle = math.radians(45 + k * 90)
        jx = ring_cx + ring_r * math.cos(angle)
        jy = ring_cy + ring_r * math.sin(angle)
        out.append(
            f'<circle cx="{jx:.1f}" cy="{jy:.1f}" r="5.5" fill="{overlap_fill}" stroke="{fg}" stroke-width="1.2"/>'
        )
    out.append(_text(ring_cx, ring_cy + 4, "plasmid", size=10.0, fill=fg))

    # Explanatory caption on the right of the ring.
    cap_x = 250
    out.append(_text(cap_x, 270, "Fragments join end-to-end through short", size=10.0, fill=fg, anchor="start"))
    out.append(_text(cap_x, 286, "complementary overlaps (SLiCE / In-Fusion /", size=10.0, fill=fg, anchor="start"))
    out.append(_text(cap_x, 302, "Gibson). A circular plasmid is a closed ring", size=10.0, fill=fg, anchor="start"))

    out.append(_legend([("accent", "fragment"), ("warning", "overlap / ligation")], 40, height - 14, fg, p))
    out.append(_svg_close())
    return "".join(out)
