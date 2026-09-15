"""Tests for primut.core.graph_svg (SVG strategy diagrams)."""

from __future__ import annotations

import xml.dom.minidom as minidom

from primut.core import graph_svg
from primut.gui.theme import ColorScheme, get_palette


def _assert_well_formed(svg: str) -> None:
    """Assert the SVG parses as XML and has a valid envelope."""
    assert svg.startswith("<svg") and svg.endswith("</svg>")
    minidom.parseString(svg)  # raises if malformed


def test_primer_design_svg() -> None:
    svg = graph_svg.primer_design_svg(get_palette(ColorScheme.DARK))
    _assert_well_formed(svg)
    assert "mutation site" in svg
    assert "forward primer" in svg
    assert "reverse primer" in svg
    assert "target gene" in svg


def test_build_order_svg() -> None:
    svg = graph_svg.build_order_svg(get_palette(ColorScheme.DARK))
    _assert_well_formed(svg)
    assert "intermediate" in svg
    assert "reuse" in svg
    # The shared intermediate is dashed to signal reuse.
    assert "stroke-dasharray" in svg


def test_slice_svg() -> None:
    svg = graph_svg.slice_svg(get_palette(ColorScheme.DARK))
    _assert_well_formed(svg)
    assert "overlap" in svg
    assert "frag 1" in svg
    assert "ring" in svg


def test_all_schemes_render() -> None:
    for scheme in ColorScheme:
        palette = get_palette(scheme)
        for fn in (graph_svg.primer_design_svg, graph_svg.build_order_svg, graph_svg.slice_svg):
            _assert_well_formed(fn(palette))


def test_text_is_escaped() -> None:
    # Labels containing HTML-special characters must be escaped.
    class _Palette:
        bg = "#1e1e1e"
        fg = "#ffffff"
        accent = "#3b82f6"
        success = "#22c55e"
        modified = "#f97316"
        warning = "#eab308"

    svg = graph_svg.primer_design_svg(_Palette())
    assert "&" not in svg.replace("&amp;", "").replace("&#", "")  # no raw ampersands
