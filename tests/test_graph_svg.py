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
    assert "Fwd primer" in svg
    assert "Rev primer" in svg
    assert "WT template" in svg
    # Duplex DNA: base-pair rungs (A/T/G/C letters) and 5'/3' direction labels.
    assert "5′" in svg and "3′" in svg
    import re

    assert re.search(r">[ATGC]<", svg)


def test_build_order_svg() -> None:
    svg = graph_svg.build_order_svg(get_palette(ColorScheme.DARK))
    _assert_well_formed(svg)
    assert "WT (start)" in svg
    assert "Intermediate" in svg
    assert "Variant A" in svg
    # Edges are labelled with the mutations added at each step.
    assert "N123G" in svg
    assert "K2N" in svg
    # The shared intermediate is dashed to signal reuse.
    assert "stroke-dasharray" in svg


def test_slice_svg() -> None:
    svg = graph_svg.slice_svg(get_palette(ColorScheme.DARK))
    _assert_well_formed(svg)
    assert "Fragment 1" in svg
    assert "Fragment 2" in svg
    assert "complementary overlap" in svg
    assert "ligation" in svg
    assert "plasmid" in svg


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
