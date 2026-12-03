"""Viewport zoom/pan value-object tests."""

from __future__ import annotations

from primut_plasmid_editor.render.layout import LinearGeometry
from primut_plasmid_editor.render.viewport import Viewport


def test_fit_covers_full_length() -> None:
    vp = Viewport.fit(1000)
    assert (vp.start, vp.span, vp.is_fit) == (0.0, 1000.0, True)
    assert vp.zoom == 1.0


def test_zoom_at_keeps_anchor_position_fixed() -> None:
    vp = Viewport.fit(1000)
    # Zoom 2x anchored on the base under the middle of a 200px plot.
    zoomed = vp.zoom_at(anchor_x=100.0, factor=2.0, width=200.0, left=0.0)
    assert zoomed.zoom == 2.0
    assert zoomed.position_for(100.0, 200.0, 0.0) == 500.0


def test_zoom_in_then_out_returns_to_fit() -> None:
    vp = Viewport.fit(1000)
    zoomed = vp.zoom_at(anchor_x=0.0, factor=4.0, width=200.0, left=0.0)
    back = zoomed.zoom_at(anchor_x=0.0, factor=0.25, width=200.0, left=0.0)
    assert abs(back.zoom - 1.0) < 1e-9


def test_pan_clamps_at_both_ends() -> None:
    vp = Viewport.fit(1000).zoom_at(anchor_x=0.0, factor=4.0, width=200.0, left=0.0)
    assert vp.span == 250.0
    assert vp.pan(10_000).clamp().start == 750.0
    assert vp.pan(-10_000).clamp().start == 0.0


def test_visible_range_snaps_to_positions() -> None:
    vp = Viewport(start=100.0, span=300.0, length=1000)
    assert vp.visible_range() == (100.0, 400.0)


def test_linear_geometry_uses_viewport() -> None:
    vp = Viewport(start=100.0, span=300.0, length=1000)
    geom = LinearGeometry(left=10.0, width=600.0, length=1000, viewport=vp)
    assert geom.x_for(100) == 10.0
    assert geom.x_for(400) == 610.0
    assert round(geom.position_for(310.0)) == 250
