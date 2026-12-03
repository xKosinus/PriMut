"""Angular (eccentric) viewport tests for the circular map."""

from __future__ import annotations

from primut_plasmid_editor.render.arc_viewport import AngularViewport


def test_fit_maps_full_length_to_360() -> None:
    vp = AngularViewport.fit(1000)
    assert vp.is_fit
    assert vp.angle_for(0, 1000) == 0.0
    assert vp.angle_for(500, 1000) == 180.0
    assert vp.screen_span() == 360.0


def test_zoom_at_keeps_angle_fixed() -> None:
    vp = AngularViewport.fit(1000)
    zoomed = vp.zoom_at(angle=180.0, factor=2.0)
    assert zoomed.span == 500.0
    assert zoomed.angle_for(500, 1000) == 180.0


def test_positions_outside_span_map_to_none() -> None:
    vp = AngularViewport.fit(1000).zoom_at(angle=180.0, factor=4.0)  # span 250, centred on 500
    assert vp.visible_positions() == (375.0, 625.0)
    assert vp.angle_for(500, 1000) is not None
    assert vp.angle_for(10, 1000) is None
    assert vp.angle_for(990, 1000) is None


def test_zoom_out_never_exceeds_fit() -> None:
    vp = AngularViewport.fit(1000).zoom_at(angle=0.0, factor=0.5)
    assert vp.is_fit and vp.span == 1000.0


def test_angle_position_round_trip() -> None:
    vp = AngularViewport.fit(1000).zoom_at(angle=90.0, factor=2.0)
    position = vp.position_for_angle(200.0, 1000)
    assert position is not None
    angle = vp.angle_for(position, 1000)
    assert angle is not None
    assert abs(angle - 200.0) < 1e-9


def test_clip_arc_windows_the_visible_piece() -> None:
    vp = AngularViewport.fit(1000).zoom_at(angle=180.0, factor=4.0)
    # Arcs live in screen degrees; only the part inside [0, 360] survives.
    assert vp.clip_arc(0.0, 360.0) == [(0.0, 360.0)]
    assert vp.clip_arc(300.0, 120.0) == [(300.0, 60.0)]
    assert vp.clip_arc(370.0, 20.0) == [(10.0, 20.0)]
    assert vp.clip_arc(359.0, 2.0) == [(359.0, 1.0)]


def test_clip_positions_handles_wrapping_window() -> None:
    vp = AngularViewport(start=900.0, span=200.0, length=1000)  # 900..1100, wraps
    assert vp.clip_positions(950.0, 1000.0) == [(950.0, 1000.0)]
    assert vp.clip_positions(0.0, 50.0) == [(1000.0, 1050.0)]
    assert vp.clip_positions(400.0, 500.0) == []


def test_pan_degrees_moves_the_window() -> None:
    vp = AngularViewport.fit(1000).zoom_at(angle=0.0, factor=4.0)  # 250 bp window
    panned = vp.pan_degrees(90.0)  # a quarter turn = 62.5 bp
    assert abs(panned.start - 62.5) < 1e-9
