from __future__ import annotations

import pytest
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.arc_viewport import AngularViewport
from primut_plasmid_editor.render.layout import MAX_RING_RADIUS_FACTOR, CircularGeometry
from primut_plasmid_editor.view.circular import CircularMapView, qt_arc_angles, selection_arc_span
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication


def test_circular_view_renders(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(doc)
    image = QImage(400, 400, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 400, 20) for y in range(0, 400, 20))


def test_circular_view_click_activates_feature(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(0, 25)])
    )
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(doc)
    activated: list[Annotation] = []
    view.annotationActivated.connect(activated.append)
    # geometry center is (200,200), outer radius ~160; position 5/100 is near the top-right
    view._activate_at(200 + 0.31 * 160, 200 - 0.95 * 160)
    assert activated and activated[0].id == "f"


def test_circular_view_click_on_bare_backbone_selects_position(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100)
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(doc)
    selections: list[Selection] = []
    view.selectionChanged.connect(selections.append)
    # 12 o'clock is the origin; a point on the backbone at 0 degrees maps to position 0.
    view._activate_at(200, 200 - 160)
    assert selections and selections[0] == Selection(0, 0)


def test_qt_arc_angles_converts_editor_angles() -> None:
    # Editor angles are 0 at 12 o'clock, clockwise; Qt drawArc is 1/16-degree,
    # counter-clockwise from 3 o'clock. The conversion rotates by +90 and negates the span.
    assert qt_arc_angles(0, 90) == (1440, -1440)  # top start, quarter clockwise
    assert qt_arc_angles(90, 90) == (0, -1440)  # 3 o'clock start
    assert qt_arc_angles(180, 45) == (-1440, -720)  # 6 o'clock start


def test_selection_wrap_around_covers_remainder(qapp: QApplication) -> None:
    # A circular Selection(90, 10) over 100 bp wraps: it covers 90 -> 360 -> 10,
    # i.e. 20 positions = 72 degrees, not the collapsed 10 -> 90 (270 degrees).
    assert selection_arc_span(90, 10, 100) == 72.0
    # A larger wrap: 90 -> 30 covers 40 positions = 144 degrees.
    assert selection_arc_span(90, 30, 100) == 144.0
    # The start angle is still 90/100 * 360 = 324 degrees.
    geometry = CircularGeometry(200, 200, 160)
    assert geometry.angle_for(90, 100) == 324.0


def test_selection_full_length_covers_whole_ring(qapp: QApplication) -> None:
    # A full-length selection (end - start == length) covers the whole ring.
    assert selection_arc_span(0, 100, 100) == 360.0
    # A plain non-wrapping selection is unchanged: 20 -> 50 covers 30 positions = 108 degrees.
    assert selection_arc_span(20, 50, 100) == 108.0


def test_set_document_clears_stale_selection(qapp: QApplication) -> None:
    first = PlasmidDocument.from_sequence("a", "A" * 100)
    second = PlasmidDocument.from_sequence("b", "C" * 50)
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(first)
    view.set_selection(Selection(10, 40))
    assert view._selection is not None
    view.set_document(second)
    assert view._selection is None


def test_full_length_selection_span_rules() -> None:
    assert selection_arc_span(10, 110, 100) == 360.0
    # A zero-length selection covers nothing; the dead full-ring branch is gone.
    assert selection_arc_span(30, 30, 100) == 0.0


def test_circular_view_accepts_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark

    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    overlay = EditorOverlay(
        mutations=[
            MutationMark(
                mutation="N1G",
                codon_start=0,
                codon_end=3,
                wt_codon="ATG",
                mutant_codon="GGG",
                wt_residue="M",
                mutant_residue="G",
            )
        ]
    )
    view.set_overlay(overlay)
    assert view.overlay == overlay
    view.set_overlay(None)
    assert view.overlay is None


def test_circular_view_renders_with_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark, PrimerMark

    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    view.set_overlay(
        EditorOverlay(
            mutations=[
                MutationMark(
                    mutation="N5G",
                    codon_start=10,
                    codon_end=13,
                    wt_codon="AAT",
                    mutant_codon="GGT",
                    wt_residue="N",
                    mutant_residue="G",
                )
            ],
            primers=[PrimerMark(name="fwd", sequence="ATGCAATG", binding_start=30, binding_end=38)],
            notes=[NoteMark(note_id="1", position=50, excerpt="pin")],
        )
    )
    image = QImage(400, 400, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 400, 20) for y in range(0, 400, 20))


# ---------------------------------------------------------------- eccentric zoom


def _zoomed_view(zoom: float, length: int = 1000) -> CircularMapView:
    from primut_plasmid_editor.render.arc_viewport import AngularViewport

    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * length))
    view.set_arc_viewport(AngularViewport.fit(length).zoom_at(angle=0.0, factor=zoom))
    return view


def test_circular_eccentric_zoom_windows_positions(qapp: QApplication) -> None:
    view = _zoomed_view(10.0)
    geom = view._geometry()
    assert geom.angle_for(0, 1000) is not None
    assert geom.angle_for(500, 1000) is None  # outside the 100 bp window


def test_circular_click_inside_window_hits_correct_base(qapp: QApplication) -> None:
    view = _zoomed_view(10.0)
    point = view._geometry().point_for(30, 1000)
    assert point is not None
    x, y = point
    got: list[int] = []
    view.selectionChanged.connect(lambda s: got.append(s.start))
    view._activate_at(x, y)
    assert got and abs(got[0] - 30) <= 2


def test_circular_fit_restores_closed_ring(qapp: QApplication) -> None:
    view = _zoomed_view(10.0)
    view.fit()
    assert view.arc_viewport.is_fit
    assert view.render_mode == "ring"
    assert view._geometry().angle_for(500, 1000) == 180.0


def test_circular_rotation_composes_with_zoom(qapp: QApplication) -> None:
    view = _zoomed_view(2.0)
    view.set_rotation(90.0)
    assert view._geometry().angle_for(0, 1000) == 90.0


def test_circular_ring_widens_to_fill_width(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000))
    fitted_radius = view._geometry().radius
    view.set_arc_viewport(AngularViewport.fit(1000).zoom_at(angle=0.0, factor=4.0))
    widened = view._geometry().radius
    assert widened > fitted_radius
    # The ring is fitted to the widget but still leaves a margin for labels.
    assert 2 * widened <= min(view.width(), view.height())
    assert 2 * widened >= 0.85 * min(view.width(), view.height())


def test_circular_radius_is_capped_at_max(qapp: QApplication) -> None:
    import math

    view = _zoomed_view(10.0)
    cap = MAX_RING_RADIUS_FACTOR * min(view.width(), view.height())
    assert view._geometry().radius <= cap
    assert math.isclose(view._geometry().radius, cap) or view._geometry().radius < cap


def test_circular_fit_restores_base_radius(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000))
    base = view._geometry().radius
    view.set_arc_viewport(AngularViewport.fit(1000).zoom_at(angle=0.0, factor=4.0))
    view.fit()
    assert view._geometry().radius == base


def test_circular_render_mode_ring_arc_band(qapp: QApplication) -> None:
    view = _zoomed_view(4.0)  # 250 bp visible
    assert view.render_mode == "arc"
    band = _zoomed_view(20.0)  # 50 bp visible
    assert band.render_mode == "band"
    fitted = _zoomed_view(1.0)
    assert fitted.render_mode == "ring"


def test_circular_render_mode_follows_constant(qapp: QApplication, monkeypatch: pytest.MonkeyPatch) -> None:
    import primut_plasmid_editor.render.arc_viewport as arc_module

    view = _zoomed_view(20.0)  # 50 bp
    monkeypatch.setattr(arc_module, "DETAIL_BAND_SPAN_BP", 10.0)
    assert view.render_mode == "arc"
    monkeypatch.setattr(arc_module, "DETAIL_BAND_SPAN_BP", 100.0)
    assert view.render_mode == "band"


def test_circular_band_mode_click_is_linear(qapp: QApplication) -> None:
    view = _zoomed_view(20.0)  # 50 bp window
    assert view.render_mode == "band"
    got: list[int] = []
    view.selectionChanged.connect(lambda s: got.append(s.start))
    view._activate_at(view.width() / 2, view.height() / 2)
    assert got and abs(got[0] - 25) <= 2


def test_circular_band_click_outside_is_ignored(qapp: QApplication) -> None:
    view = _zoomed_view(20.0)
    got: list[int] = []
    view.selectionChanged.connect(lambda s: got.append(s.start))
    view._activate_at(view.width() + 50, view.height() / 2)
    assert got == []


# ---------------------------------------------------------------------- labels


def test_circular_labels_appear_only_when_zoomed(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(600, 600)
    view.set_document(
        PlasmidDocument.from_sequence("p", "A" * 1000).add_annotation(
            Annotation(id="f", name="GFP", segments=[Segment(100, 200)])
        )
    )
    assert view.label_requests() == []
    view.set_arc_viewport(AngularViewport.fit(1000).zoom_at(angle=60.0, factor=4.0))  # window 125..375
    requests = view.label_requests()
    assert [r.text for r in requests] == ["GFP"]


def test_circular_labels_skip_annotations_outside_window(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(600, 600)
    view.set_document(
        PlasmidDocument.from_sequence("p", "A" * 1000).add_annotation(
            Annotation(id="f", name="GFP", segments=[Segment(700, 800)])
        )
    )
    view.set_arc_viewport(AngularViewport.fit(1000).zoom_at(angle=0.0, factor=10.0))  # 0..100
    assert view.label_requests() == []


def test_circular_arrowhead_notch_tip_on_circle_end(qapp: QApplication) -> None:
    from primut_plasmid_editor.view import circular as circular_module

    view = CircularMapView()
    view.resize(400, 400)
    doc = PlasmidDocument.from_sequence("p", "A" * 100).add_annotation(
        Annotation(id="f", name="gene", segments=[Segment(25, 50)], strand=1)
    )
    view.set_document(doc)
    geometry = view._geometry()
    start, span = geometry.arcs_for(doc.annotations[0], 100)[0]
    tip, wings = circular_module._arrow_notch_points(geometry, start, span, geometry.radius, 1, 8.0)
    end_pt = geometry.point_for(50, 100, geometry.radius)
    assert end_pt is not None
    end_x, end_y = end_pt
    assert abs(tip[0] - end_x) < 1e-6 and abs(tip[1] - end_y) < 1e-6
    # Both wings lie inside the arc (behind the tip along the plus-strand direction).
    start_pt = geometry.point_for(25, 100, geometry.radius)
    assert start_pt is not None
    start_x, start_y = start_pt
    for wx, wy in wings:
        assert (wx - start_x) * (end_x - start_x) + (wy - start_y) * (end_y - start_y) > 0


def test_circular_paint_enables_antialiasing(qapp: QApplication) -> None:
    from PySide6.QtGui import QPainter

    view = CircularMapView()
    view.resize(400, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    hints: list[int] = []

    class RecordingPainter:
        def setRenderHint(self, hint: object, on: bool = True) -> None:
            hints.append(hint)  # type: ignore[arg-type]

        def __getattr__(self, name: str) -> object:
            def _noop(*_a: object, **_k: object) -> None:
                return None

            return _noop

    view._paint(RecordingPainter())  # type: ignore[arg-type]
    assert QPainter.RenderHint.Antialiasing in hints


def test_circular_labels_placed_outside_the_ring(qapp: QApplication) -> None:
    view = CircularMapView()
    view.resize(600, 600)
    doc = PlasmidDocument.from_sequence("p", "A" * 1000).add_annotation(
        Annotation(id="f", name="LEFTGENE", segments=[Segment(700, 800)])
    )
    view.set_document(doc)
    # Window centred on the left side of the ring (position 750 = angle 270 = 9 o'clock).
    view.set_arc_viewport(AngularViewport.fit(1000).zoom_at(angle=270.0, factor=6.0))
    requests = view.label_requests()
    assert [r.text for r in requests] == ["LEFTGENE"]
    advance = max(view.fontMetrics().horizontalAdvance("A"), 1)
    width = len("LEFTGENE") * advance + 4.0
    x, y = view._label_position(requests[0], 0, advance)
    geometry = view._geometry()
    # For a left-side anchor the label box ends before (left of) the anchor, so
    # it does not sit on top of the ring.
    assert x + width <= requests[0].anchor_x + 0.5
    assert geometry.center_x > requests[0].anchor_x
