from __future__ import annotations

import pytest
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.palette import EditorTheme
from primut_plasmid_editor.render.viewport import Viewport
from primut_plasmid_editor.view.linear import _ARROW_SIZE, _CDS_BOTTOM, LinearMapView, _bar_arrow_points, _track_for_y
from PySide6.QtCore import QPoint, QPointF, QRectF, Qt
from PySide6.QtGui import QImage, QWheelEvent
from PySide6.QtWidgets import QApplication


def _doc_with_feature_and_primer() -> PlasmidDocument:
    return (
        PlasmidDocument.from_sequence("p", "A" * 100, topology="linear")
        .add_annotation(Annotation(id="f", name="f", kind="feature", segments=[Segment(20, 40)]))
        .add_annotation(Annotation(id="pr", name="pr", kind="primer", segments=[Segment(60, 80)]))
    )


def test_linear_view_renders(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100, topology="linear").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 30)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    image = QImage(600, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 600, 10) for y in range(0, 200, 10))


def test_linear_view_click_activates_feature(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 100, topology="linear").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(10, 30)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    activated: list[Annotation] = []
    view.annotationActivated.connect(activated.append)
    view._activate_at(120, 52)
    assert activated and activated[0].id == "f"


def test_click_feature_track_at_feature_x_activates_feature(qapp: QApplication) -> None:
    doc = _doc_with_feature_and_primer()
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    activated: list[Annotation] = []
    view.annotationActivated.connect(activated.append)
    view._activate_at(180, 52)
    assert activated and activated[0].id == "f"


def test_click_primer_track_at_feature_x_does_not_activate_feature(qapp: QApplication) -> None:
    doc = _doc_with_feature_and_primer()
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    activated: list[Annotation] = []
    selections: list[Selection] = []
    view.annotationActivated.connect(activated.append)
    view.selectionChanged.connect(selections.append)
    view._activate_at(180, 82)
    assert not activated
    assert len(selections) == 1
    assert selections[0].start == 28 == selections[0].end


def test_click_primer_track_at_primer_x_activates_primer(qapp: QApplication) -> None:
    doc = _doc_with_feature_and_primer()
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    activated: list[Annotation] = []
    view.annotationActivated.connect(activated.append)
    view._activate_at(360, 82)
    assert activated and activated[0].id == "pr"


def test_track_for_y_routes_bands() -> None:
    assert _track_for_y(52.0) == "feature"
    assert _track_for_y(82.0) == "primer"
    assert _track_for_y(112.0) == "cds"
    assert _track_for_y(66.0) is None
    assert _track_for_y(_CDS_BOTTOM + 1.0) is None
    assert _track_for_y(0.0) is None


@pytest.mark.parametrize("strand", (1, -1))
def test_bar_arrow_points_stay_inside_bar_and_tip_at_3prime_end(strand: int) -> None:
    x0, x1, mid = 100.0, 200.0, 50.0
    points = _bar_arrow_points(x0, x1, mid, strand)
    assert len(points) == 3
    for px, py in points:
        assert x0 <= px <= x1
        assert py in (mid - 5.0, mid + 5.0) or px == (x1 if strand > 0 else x0)
    tip = points[0]
    assert tip == ((x1, mid) if strand > 0 else (x0, mid))


def test_bar_arrow_points_plus_minus_tips_differ() -> None:
    x0, x1, mid = 100.0, 200.0, 50.0
    plus = _bar_arrow_points(x0, x1, mid, 1)
    minus = _bar_arrow_points(x0, x1, mid, -1)
    assert plus[0] != minus[0]
    assert plus[0] == (x1, mid)
    assert minus[0] == (x0, mid)


def test_bar_arrow_points_base_is_size_inside() -> None:
    x0, x1, mid = 100.0, 200.0, 50.0
    plus = _bar_arrow_points(x0, x1, mid, 1, _ARROW_SIZE)
    minus = _bar_arrow_points(x0, x1, mid, -1, _ARROW_SIZE)
    assert {px for px, _ in plus} == {x1, x1 - _ARROW_SIZE}
    assert {px for px, _ in minus} == {x0, x0 + _ARROW_SIZE}


def test_set_document_clears_stale_selection(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("a", "A" * 100, topology="linear"))
    view.set_selection(Selection(10, 40))
    assert view._selection is not None
    view.set_document(PlasmidDocument.from_sequence("b", "C" * 60, topology="linear"))
    assert view._selection is None


def test_linear_view_accepts_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark

    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG", topology="linear"))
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


def test_linear_view_renders_with_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark, PrimerMark

    doc = PlasmidDocument.from_sequence("p", "A" * 100, topology="linear")
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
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
    image = QImage(600, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 600, 10) for y in range(0, 200, 10))


def test_window_renders_only_visible_annotations(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear").add_annotation(
        Annotation(id="f", name="f", kind="feature", segments=[Segment(800, 900)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    view.set_viewport(Viewport(start=0.0, span=100.0, length=1000))
    assert view._visible_annotations() == []
    view.set_viewport(Viewport(start=750.0, span=100.0, length=1000))
    assert [a.id for a in view._visible_annotations()] == ["f"]


def test_linear_wheel_zoom_keeps_anchor_and_emits(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    assert view.viewport.is_fit
    signals: list[Viewport] = []
    view.viewportChanged.connect(signals.append)
    anchor = 300.0
    before = view._geometry().position_for(anchor)
    event = QWheelEvent(
        QPointF(anchor, 100.0),
        QPointF(anchor, 100.0),
        QPoint(0, 0),
        QPoint(0, 120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.ShiftModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    view.wheelEvent(event)
    assert view.viewport.zoom > 1.0
    assert abs(view._geometry().position_for(anchor) - before) < 1.0
    assert signals and signals[-1] == view.viewport


def test_linear_wheel_zoom_out_stops_at_fit(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    event = QWheelEvent(
        QPointF(300.0, 100.0),
        QPointF(300.0, 100.0),
        QPoint(0, 0),
        QPoint(0, -120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.ShiftModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    view.wheelEvent(event)
    assert view.viewport.is_fit


def test_linear_pan_by_pixels_moves_view(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    view.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    view.pan(60.0)  # drag content right by 60px = 10% of the plot width
    assert view.viewport.start < 100.0
    view.fit()
    assert view.viewport.is_fit


def test_set_document_resets_viewport_to_fit(qapp: QApplication) -> None:
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("a", "A" * 1000, topology="linear"))
    view.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    view.set_document(PlasmidDocument.from_sequence("b", "C" * 500, topology="linear"))
    assert view.viewport.is_fit
    assert view.viewport.length == 500


def test_ruler_edge_labels_need_room_on_both_sides(qapp: QApplication) -> None:
    # 500 bp in a 660 px widget: 6 px per base, so the 25 px label half-width is
    # not available at either edge tick (x0 and x1); the inner ticks are labelled.
    doc = PlasmidDocument.from_sequence("p", "A" * 500, topology="linear")
    view = LinearMapView()
    view.resize(660, 200)
    view.set_document(doc)
    labels: list[tuple[float, str]] = []

    class RecordingPainter:
        def setPen(self, *_args: object) -> None: ...
        def drawLine(self, *_args: object) -> None: ...
        def drawText(self, rect: QRectF, _flags: object, text: str) -> None:
            labels.append((rect.x() + rect.width() / 2, text))

    geometry = view._geometry()
    view._paint_ruler(RecordingPainter(), geometry, len(doc.sequence), EditorTheme())  # type: ignore[arg-type]
    x0 = geometry.left
    x1 = geometry.left + geometry.width
    assert (x0, "0") not in labels
    assert (x1, "500") not in labels
    assert all(x0 + 25 <= x <= x1 - 25 for x, _ in labels)
    assert labels


def test_linear_labels_appear_when_zoomed(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear").add_annotation(
        Annotation(id="f", name="GFP", segments=[Segment(100, 200)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    assert [r.text for r in view.label_requests()] == ["GFP"]
    view.set_viewport(Viewport(start=80.0, span=250.0, length=1000))
    assert [r.text for r in view.label_requests()] == ["GFP"]


def test_linear_labels_skip_annotations_outside_window(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear").add_annotation(
        Annotation(id="f", name="GFP", segments=[Segment(800, 900)])
    )
    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(doc)
    view.set_viewport(Viewport(start=0.0, span=100.0, length=1000))
    assert view.label_requests() == []


def test_linear_labels_visible_at_fit_zoom(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 500, topology="linear").add_annotation(
        Annotation(id="f", name="GFP", segments=[Segment(100, 200)])
    )
    view = LinearMapView()
    view.resize(660, 200)
    view.set_document(doc)
    assert [r.text for r in view.label_requests()] == ["GFP"]


def test_linear_view_centres_content_vertically(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 500, topology="linear")
    view = LinearMapView()
    view.resize(660, 400)
    view.set_document(doc)
    assert view.content_offset_y() > 0
    assert view.content_offset_y() == (400 - view.content_height()) / 2


def test_linear_view_colourised_bases_and_translated_amino_acids(qapp: QApplication) -> None:
    from primut_plasmid_editor.view import linear as linear_module

    doc = PlasmidDocument.from_sequence("p", "ATGAAACTTATGCGAGTTGAGAGCTAA", topology="linear")
    view = LinearMapView()
    view.resize(900, 400)
    view.set_document(doc)
    assert view.residue_scheme() == "classic"
    assert linear_module._RESIDUE_TOP > linear_module._CDS_BOTTOM
    assert view.content_height() >= linear_module._RESIDUE_HEIGHT * 2
    colours = view.residue_colours()
    assert colours["A"] != colours["T"]
    image = QImage(900, 400, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert view.rendered_bases() == len(doc.sequence)
    assert view.rendered_amino_acids() >= 8
    view.set_residue_scheme("deuteranopia_safe")
    assert view.residue_scheme() == "deuteranopia_safe"
    assert view.residue_colours()["A"] == "#4cc9f0"


def test_linear_labels_centered_under_gene_bar(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 500, topology="linear").add_annotation(
        Annotation(id="f", name="GFP", segments=[Segment(100, 200)])
    )
    view = LinearMapView()
    view.resize(660, 300)
    view.set_document(doc)
    requests = view.label_requests()
    assert len(requests) == 1
    geometry = view._geometry()
    advance = max(view.fontMetrics().horizontalAdvance("A"), 1)
    x, y = view._label_position(requests[0], float(advance))
    bar_mid = geometry.x_for(150)
    label_width = len("GFP") * advance + 4.0
    assert abs((x + label_width / 2) - bar_mid) < 2.0
    # Under the feature bar (the bar bottom is plus the vertical centring offset).
    assert y >= LinearMapView._track_bottom_for("feature") if hasattr(LinearMapView, "_track_bottom_for") else True
    assert y >= 54.0


def test_linear_wheel_without_shift_scrolls_horizontally(qapp: QApplication) -> None:
    from primut_plasmid_editor.render.viewport import Viewport
    from PySide6.QtCore import QPoint, QPointF
    from PySide6.QtGui import QWheelEvent

    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    view.set_viewport(Viewport(start=400.0, span=200.0, length=1000))
    event = QWheelEvent(
        QPointF(300.0, 100.0),
        QPointF(300.0, 100.0),
        QPoint(0, 0),
        QPoint(0, 120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.NoModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    before = view.viewport
    view.wheelEvent(event)
    assert view.viewport.span == before.span
    assert view.viewport.start != before.start
    assert view.viewport.start < before.start  # wheel up scrolls left (like a horizontal scrollbar)


def test_linear_shift_wheel_zooms(qapp: QApplication) -> None:
    from PySide6.QtCore import QPoint, QPointF
    from PySide6.QtGui import QWheelEvent

    view = LinearMapView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    event = QWheelEvent(
        QPointF(300.0, 100.0),
        QPointF(300.0, 100.0),
        QPoint(0, 0),
        QPoint(0, 120),
        Qt.MouseButton.NoButton,
        Qt.KeyboardModifier.ShiftModifier,
        Qt.ScrollPhase.NoScrollPhase,
        False,
    )
    view.wheelEvent(event)
    assert view.viewport.zoom > 1.0


def test_linear_ruler_labels_show_real_positions(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 3000, topology="linear")
    view = LinearMapView()
    view.resize(660, 200)
    view.set_document(doc)
    labels: list[str] = []

    class RecordingPainter:
        def setPen(self, *_args: object) -> None: ...
        def drawLine(self, *_args: object) -> None: ...
        def drawText(self, _rect: QRectF, _flags: object, text: str) -> None:
            labels.append(text)

    view._paint_ruler(RecordingPainter(), view._geometry(), len(doc.sequence), view._theme)  # type: ignore[arg-type]
    assert labels
    assert all(label.isdigit() for label in labels), labels
    assert any(int(label) >= 1000 for label in labels), labels
    assert not any(label.endswith("k") for label in labels)
