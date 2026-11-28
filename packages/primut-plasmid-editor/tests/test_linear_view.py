from __future__ import annotations

import pytest
from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.view.linear import _ARROW_SIZE, _CDS_BOTTOM, LinearMapView, _bar_arrow_points, _track_for_y
from PySide6.QtGui import QImage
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
