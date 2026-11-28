from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.view.circular import CircularMapView, qt_arc_angles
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
