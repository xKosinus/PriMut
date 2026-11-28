from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.view.linear import LinearMapView
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication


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
    view._activate_at(120, 40)
    assert activated and activated[0].id == "f"
