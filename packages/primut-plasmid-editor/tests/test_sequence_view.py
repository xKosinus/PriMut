from __future__ import annotations

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.view.sequence import SequenceView
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication


def test_sequence_view_renders_rows(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGC" * 45)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    assert view.minimumHeight() >= 3 * view.ROW_HEIGHT
    image = QImage(800, 300, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 800, 10) for y in range(0, 300, 10))


def test_sequence_view_click_maps_to_position(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 120)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    positions: list[int] = []
    view.caretMoved.connect(positions.append)
    view._move_caret_to(200, 30)
    assert positions and 0 <= positions[0] < 120
