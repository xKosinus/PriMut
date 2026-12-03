"""Minimap widget tests: window drawing and drag-to-scroll."""

from __future__ import annotations

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.render.viewport import Viewport
from primut_plasmid_editor.view.minimap import MinimapView
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication


def test_minimap_viewport_defaults_to_fit(qapp: QApplication) -> None:
    mini = MinimapView()
    mini.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    assert mini.viewport.is_fit


def test_minimap_drag_centres_window_under_pointer(qapp: QApplication) -> None:
    mini = MinimapView()
    mini.resize(400, 30)
    mini.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    mini.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    starts: list[float] = []
    mini.viewportDragged.connect(starts.append)
    # x=200 is the widget centre = position 500; centre a 200 bp window there.
    mini.drag_to(200.0)
    assert starts == [400.0]


def test_minimap_drag_clamps_at_edges(qapp: QApplication) -> None:
    mini = MinimapView()
    mini.resize(400, 30)
    mini.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    mini.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    starts: list[float] = []
    mini.viewportDragged.connect(starts.append)
    mini.drag_to(0.0)
    mini.drag_to(400.0)
    assert starts == [0.0, 800.0]


def test_minimap_renders(qapp: QApplication) -> None:
    mini = MinimapView()
    mini.resize(400, 30)
    mini.set_document(PlasmidDocument.from_sequence("p", "A" * 1000, topology="linear"))
    mini.set_viewport(Viewport(start=100.0, span=200.0, length=1000))
    image = QImage(400, 30, QImage.Format.Format_ARGB32)
    image.fill(0)
    mini.paint_to(image)
    assert any(image.pixelColor(x, 15).alpha() for x in range(0, 400, 10))
