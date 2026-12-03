from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, Segment
from primut_plasmid_editor.widgets.inspector import InspectorPanel
from PySide6.QtWidgets import QApplication


def test_inspector_shows_annotation(qapp: QApplication) -> None:
    panel = InspectorPanel()
    annotation = Annotation(id="f", name="GFP", kind="feature", segments=[Segment(1, 4)], notes="old")
    panel.set_annotation(annotation)
    assert panel.current_annotation == annotation
    assert panel.name_text() == "GFP"
    assert panel.notes_text() == "old"


def test_inspector_clears_on_none(qapp: QApplication) -> None:
    panel = InspectorPanel()
    panel.set_annotation(Annotation(id="f", name="GFP", segments=[Segment(1, 4)]))
    panel.set_annotation(None)
    assert panel.current_annotation is None
    assert panel.name_text() == ""


def test_inspector_emits_note_changed(qapp: QApplication) -> None:
    panel = InspectorPanel()
    annotation = Annotation(id="f", name="GFP", segments=[Segment(1, 4)], notes="old")
    panel.set_annotation(annotation)
    received: list[str] = []
    panel.noteChanged.connect(received.append)
    panel.set_notes("new note")
    assert received == ["new note"]


def test_inspector_emits_edit_requested(qapp: QApplication) -> None:
    panel = InspectorPanel()
    annotation = Annotation(id="f", name="GFP", segments=[Segment(1, 4)])
    panel.set_annotation(annotation)
    received: list[object] = []
    panel.editRequested.connect(received.append)
    panel.request_edit()
    assert received == [annotation]


def test_inspector_shows_cds_protein(qapp: QApplication) -> None:
    panel = InspectorPanel()
    cds = CDSAnnotation(id="c", name="cds", segments=[Segment(0, 9)], frame=0, protein="MK*")
    panel.set_annotation(cds)
    assert panel.protein_text() == "MK*"
