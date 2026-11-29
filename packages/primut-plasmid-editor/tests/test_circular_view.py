from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.render.layout import CircularGeometry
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
