from __future__ import annotations

from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.view import sequence as sequence_view
from primut_plasmid_editor.view.sequence import SequenceView
from PySide6.QtGui import QImage
from PySide6.QtWidgets import QApplication


def test_sequence_view_translation_visibility_changes_height(qapp: QApplication) -> None:
    view = SequenceView()
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    base = view.minimumHeight()
    view.set_translation_visible(True)
    assert view.minimumHeight() > base
    assert view.translation_visible is True


def test_sequence_view_translation_frames_increase_height(qapp: QApplication) -> None:
    view = SequenceView()
    view.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    view.set_translation_visible(True)
    base = view.minimumHeight()
    view.set_translation_frames([1, -1])
    assert view.minimumHeight() - base == sequence_view._TRANSLATION_ROW_HEIGHT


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


def test_minimum_height_for_rows(qapp: QApplication) -> None:
    assert SequenceView.minimum_height_for(180) == 3 * SequenceView.ROW_HEIGHT
    assert SequenceView.minimum_height_for(0) == SequenceView.ROW_HEIGHT


def test_column_for_x_floor_maps_to_cells(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(800, 300)
    advance = view._font_metrics().horizontalAdvance("A")
    left = sequence_view._LEFT
    assert view._column_for_x(left) == 0
    assert view._column_for_x(left + 0.9 * advance) == 0
    assert view._column_for_x(left + 1.1 * advance) == 1
    assert view._column_for_x(-1000) == 0
    assert view._column_for_x(10_000) == sequence_view._BASES_PER_ROW - 1


def test_click_in_row_one_first_base_maps_to_index_60(qapp: QApplication) -> None:
    doc = PlasmidDocument.from_sequence("p", "A" * 120)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    positions: list[int] = []
    view.caretMoved.connect(positions.append)
    view._move_caret_to(sequence_view._LEFT, sequence_view._TOP + SequenceView.ROW_HEIGHT + 5)
    assert positions == [60]


def test_sequence_view_accepts_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark

    view = SequenceView()
    view.resize(800, 300)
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


def test_sequence_view_renders_with_overlay(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark

    doc = PlasmidDocument.from_sequence("p", "ATGC" * 45)
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(doc)
    view.set_overlay(
        EditorOverlay(
            mutations=[
                MutationMark(
                    mutation="N2G",
                    codon_start=3,
                    codon_end=6,
                    wt_codon="ATC",
                    mutant_codon="GGT",
                    wt_residue="I",
                    mutant_residue="G",
                )
            ],
            notes=[NoteMark(note_id="1", position=30, excerpt="pin")],
        )
    )
    image = QImage(800, 300, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    assert any(image.pixelColor(x, y).alpha() for x in range(0, 800, 10) for y in range(0, 300, 10))


def test_set_document_clears_stale_selection_and_caret(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(800, 300)
    view.set_document(PlasmidDocument.from_sequence("a", "A" * 120))
    view.set_selection(Selection(10, 40))
    view.set_caret(10)
    assert view._selection == Selection(10, 40)
    view.set_document(PlasmidDocument.from_sequence("b", "C" * 60))
    cleared: tuple[Selection | None, int] = (view._selection, view._caret)
    assert cleared == (None, -1)


# ---------------------------------------------------------------- virtualization


def test_sequence_view_paints_only_visible_rows(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 12_000))
    painted: list[int] = []
    original = view._paint_row_block

    def spy(painter: object, row: int, *args: object) -> None:
        painted.append(row)
        original(painter, row, *args)  # type: ignore[arg-type]

    view._paint_row_block = spy  # type: ignore[assignment]
    image = QImage(600, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert painted
    assert len(painted) < view._layout.rows(12_000)
    assert max(painted) - min(painted) + 1 <= 16


def test_sequence_view_scroll_offset_shifts_painted_rows(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(600, 200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 12_000))
    rows: list[int] = []
    original = view._paint_row_block

    def spy(painter: object, row: int, *args: object) -> None:
        rows.append(row)
        original(painter, row, *args)  # type: ignore[arg-type]

    view._paint_row_block = spy  # type: ignore[assignment]
    view.set_scroll_offset(1800.0)
    image = QImage(600, 200, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.paint_to(image)
    assert rows and min(rows) == 100


def test_sequence_view_zoom_changes_bases_per_row(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(600, 400)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 1200))
    assert view.bases_per_row == 60
    view.zoom_out()
    assert view.bases_per_row == 120
    view.zoom_out()
    assert view.bases_per_row == 240
    view.zoom_out()  # stays at the widest
    assert view.bases_per_row == 240
    view.zoom_in()
    assert view.bases_per_row == 120


def test_sequence_view_caret_requests_scroll_when_off_screen(qapp: QApplication) -> None:
    view = SequenceView()
    view.resize(600, 200)
    view.set_viewport_height(200)
    view.set_document(PlasmidDocument.from_sequence("p", "A" * 12_000))
    requested: list[int] = []
    view.scrollRequested.connect(requested.append)
    view.set_caret(6000)
    assert requested
    assert 0 <= requested[-1] < 12_000


def test_sequence_view_highlights_cds_with_distinct_colour(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.annotations import CDSAnnotation, Segment

    seq = "A" * 30 + "ATGAAGTAAACGTAG" + "C" * 37
    doc = PlasmidDocument.from_sequence("p", seq, topology="linear").add_annotation(
        CDSAnnotation(id="cds1", name="gfp", segments=[Segment(30, 45)], is_target=True)
    )
    view = SequenceView()
    view.resize(900, 120)
    view.set_document(doc)
    image = QImage(900, 120, QImage.Format.Format_ARGB32)
    image.fill(0)
    view.render(image)
    # Inside the CDS row (row 0, columns 30..45) a pixel must differ from the
    # plain-base row colour (row 0 columns 0..10), and the CDS band must be
    # visibly stronger than the generic feature band.
    advance = view._font_metrics().horizontalAdvance("A")
    x_cds = int(8 + 34 * advance)
    x_plain = int(8 + 4 * advance)
    y = int(view.row_layout.row_top(0) + view.ROW_HEIGHT / 2)
    cds_pixel = image.pixelColor(x_cds, y)
    plain_pixel = image.pixelColor(x_plain, y)
    assert cds_pixel != plain_pixel
    assert view.cds_highlighted() is True


def test_editor_has_protein_view_tab(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.annotations import CDSAnnotation, Segment
    from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget

    seq = "A" * 30 + "ATGAAACTTATGCGAGTTGAGAGCTAA" + "C" * 30
    doc = PlasmidDocument.from_sequence("p", seq, topology="linear").add_annotation(
        CDSAnnotation(id="cds1", name="gfp", segments=[Segment(30, 57)], is_target=True)
    )
    editor = PlasmidEditorWidget()
    editor.set_document(doc)
    tabs = [editor._tabs.tabText(i) for i in range(editor._tabs.count())]
    assert "Protein" in tabs
    assert "MKLM" in editor.protein_view.text
    assert editor.protein_view.text.splitlines()[1].startswith("MKLM")
