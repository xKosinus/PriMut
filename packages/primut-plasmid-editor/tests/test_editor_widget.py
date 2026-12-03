from __future__ import annotations

import struct
from pathlib import Path

import pytest
from primut_plasmid_editor import EditorTheme
from primut_plasmid_editor.io import open_document, save_document
from primut_plasmid_editor.io.genbank import read_genbank
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.model.selection import Selection
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget
from PySide6.QtWidgets import QApplication

FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def _snapgene_bytes(sequence: str, circular: bool = True) -> bytes:
    """Build a minimal SnapGene file: cookie packet plus DNA packet."""
    cookie = struct.pack(">8sHHH", b"SnapGene", 1, 15, 19)
    flags = 0x01 if circular else 0x00
    dna = bytes([flags]) + sequence.encode("ascii")

    def packet(packet_type: int, payload: bytes) -> bytes:
        return bytes([packet_type]) + struct.pack(">I", len(payload)) + payload

    return packet(0x09, cookie) + packet(0x00, dna)


def test_editor_opens_selects_edits_undoes_saves(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.resize(900, 600)
    editor.open_file(FIXTURE)
    original = editor.document()
    assert original is not None
    assert len(original.sequence) == 27

    editor.select_range(3, 6)
    editor.delete_range(3, 6)
    document = editor.document()
    assert document is not None
    assert len(document.sequence) == 24
    assert editor.can_undo is True

    editor.undo()
    document = editor.document()
    assert document is not None
    assert document.sequence == original.sequence
    assert document.annotations == original.annotations

    out = tmp_path / "edited.gb"
    editor.save_file(out, fmt="genbank")
    assert read_genbank(out).sequence == original.sequence


def test_editor_read_only_blocks_edits(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    editor.set_read_only(True)
    editor.delete_range(0, 3)
    document = editor.document()
    assert document is not None
    assert len(document.sequence) == 27


def test_editor_snapgene_imports_read_only(qapp: QApplication, tmp_path: Path) -> None:
    dna = tmp_path / "p.dna"
    dna.write_bytes(_snapgene_bytes("ATGAAATAG"))

    editor = PlasmidEditorWidget()
    editor.open_file(dna)
    assert editor.read_only is True
    editor.delete_range(0, 3)
    document = editor.document()
    assert document is not None
    assert document.sequence == "ATGAAATAG"

    out = tmp_path / "p.gb"
    assert editor.save_file(out, fmt="genbank") is True
    assert read_genbank(out).sequence == "ATGAAATAG"

    editor.open_file(FIXTURE)
    assert editor.read_only is False


def test_set_document_read_only_is_keyword_only(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"), read_only=True)
    assert editor.read_only is True
    with pytest.raises(TypeError):
        editor.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"), True)  # type: ignore[call-arg]


def test_bad_open_file_surfaces_failure_in_status_bar(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    assert editor.open_file(FIXTURE) is True
    assert "Opened" in editor._status._message.text()

    missing = tmp_path / "missing.gb"
    assert editor.open_file(missing) is False
    message = editor._status._message.text()
    assert "Failed to open" in message
    assert str(missing) in message
    assert "Opened" not in message


def test_bad_save_file_surfaces_failure_in_status_bar(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    # A .dna target is refused by save_document; the error must reach the status bar.
    assert editor.save_file(tmp_path / "x.dna") is False
    assert "SnapGene export is not supported" in editor._status._message.text()


def test_toolbar_undo_redo_state_tracks_stack(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    toolbar = editor._toolbar
    assert toolbar.undo_action.isEnabled() is False
    assert toolbar.redo_action.isEnabled() is False

    editor.delete_range(3, 6)
    assert toolbar.undo_action.isEnabled() is True
    assert toolbar.redo_action.isEnabled() is False

    editor.undo()
    assert toolbar.undo_action.isEnabled() is False
    assert toolbar.redo_action.isEnabled() is True

    editor.redo()
    assert toolbar.undo_action.isEnabled() is True
    assert toolbar.redo_action.isEnabled() is False


def test_successful_save_emits_save_requested_with_path(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.open_file(FIXTURE)
    written: list[object] = []
    editor.saveRequested.connect(written.append)
    target = tmp_path / "saved.gb"
    assert editor.save_file(target, fmt="genbank") is True
    assert written == [target]
    assert "Saved" in editor._status._message.text()


def test_set_overlay_forwards_to_all_views(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark

    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100))
    overlay = EditorOverlay(
        mutations=[
            MutationMark(
                mutation="N1G",
                codon_start=0,
                codon_end=3,
                wt_codon="AAT",
                mutant_codon="GGT",
                wt_residue="N",
                mutant_residue="G",
            )
        ]
    )
    editor.set_overlay(overlay)
    assert editor.overlay == overlay
    assert editor._circular_view.overlay == overlay
    assert editor._linear_view.overlay == overlay
    assert editor._sequence_view.overlay == overlay
    editor.set_overlay(None)
    cleared = (
        editor.overlay,
        editor._circular_view.overlay,
        editor._linear_view.overlay,
        editor._sequence_view.overlay,
    )
    assert cleared == (None, None, None, None)


def test_set_document_clears_stale_selection_in_widget_and_views(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.resize(900, 600)
    editor.set_document(PlasmidDocument.from_sequence("a", "A" * 100))
    editor.select_range(10, 40)
    assert editor._selection == Selection(10, 40)

    editor.set_document(PlasmidDocument.from_sequence("b", "C" * 60))
    selections = (
        editor._selection,
        editor._circular_view._selection,
        editor._linear_view._selection,
        editor._sequence_view._selection,
    )
    assert selections == (None, None, None, None)


def test_select_range_clamps_out_of_range_bounds(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 100), read_only=True)
    reported: list[object] = []
    editor.selectionChanged.connect(reported.append)

    editor.select_range(-5, 150)
    assert editor._selection == Selection(0, 100)

    # Drag order is kept for a wrapped circular-style drag.
    editor.select_range(90, 10)
    assert editor._selection == Selection(90, 10)

    # Bounds above the sequence collapse to the end.
    editor.select_range(150, 200)
    assert editor._selection == Selection(100, 100)

    # Bounds below zero collapse to the start.
    editor.select_range(-20, -10)
    assert editor._selection == Selection(0, 0)
    assert reported[-1] == editor._selection


def test_select_range_clamps_without_a_document(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.select_range(5, 10)
    assert editor._selection == Selection(0, 0)


def test_open_document_dispatches_gbk_and_genbank_extensions(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("p", "ATGAAATAGATGAAA", topology="linear")
    for extension in (".gbk", ".genbank"):
        out = save_document(doc, tmp_path / f"p{extension}")
        assert out.suffix == extension
        reopened = open_document(out)
        assert reopened.sequence == doc.sequence
        assert reopened.name == "p"


def test_open_document_reads_lowercase_fasta_file(tmp_path: Path) -> None:
    path = tmp_path / "lower.fasta"
    path.write_text(">lower\natgaaatag\n", encoding="utf-8")
    doc = open_document(path)
    assert doc.sequence == "ATGAAATAG"
    assert doc.name == "lower"


def test_editor_add_annotations_bulk_and_undo(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.annotations import Annotation, Segment

    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 20))
    batch = [
        Annotation(id="a", name="a", segments=[Segment(1, 4)]),
        Annotation(id="b", name="b", segments=[Segment(5, 8)]),
    ]
    editor.add_annotations(batch)
    document = editor.document()
    assert document is not None
    assert {a.id for a in document.annotations} == {"a", "b"}
    editor.undo()
    document = editor.document()
    assert document is not None
    assert document.annotations == []


def test_editor_add_feature_and_inspector(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.annotations import Annotation, Segment

    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 20))
    editor.add_feature(Annotation(id="f", name="GFP", segments=[Segment(1, 4)], notes="x"))
    editor.inspector.set_annotation(editor.document().get_annotation("f"))  # type: ignore[union-attr]
    assert editor.inspector.name_text() == "GFP"
    editor.show_inspector(False)
    assert editor.inspector.isVisible() is False


def test_editor_note_change_goes_through_undo(qapp: QApplication) -> None:
    from primut_plasmid_editor.model.annotations import Annotation, Segment

    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "A" * 20))
    editor.add_feature(Annotation(id="f", name="GFP", segments=[Segment(1, 4)], notes="old"))
    editor.inspector.set_annotation(editor.document().get_annotation("f"))  # type: ignore[union-attr]
    editor.inspector.set_notes("new")
    assert editor.document().get_annotation("f").notes == "new"  # type: ignore[union-attr]
    editor.undo()
    assert editor.document().get_annotation("f").notes == "old"  # type: ignore[union-attr]


def test_editor_find_text_loads_matches_and_selects(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "AAAAGGGGAAAA", topology="linear"))
    count = editor.find_text("aaaa")
    assert count == 2
    assert editor.find_bar.match_count == 2
    selection = editor._selection
    assert selection is not None
    assert (selection.start, selection.end) == (0, 4)


def test_editor_find_text_empty_query_clears(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.set_document(PlasmidDocument.from_sequence("p", "AAAAGGGG"))
    editor.find_text("AAAA")
    assert editor.find_text("") == 0
    assert editor.find_bar.match_count == 0


def test_editor_find_bar_toggle(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.show()
    assert editor.find_bar.isHidden() is True
    editor._toggle_find_bar()
    assert editor.find_bar.isHidden() is False
    editor.show_find_bar(False)
    assert editor.find_bar.isHidden() is True


def test_editor_autosave_dir_and_save_now(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.set_autosave_dir(tmp_path)
    editor.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    assert editor.is_dirty is True
    editor.save_now()
    recovered = editor.recover_autosave()
    assert recovered is not None
    assert recovered.sequence == "ATGAAATAG"
    assert (tmp_path / "recovery.json").exists()
    assert editor.is_dirty is False


def test_editor_save_file_clears_recovery(qapp: QApplication, tmp_path: Path) -> None:
    editor = PlasmidEditorWidget()
    editor.set_autosave_dir(tmp_path)
    editor.set_document(PlasmidDocument.from_sequence("p", "ATGAAATAG"))
    editor.save_now()
    assert editor.save_file(tmp_path / "p.gb", fmt="genbank") is True
    assert editor.recover_autosave() is None


def test_editor_reset_autosave_dir_restores_default(qapp: QApplication, tmp_path: Path) -> None:
    from primut_plasmid_editor.widgets.editor import DEFAULT_AUTOSAVE_DIR

    editor = PlasmidEditorWidget()
    editor.set_autosave_dir(tmp_path)
    assert editor.autosave.recovery_path == tmp_path / "recovery.json"
    editor.reset_autosave_dir()
    assert editor.autosave.recovery_path == DEFAULT_AUTOSAVE_DIR / "recovery.json"


def test_editor_theme_is_exported_from_package_root() -> None:
    from primut_plasmid_editor import __all__

    assert "EditorTheme" in __all__
    assert isinstance(EditorTheme(), EditorTheme)


def test_editor_sequence_caret_scrolls_into_view(qapp: QApplication) -> None:
    editor = PlasmidEditorWidget()
    editor.resize(900, 600)
    editor.show()
    editor.set_document(PlasmidDocument.from_sequence("big", "ATGAAATAG" * 1250))
    editor._tabs.setCurrentIndex(2)
    qapp.processEvents()
    editor._sequence_view.set_caret(9000)
    qapp.processEvents()
    assert editor._sequence_scroll.verticalScrollBar().value() > 0
