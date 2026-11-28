from __future__ import annotations

from pathlib import Path

from primut_plasmid_editor.io.genbank import read_genbank
from primut_plasmid_editor.widgets.editor import PlasmidEditorWidget
from PySide6.QtWidgets import QApplication

FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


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
