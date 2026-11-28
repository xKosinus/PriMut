from __future__ import annotations

import struct
from pathlib import Path

from primut_plasmid_editor.io.genbank import read_genbank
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
