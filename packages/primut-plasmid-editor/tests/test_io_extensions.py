"""Extension dispatch tests: GenBank aliases, case-insensitivity, and dialog filters."""

from __future__ import annotations

from pathlib import Path

import pytest
from primut_plasmid_editor.io import GENBANK_EXTENSIONS, open_document
from primut_plasmid_editor.io.genbank import write_genbank
from primut_plasmid_editor.model.document import PlasmidDocument
from primut_plasmid_editor.widgets.editor import OPEN_PLASMID_FILTER

FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


@pytest.mark.parametrize("extension", [".gb", ".gbk", ".genbank", ".gbf", ".gbff", ".seq", ".GB", ".GBFF", ".SEQ"])
def test_genbank_aliases_open(tmp_path: Path, extension: str) -> None:
    """Common GenBank extensions, including uppercase, open as GenBank."""
    path = tmp_path / f"p{extension}"
    path.write_bytes(FIXTURE.read_bytes())
    document = open_document(path)
    assert len(document.sequence) == 27


def test_genbank_extensions_constant_covers_aliases() -> None:
    """The declared GenBank extension set includes the common aliases."""
    for extension in (".gb", ".gbk", ".genbank", ".gbf", ".gbff", ".seq"):
        assert extension in GENBANK_EXTENSIONS


def test_uppercase_roundtrip_save_and_open(tmp_path: Path) -> None:
    """An uppercase extension writes and re-opens without a case mismatch."""
    document = PlasmidDocument.from_sequence("p", "ATGAAATAGATGAAATAG")
    path = write_genbank(document, tmp_path / "p.GB")
    assert open_document(path).sequence == document.sequence


def test_dialog_filter_lists_uppercase_and_all_files() -> None:
    """The open filter covers uppercase extensions and an all-files fallback."""
    assert "*.GB" in OPEN_PLASMID_FILTER
    assert "*.gbf" in OPEN_PLASMID_FILTER
    assert OPEN_PLASMID_FILTER.endswith("All files (*)")
