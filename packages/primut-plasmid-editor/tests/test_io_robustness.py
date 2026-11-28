"""Record id, atomic save, multi-record, and join order I/O tests."""

from __future__ import annotations

from pathlib import Path

import pytest
from Bio import SeqIO
from primut_plasmid_editor.io._atomic import (
    FALLBACK_RECORD_ID,
    MAX_RECORD_ID_LENGTH,
    MULTI_RECORD_MESSAGE,
    atomic_write_path,
    sanitize_record_id,
)
from primut_plasmid_editor.io.fasta import read_fasta, write_fasta
from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.io.native_json import read_native, write_native
from primut_plasmid_editor.model.annotations import Annotation
from primut_plasmid_editor.model.document import PlasmidDocument

SPACED_NAME = "pET-28a (+) my plasmid"


def _doc(name: str = SPACED_NAME, sequence: str = "ATGAAATAGATGAAATAG") -> PlasmidDocument:
    return PlasmidDocument.from_sequence(name, sequence, topology="linear")


@pytest.mark.parametrize(
    ("name", "expected"),
    (
        (SPACED_NAME, "pET-28a_(+)_my_p"),
        ("pGen", "pGen"),
        ("  lead\tand\nnewline  ", "lead_and_newline"),
        ("   ", FALLBACK_RECORD_ID),
        ("", FALLBACK_RECORD_ID),
    ),
)
def test_sanitize_record_id_replaces_whitespace_truncates_and_falls_back(name: str, expected: str) -> None:
    assert sanitize_record_id(name) == expected
    assert " " not in sanitize_record_id(name)
    assert len(sanitize_record_id(name)) <= MAX_RECORD_ID_LENGTH


def test_write_genbank_succeeds_with_whitespace_name_and_reads_back_clean(tmp_path: Path) -> None:
    doc = _doc()
    out = write_genbank(doc, tmp_path / "out.gb")
    # Biopython rejects whitespace in a LOCUS id; the write must not raise.
    reopened = read_genbank(out)
    assert " " not in reopened.name
    assert reopened.name == sanitize_record_id(SPACED_NAME)
    assert reopened.sequence == doc.sequence
    record = SeqIO.read(out, "genbank")
    assert record.description == SPACED_NAME


def test_write_fasta_succeeds_with_whitespace_name(tmp_path: Path) -> None:
    doc = _doc()
    out = write_fasta(doc, tmp_path / "out.fa")
    reopened = read_fasta(out)
    assert reopened.name == sanitize_record_id(SPACED_NAME)
    assert reopened.sequence == doc.sequence


def test_failed_genbank_save_keeps_original_bytes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "keep.gb"
    target.write_bytes(b"original bytes")

    def explode(*_args: object, **_kwargs: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("primut_plasmid_editor.io.genbank.SeqIO.write", explode)
    with pytest.raises(OSError, match="disk full"):
        write_genbank(_doc(), target)
    assert target.read_bytes() == b"original bytes"
    assert [path.name for path in tmp_path.iterdir()] == ["keep.gb"]


def test_failed_fasta_save_keeps_original_bytes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "keep.fa"
    target.write_bytes(b">orig\nAAAA\n")

    def explode(*_args: object, **_kwargs: object) -> None:
        raise OSError("disk full")

    monkeypatch.setattr("primut_plasmid_editor.io.fasta.SeqIO.write", explode)
    with pytest.raises(OSError, match="disk full"):
        write_fasta(_doc(), target)
    assert target.read_bytes() == b">orig\nAAAA\n"
    assert sorted(path.name for path in tmp_path.iterdir()) == ["keep.fa"]


def test_failed_native_save_keeps_original_bytes(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    target = tmp_path / "keep.json"
    target.write_text("original json", encoding="utf-8")

    def explode(*_args: object, **_kwargs: object) -> str:
        raise OSError("disk full")

    monkeypatch.setattr("primut_plasmid_editor.io.native_json.document_to_json", explode)
    with pytest.raises(OSError, match="disk full"):
        write_native(_doc(), target)
    assert target.read_text(encoding="utf-8") == "original json"
    assert sorted(path.name for path in tmp_path.iterdir()) == ["keep.json"]


def test_successful_save_replaces_target_without_leftover_temp(tmp_path: Path) -> None:
    target = tmp_path / "out.json"
    target.write_text("stale", encoding="utf-8")
    doc = _doc()
    write_native(doc, target)
    assert read_native(target) == doc
    assert sorted(path.name for path in tmp_path.iterdir()) == ["out.json"]


def test_atomic_write_path_creates_parent_directories(tmp_path: Path) -> None:
    target = tmp_path / "nested" / "dir" / "out.json"
    with atomic_write_path(target) as temp:
        temp.write_text("data", encoding="utf-8")
    assert target.read_text(encoding="utf-8") == "data"


def test_read_multi_record_fasta_raises_clear_error(tmp_path: Path) -> None:
    path = tmp_path / "multi.fa"
    path.write_text(">a\nATG\n>b\nCCC\n", encoding="utf-8")
    with pytest.raises(ValueError) as info:
        read_fasta(path)
    assert str(info.value) == MULTI_RECORD_MESSAGE


def test_read_multi_record_genbank_raises_clear_error(tmp_path: Path) -> None:
    first = write_genbank(_doc(), tmp_path / "one.gb").read_text()
    path = tmp_path / "multi.gb"
    path.write_text(first + first, encoding="utf-8")
    with pytest.raises(ValueError) as info:
        read_genbank(path)
    assert str(info.value) == MULTI_RECORD_MESSAGE


def test_origin_crossing_join_is_normalized_to_sorted_segments(tmp_path: Path) -> None:
    # join(21..30, 1..10) crosses the origin: the biological order starts at
    # position 20, but the model stores sorted segments (Phase 1 limitation).
    body = (
        "LOCUS       wrap                      30 bp    DNA     circular BCT 28-NOV-2026\n"
        "DEFINITION  Origin-crossing join.\n"
        "ACCESSION   wrap\n"
        "VERSION     wrap.1\n"
        "FEATURES             Location/Qualifiers\n"
        "     misc_feature    join(21..30,1..10)\n"
        '                     /label="wrapped"\n'
        "ORIGIN\n"
        "        1 atgaaataga tgaaatagat gaaatagatg\n"
        "//\n"
    )
    path = tmp_path / "wrap.gb"
    path.write_text(body)
    doc = read_genbank(path)
    annotation = doc.get_annotation("misc-feature-0")
    assert isinstance(annotation, Annotation)
    assert [(segment.start, segment.end) for segment in annotation.segments] == [(0, 10), (20, 30)]
    # Export keeps the sorted (normalized) order rather than the file's join order.
    out = write_genbank(doc, tmp_path / "wrap_out.gb")
    record = SeqIO.read(out, "genbank")
    feature = next(feature for feature in record.features if feature.type == "misc_feature")
    assert str(feature.location).startswith("join")
    assert [(int(part.start), int(part.end)) for part in feature.location.parts] == [(0, 10), (20, 30)]
