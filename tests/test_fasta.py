"""Tests for primut.io.fasta."""

from __future__ import annotations

from pathlib import Path

import pytest

from primut.io.fasta import read_fasta, read_fasta_first, write_fasta


class TestFasta:
    def test_write_and_read(self, tmp_path: Path) -> None:
        path = tmp_path / "seq.fasta"
        write_fasta([("seq1", "ATGAAATAG"), ("seq2", "GCTAGC")], path)
        records = read_fasta(path)
        assert len(records) == 2
        assert records[0] == ("seq1", "ATGAAATAG")
        assert records[1] == ("seq2", "GCTAGC")

    def test_read_first(self, tmp_path: Path) -> None:
        path = tmp_path / "seq.fasta"
        write_fasta([("seq1", "ATGAAATAG"), ("seq2", "GCTAGC")], path)
        header, seq = read_fasta_first(path)
        assert header == "seq1"
        assert seq == "ATGAAATAG"

    def test_read_first_empty(self, tmp_path: Path) -> None:
        path = tmp_path / "empty.fasta"
        path.write_text("", encoding="utf-8")
        with pytest.raises(ValueError):
            read_fasta_first(path)

    def test_roundtrip_preserves(self, tmp_path: Path) -> None:
        path = tmp_path / "rt.fasta"
        original = [("a", "ATGC"), ("b", "GGCC"), ("c", "TTTT")]
        write_fasta(original, path)
        assert read_fasta(path) == original
