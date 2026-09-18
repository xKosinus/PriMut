"""Tests for sequence sanitisation, detection, translation, and retrieval."""

from __future__ import annotations

import pytest

from primut.core.fetch import _parse_uniprot_sq
from primut.core.sequence import (
    detect_sequence_type,
    sanitize_sequence,
    translate_dna_to_protein,
)


class TestSanitize:
    def test_strips_fasta_header_and_whitespace(self) -> None:
        raw = ">wt\nATG AAA \nAGC TCT\nACG AGT"
        assert sanitize_sequence(raw, alphabet="ACGT") == "ATGAAAAGCTCTACGAGT"

    def test_empty(self) -> None:
        assert sanitize_sequence("", alphabet="ACGT") == ""
        assert sanitize_sequence("   \n", alphabet="ACGT") == ""

    def test_drops_disallowed_chars(self) -> None:
        # N and other non-ACGT characters are dropped.
        assert sanitize_sequence("ATGNAC", alphabet="ACGT") == "ATGAC"

    def test_rna_allowed(self) -> None:
        assert sanitize_sequence("AUGAAA", alphabet="ACGTU") == "AUGAAA"


class TestDetect:
    def test_nucleotide(self) -> None:
        assert detect_sequence_type("ACGT") == "nucleotide"
        assert detect_sequence_type("ACGTAU") == "nucleotide"

    def test_nucleotide_with_header(self) -> None:
        # A FASTA header must not pollute the decision.
        assert detect_sequence_type(">wt\nATGAAAAGCTCTACGAGT") == "nucleotide"
        assert detect_sequence_type(">HBB\nMVHLTPEEKS") == "protein"

    def test_protein(self) -> None:
        assert detect_sequence_type("MKTLPVWY") == "protein"
        assert detect_sequence_type("MK") == "protein"

    def test_unknown(self) -> None:
        assert detect_sequence_type("") == "unknown"
        assert detect_sequence_type("12345") == "unknown"


class TestTranslate:
    def test_plain_dna(self) -> None:
        assert translate_dna_to_protein("ATGAAATGA") == "MK*"

    def test_dna_with_header_and_whitespace(self) -> None:
        # The crash case: a pasted plain DNA sequence with a header + whitespace
        # must translate without raising.
        result = translate_dna_to_protein(">wt\nATG AAA \nAGC TCT\nACG AGT")
        assert result == "MKSSTS"

    def test_rna(self) -> None:
        assert translate_dna_to_protein("AUGAAAUGA") == "MK*"

    def test_empty_raises(self) -> None:
        with pytest.raises(ValueError):
            translate_dna_to_protein("   \n  ")

    def test_configurable_table(self) -> None:
        # The standard (11) and vertebrate-mitochondrion (2) tables differ for
        # some codons; both should translate without error.
        assert translate_dna_to_protein("ATGAAATGA", table=11) == "MK*"
        assert translate_dna_to_protein("ATGAAATGA", table=2)  # just must not raise


class TestUniProtParse:
    def test_parse_sq_field(self) -> None:
        # A synthetic entry whose SQ sequence is exactly 30 aa (matches the header).
        seq_body = "MVHLTPEEKS" * 3  # 30 characters
        flatfile = (
            "ID   TEST_HUMAN              Reviewed;          30 AA.\n"
            "AC   P00001;\n"
            f"SQ   SEQUENCE   30 AA;  3000 MW;  ABCDEF1234567890 CRC64;\n"
            f"     {seq_body}\n"
            "//\n"
        )
        seq = _parse_uniprot_sq(flatfile)
        assert len(seq) == 30
        assert seq.startswith("MVHLTPEEKS")
        assert seq == seq_body

    def test_parse_sq_missing_raises(self) -> None:
        with pytest.raises(ValueError):
            _parse_uniprot_sq("ID   FOO\nAC   XXX\n//\n")

    def test_parse_sq_empty_length(self) -> None:
        with pytest.raises(ValueError):
            _parse_uniprot_sq("SQ   SEQUENCE   0 AA;\n//\n")
