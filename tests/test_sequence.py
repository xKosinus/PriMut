"""Tests for primut.core.sequence."""

from __future__ import annotations

from primut.core.sequence import (
    GENETIC_CODE,
    aa_to_codons,
    best_codon,
    calculate_gc_content,
    calculate_tm,
    check_gc_content,
    get_three_letter_code,
    primer3_available,
    reverse_complement,
    translate_dna_to_protein,
)


class TestReverseComplement:
    def test_simple(self) -> None:
        assert reverse_complement("ATGC") == "GCAT"

    def test_lowercase(self) -> None:
        assert reverse_complement("atgc") == "GCAT"

    def test_mixed_case(self) -> None:
        assert reverse_complement("ATGCatgc") == "GCATGCAT"

    def test_empty(self) -> None:
        assert reverse_complement("") == ""

    def test_palindrome(self) -> None:
        assert reverse_complement("GGCC") == "GGCC"


class TestTranslate:
    def test_met_stop(self) -> None:
        assert translate_dna_to_protein("ATGAAATAG") == "MK*"

    def test_starts_with_met(self) -> None:
        assert translate_dna_to_protein("ATG").startswith("M")


class TestGCContent:
    def test_50_percent(self) -> None:
        assert calculate_gc_content("ATGC") == 50.0

    def test_all_gc(self) -> None:
        assert calculate_gc_content("GGCC") == 100.0

    def test_empty(self) -> None:
        assert calculate_gc_content("") == 0.0

    def test_check_optimal(self) -> None:
        gc, status, warning = check_gc_content("ATGC")
        assert status == "optimal"
        assert warning == ""

    def test_check_acceptable(self) -> None:
        # 65% GC
        seq = "G" * 13 + "A" * 7
        gc, status, warning = check_gc_content(seq)
        assert status == "acceptable"
        assert warning != ""

    def test_check_too_high(self) -> None:
        seq = "G" * 80
        gc, status, warning = check_gc_content(seq)
        assert status == "warning"

    def test_check_too_low(self) -> None:
        seq = "AT" * 40
        gc, status, warning = check_gc_content(seq)
        assert status == "warning"


class TestTm:
    def test_returns_float(self) -> None:
        value = calculate_tm("ATGCATGCATGCATGCATGCATGC")
        assert isinstance(value, float)

    def test_empty(self) -> None:
        assert calculate_tm("") == 0.0

    def test_primer3_available(self) -> None:
        assert isinstance(primer3_available(), bool)


class TestCodons:
    def test_genetic_code_size(self) -> None:
        assert len(GENETIC_CODE) == 64

    def test_aa_to_codons(self) -> None:
        codons = aa_to_codons()["K"]
        assert "AAA" in codons
        assert "AAG" in codons

    def test_best_codon_prefers_original(self) -> None:
        assert best_codon("K", "AAA") == "AAA"

    def test_best_codon_switches(self) -> None:
        # TTT is a stop codon, not Lys; should switch to a Lys codon.
        result = best_codon("K", "TTT")
        assert GENETIC_CODE[result] == "K"

    def test_three_letter(self) -> None:
        assert get_three_letter_code("A") == "Ala"
        assert get_three_letter_code("Z") == "Xxx"


class TestTemplateHelpers:
    def test_template_valid(self, template_dna: str) -> None:
        assert len(template_dna) % 3 == 0
        assert template_dna[30:33] == "ATG"
