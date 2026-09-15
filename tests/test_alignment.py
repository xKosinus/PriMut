"""Tests for primut.core.alignment."""

from __future__ import annotations

from primut.core.alignment import (
    align_proteins,
    find_mutations_from_alignment,
    needleman_wunsch,
)


class TestAlign:
    def test_identical(self) -> None:
        a, b, score = align_proteins("MKSWT", "MKSWT")
        assert a.replace("-", "") == "MKSWT"
        assert b.replace("-", "") == "MKSWT"
        assert score > 0

    def test_empty(self) -> None:
        a, b, score = align_proteins("", "MK")
        assert a == ""
        assert score == 0.0

    def test_needleman_wunsch(self) -> None:
        a, b, score = needleman_wunsch("ACGT", "ACGT")
        assert score > 0


class TestFindMutations:
    def test_identical_no_mutations(self) -> None:
        mutations, identity, n = find_mutations_from_alignment("MKSWT", "MKSWT")
        assert mutations == []
        assert identity == 1.0
        assert n == 5

    def test_substitution(self) -> None:
        mutations, identity, n = find_mutations_from_alignment("MKSWT", "MKSWF")
        assert len(mutations) == 1
        assert mutations[0].startswith("T")
        assert mutations[0].endswith("F")
        assert n == 5
        assert identity < 1.0

    def test_multiple_substitutions(self) -> None:
        mutations, identity, _ = find_mutations_from_alignment("MKSWE", "MKSWA")
        assert len(mutations) == 1
