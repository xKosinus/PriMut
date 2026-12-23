"""Tests for primut.core.mutation."""

from __future__ import annotations

import pytest

from primut.core.mutation import (
    apply_mutations,
    count_nt_changes,
    merge_close_mutations,
    mutation_position,
    mutation_to_string,
    natural_sort_key,
    normalize_mutations,
    parse_mutation,
    split_by_max_nt_changes,
    validate_mutation,
    variant_key,
)


class TestParseMutation:
    def test_valid(self) -> None:
        assert parse_mutation("A123B") == ("A", 123, "B")

    def test_whitespace(self) -> None:
        assert parse_mutation("  N123G  ") == ("N", 123, "G")

    def test_invalid(self) -> None:
        with pytest.raises(ValueError):
            parse_mutation("ABC")

    def test_to_string(self) -> None:
        assert mutation_to_string(("N", 123, "G")) == "N123G"


class TestHelpers:
    def test_position(self) -> None:
        assert mutation_position("A123B") == 123
        assert mutation_position("XYZ") == 0

    def test_natural_sort_key(self) -> None:
        items = ["A10", "A2", "A1"]
        assert sorted(items, key=natural_sort_key) == ["A1", "A2", "A10"]

    def test_normalize(self) -> None:
        assert normalize_mutations(["N123G", "A1B"]) == ["A1B", "N123G"]

    def test_variant_key(self) -> None:
        assert variant_key(["N123G", "A1B"]) == "A1B,N123G"


class TestValidate:
    def test_match(self) -> None:
        validate_mutation(("K", 2, "N"), "K")

    def test_mismatch(self) -> None:
        with pytest.raises(ValueError):
            validate_mutation(("K", 2, "N"), "A")


class TestMerge:
    def test_close_mutations_merged(self) -> None:
        muts = [("A", 1, "B"), ("C", 2, "D")]
        groups = merge_close_mutations(muts, max_distance_nt=21)
        assert len(groups) == 1
        assert len(groups[0]) == 2

    def test_far_mutations_split(self) -> None:
        muts = [("A", 1, "B"), ("C", 20, "D")]
        groups = merge_close_mutations(muts, max_distance_nt=21)
        assert len(groups) == 2

    def test_empty(self) -> None:
        assert merge_close_mutations([]) == []


class TestSplitAndCount:
    def test_count_zero_for_same(self) -> None:
        dna = "ATGAAAGCTTCTACGAGTTGAG"
        assert count_nt_changes(dna, [("K", 2, "K")]) == 0

    def test_count_positive(self) -> None:
        dna = "ATGAAAGCTTCTACGAGTTGAG"
        # K->N at position 2 (AAG -> AAC, 1 nt change)
        changes = count_nt_changes(dna, [("K", 2, "N")])
        assert changes >= 1

    def test_split(self) -> None:
        dna = "ATGAAAGCTTCTACGAGTTGAG"
        groups = split_by_max_nt_changes(dna, [("K", 2, "N")], max_nt_changes=6)
        assert len(groups) == 1

    def test_apply(self) -> None:
        dna = "ATGAAAGCTTCTACGAGTTGAG"
        mutated = apply_mutations(dna, [("K", 2, "N")])
        assert mutated != dna

    def test_out_of_range_mutation_does_not_extend(self) -> None:
        """A mutation whose offset lands past the end must not change the length."""
        dna = "ATGAAAGCT"  # 3 codons
        # Position 10 with a 30-codon flank offset lands far beyond the sequence.
        mutated = apply_mutations(dna, [("K", 10, "N")], flank_size_codons=30)
        assert len(mutated) == len(dna)
        # count_nt_changes must not raise a zip() length error.
        assert count_nt_changes(dna, [("K", 10, "N")], flank_size_codons=30) == 0


def test_apply_mutations_in_cds_counts_codons_from_the_cds_start() -> None:
    from primut.core.mutation import apply_mutations, apply_mutations_in_cds, parse_mutation

    flank = "GGGGGGGGGGGG"
    cds = "ATGAAACTTTAA"
    plasmid = flank + cds + flank
    mutated = apply_mutations_in_cds(plasmid, [parse_mutation("K2N")], len(flank), len(flank) + len(cds))
    changed = [i for i, (a, b) in enumerate(zip(plasmid, mutated, strict=True)) if a != b]
    assert changed and all(len(flank) + 3 <= i < len(flank) + 6 for i in changed)
    # Applied to the whole plasmid (the old behaviour) the change lands in the flank.
    whole = apply_mutations(plasmid, [parse_mutation("K2N")], 0)
    assert whole != mutated


def test_apply_mutations_in_cds_minus_strand_and_invalid_cds() -> None:
    from primut.core.mutation import apply_mutations_in_cds, parse_mutation
    from primut.core.sequence import reverse_complement

    flank = "CCCCCCCCCCCC"
    cds = "ATGAAACTTTAA"
    plus = flank + cds + flank
    minus = flank + reverse_complement(cds) + flank
    mutation = [parse_mutation("K2N")]
    start, end = len(flank), len(flank) + len(cds)
    on_plus = apply_mutations_in_cds(plus, mutation, start, end, 1)
    on_minus = apply_mutations_in_cds(minus, mutation, start, end, -1)
    assert on_minus[start:end] == reverse_complement(on_plus[start:end])
    assert apply_mutations_in_cds(plus, mutation, end, start) == plus  # invalid CDS: unchanged
    assert apply_mutations_in_cds(plus, [], start, end) == plus
