"""Tests for codon overrides in core.mutation."""

from __future__ import annotations


def test_apply_mutations_uses_codon_override() -> None:
    from primut.core.mutation import apply_mutations

    seq = "ATGAAATAG"
    mutated = apply_mutations(seq, [("K", 2, "N")], 0, codon_overrides={2: "AAC"})
    assert mutated[3:6] == "AAC"


def test_apply_mutations_default_uses_best_codon() -> None:
    from primut.core.mutation import apply_mutations
    from primut.core.sequence import best_codon

    seq = "ATGAAATAG"
    default = apply_mutations(seq, [("K", 2, "N")], 0)
    assert default[3:6] == best_codon("N", "AAA")


def test_count_nt_changes_honours_override() -> None:
    from primut.core.mutation import count_nt_changes

    seq = "ATGAAATAG"
    # AAA -> AAC is one nucleotide change.
    assert count_nt_changes(seq, [("K", 2, "N")], 0, codon_overrides={2: "AAC"}) == 1
