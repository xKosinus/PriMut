"""
Pairwise protein alignment and mutation extraction for PriMut.

Alignment delegates to ``biopython``'s :class:`Bio.Align.PairwiseAligner`;
PriMut adds only the mutation-extraction wrapper.
"""

from __future__ import annotations

from Bio.Align import PairwiseAligner, substitution_matrices


def _make_aligner() -> PairwiseAligner:
    """Return a global protein aligner with a simple substitution scheme."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -1.0
    aligner.extend_gap_score = -0.5
    return aligner


def align_proteins(ref: str, variant: str) -> tuple[str, str, float]:
    """
    Globally align ``variant`` against ``ref``.

    :param ref: the reference protein sequence.
    :param variant: the variant protein sequence.
    :return: ``(aligned_ref, aligned_variant, score)``.
    """
    if not ref or not variant:
        return ref, variant, 0.0
    aligner = _make_aligner()
    alignments = aligner.align(ref, variant)
    best = alignments[0]
    return str(best[0]), str(best[1]), float(best.score)


def needleman_wunsch(seq1: str, seq2: str) -> tuple[str, str, float]:
    """
    Globally align two sequences (Needleman-Wunsch via Biopython).

    :param seq1: the first sequence.
    :param seq2: the second sequence.
    :return: ``(aligned1, aligned2, score)``.
    """
    return align_proteins(seq1, seq2)


def find_mutations_from_alignment(ref: str, variant: str) -> tuple[list[str], float, int]:
    """
    Align ``variant`` against ``ref`` and extract point mutations.

    :param ref: the reference protein sequence.
    :param variant: the variant protein sequence.
    :return: ``(mutations, identity, n_aligned)`` where each mutation is a
        string like ``"K49R"`` (reference residue, 1-based reference position,
        variant residue), ``identity`` is the fraction of aligned positions that
        match (0-1), and ``n_aligned`` is the number of aligned (non-gap) positions.
    """
    aligned_ref, aligned_variant, _score = align_proteins(ref, variant)
    ref_pos = 0
    mutations: list[str] = []
    matched = 0
    n_aligned = 0
    for r, v in zip(aligned_ref, aligned_variant, strict=True):
        if r != "-":
            ref_pos += 1
        if r != "-" and v != "-":
            n_aligned += 1
            if r != v:
                mutations.append(f"{r}{ref_pos}{v}")
            else:
                matched += 1
    identity = matched / n_aligned if n_aligned else 0.0
    return mutations, identity, n_aligned
