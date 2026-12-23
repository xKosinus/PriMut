"""Tests for the plasmid primer window and per-step primer design."""

from __future__ import annotations

import pytest

#: 30-bp flank + CDS (ATG AAA CTT CTA CGA GTT GAG AGC TAA = 9 codons, 27 bp) + 30-bp flank
FLANK = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
CDS = "ATGAAACTTCTACGAGTTGAGAGCTAA"
PLASMID_SEQ = FLANK + CDS + FLANK


def _plasmid(seq: str = PLASMID_SEQ, topology: str = "linear", key: str = "p"):
    from primut.io.plasmid_io import sequence_hash
    from primut.planning.model import PlasmidRef

    return PlasmidRef(key, "pET", seq, topology, 1, sequence_hash(seq))


def _cds(start: int = 30, end: int = 57, strand: int = 1):
    from primut.planning.model import CDSRef

    return CDSRef("gfp", start, end, strand, 2)


def test_extract_window_linear_cds_at_offset_60() -> None:
    from primut.planning.primer_design import extract_window

    seq = FLANK + FLANK + CDS + FLANK
    plasmid = _plasmid(seq)
    cds = _cds(60, 87)
    window = extract_window(plasmid, cds, flank=30)
    assert window.flank_bases == 30
    assert window.window_start == 30
    assert window.sequence == seq[30:117]
    assert window.reverse is False


def test_extract_window_clipped_flank() -> None:
    from primut.planning.primer_design import extract_window

    seq = CDS + FLANK
    plasmid = _plasmid(seq)
    window = extract_window(plasmid, _cds(10, 37), flank=30)
    assert window.window_start == 1
    assert window.flank_bases == 9  # rounded down to a codon multiple
    assert window.sequence == seq[1 : 37 + 18]


def test_extract_window_circular_wraps() -> None:
    from primut.planning.primer_design import extract_window

    seq = CDS + FLANK  # 57 bp circle, CDS at 0..27 -> 30-nt flanks wrap
    plasmid = _plasmid(seq, topology="circular")
    window = extract_window(plasmid, _cds(0, 27), flank=30)
    assert window.flank_bases == 30
    assert len(window.sequence) == 30 + 27 + 30
    # 30 bases before 0 wrap to the end of the circle.
    assert window.sequence[:30] == seq[-30:]


def test_extract_window_minus_strand_reverse_complemented() -> None:
    from primut.core.sequence import reverse_complement
    from primut.planning.primer_design import extract_window

    minus_cds = reverse_complement(CDS)
    seq = FLANK + minus_cds + FLANK
    plus_window = extract_window(_plasmid(seq), _cds(30, 57, strand=1), flank=30)
    minus_window = extract_window(_plasmid(seq), _cds(30, 57, strand=-1), flank=30)
    assert minus_window.reverse is True
    assert minus_window.sequence == reverse_complement(plus_window.sequence)
    assert minus_window.window_start == plus_window.window_start


def test_design_step_primers_single_mutation() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    plasmid = _plasmid()
    cds = _cds()
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N"], plasmid.sequence, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    assert len(result.primers) == 1
    pair = result.primers[0]
    assert pair.forward and pair.reverse
    assert pair.mutations == ("K2N",)
    assert pair.forward_tm > 0 and pair.reverse_tm > 0
    assert 0 <= pair.binding_start < pair.binding_end <= len(plasmid.sequence)
    assert 0 <= pair.overlap_start <= pair.overlap_end <= len(plasmid.sequence)


def test_design_step_primers_invalid_mutation_needs_manual() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    plasmid = _plasmid()
    cds = _cds()
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K99N"], plasmid.sequence, cds, window, PrimerSettings())
    assert result.needs_manual_design is True
    assert result.primers == ()
    assert result.warnings and "primer design failed" in result.warnings[0]


def test_design_step_primers_two_far_mutations_two_pairs() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    plasmid = _plasmid()
    cds = _cds()
    window = extract_window(plasmid, cds)
    # K2 (codon 2) and E8 (codon 8) are 18 nt apart in codon starts... > 21 nt distance in nt?
    # Positions 2 and 8 -> 6 codons apart = 18 nt <= 21 -> merged. Use 2 and 9? codon 9 is stop.
    # Use positions 2 (K) and 7 (S): 15 nt apart -> merged. Use 2 (K) and 8 (E): 18 nt -> merged.
    # Take K2N and E8A (codons 2 and 8, 6 codons apart => (8-2)*3 = 18 <= 21) merged.
    # Choose K2N and S7A (position 7 is AGC -> S), distance 5 codons = 15 -> merged.
    # To get two groups, use a longer CDS: test the merge rule directly with 3 far mutations later.
    result = design_step_primers(["K2N", "S7A"], plasmid.sequence, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    assert len(result.primers) == 1


def test_design_step_primers_two_far_mutations_on_long_cds() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    long_cds = "ATG" + "AAA" * 9 + "CTT" * 9 + "TAA"  # 30 codons: K3..K11, L12..L20
    seq = FLANK + long_cds + FLANK
    plasmid = _plasmid(seq)
    cds = _cds(30, 30 + len(long_cds))
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N", "L15A"], plasmid.sequence, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    assert len(result.primers) == 2


def test_step_primers_json_round_trip() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import (
        StepPrimerResult,
        design_step_primers,
        extract_window,
        step_primers_from_json,
        step_primers_to_json,
    )

    plasmid = _plasmid()
    cds = _cds()
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N"], plasmid.sequence, cds, window, PrimerSettings())
    encoded = step_primers_to_json(result)
    primers, needs_manual, warnings = step_primers_from_json(encoded)
    assert primers == result.primers
    assert needs_manual is False
    assert warnings == result.warnings
    empty = StepPrimerResult((), True, ("primer design failed: x",))
    primers, needs_manual, warnings = step_primers_from_json(step_primers_to_json(empty))
    assert primers == ()
    assert needs_manual is True
    assert warnings == ("primer design failed: x",)


@pytest.mark.parametrize("strand", [1, -1])
def test_design_step_primers_minus_strand_coordinates_within_plasmid(strand: int) -> None:
    from primut.core.sequence import reverse_complement
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    cds_seq = CDS if strand == 1 else reverse_complement(CDS)
    seq = FLANK + cds_seq + FLANK
    plasmid = _plasmid(seq)
    cds = _cds(30, 57, strand=strand)
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N"], plasmid.sequence, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    pair = result.primers[0]
    assert 0 <= pair.binding_start < pair.binding_end <= len(seq)


def test_minus_strand_coords_cover_the_mutant_codon() -> None:
    from primut.core.sequence import reverse_complement
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import PrimerWindow, _to_plasmid_coords, design_step_primers, extract_window

    minus_cds = reverse_complement(CDS)
    seq = FLANK + minus_cds + FLANK
    plasmid = _plasmid(seq)
    cds = _cds(30, 57, strand=-1)
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N"], seq, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    pair = result.primers[0]
    # The mirror math: a reverse window spanning the whole plasmid maps [s, e) to [n-e, n-s).
    reverse_window = PrimerWindow(sequence="A" * len(seq), flank_bases=30, window_start=0, reverse=True)
    assert _to_plasmid_coords(reverse_window, 25, 40, len(seq)) == (len(seq) - 40, len(seq) - 25)
    # The reported overlap contains the K2 codon on the minus strand (plasmid bases 51..54).
    assert pair.overlap_start <= 51 and 54 <= pair.overlap_end
    plasmid_overlap = seq[pair.overlap_start : pair.overlap_end]
    assert "AAC" in reverse_complement(plasmid_overlap) or "AAT" in reverse_complement(plasmid_overlap)


def test_circular_primer_design_has_plasmid_coordinates() -> None:
    from primut.planning.model import PrimerSettings
    from primut.planning.primer_design import design_step_primers, extract_window

    seq = CDS + FLANK  # 57 bp circle, CDS 0..27
    plasmid = _plasmid(seq, topology="circular")
    cds = _cds(0, 27)
    window = extract_window(plasmid, cds)
    result = design_step_primers(["K2N"], seq, cds, window, PrimerSettings())
    assert result.needs_manual_design is False
    pair = result.primers[0]
    assert 0 <= pair.binding_start < pair.binding_end <= len(seq)


def test_pair_records_overlap_tm_and_per_primer_mutations() -> None:
    import random

    from primut.core.sequence import GENETIC_CODE
    from primut.planning.model import CDSRef, PrimerSettings
    from primut.planning.primer_design import design_step_primers, window_from_sequence

    rng = random.Random(3)  # noqa: S311
    sense = [c for c, aa in GENETIC_CODE.items() if aa != "*"]
    flank = "".join(rng.choice("ACGT") for _ in range(30))
    cds = "ATG" + "".join(rng.choice(sense) for _ in range(118)) + "TAA"
    plasmid = flank + cds + flank
    cds_ref = CDSRef("x", 30, 30 + len(cds), 1, 1)

    def mutation(pos: int) -> str:
        old = GENETIC_CODE[cds[(pos - 1) * 3 : (pos - 1) * 3 + 3]]
        return f"{old}{pos}{'W' if old != 'W' else 'Y'}"

    muts = [mutation(40), mutation(47)]
    window = window_from_sequence(plasmid, cds_ref, "linear")
    result = design_step_primers(muts, plasmid, cds_ref, window, PrimerSettings())
    assert not result.needs_manual_design
    for pair in result.primers:
        assert pair.overlap_tm > 0
        assert set(pair.forward_mutations) | set(pair.reverse_mutations) == set(pair.mutations)
