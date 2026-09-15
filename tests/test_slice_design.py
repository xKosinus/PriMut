"""Tests for primut.core.slice_design."""

from __future__ import annotations

import pytest

from primut.core.slice_design import SLiCEFragment, SLiCEPrimer, SLiCEPrimerDesigner


class TestDesigner:
    def test_find_overlap(self) -> None:
        d = SLiCEPrimerDesigner()
        seq1 = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
        seq2 = "CTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
        overlap, length, tm = d.find_optimal_overlap(seq1, seq2)
        assert overlap
        assert length >= d.overlap_min_len
        assert tm > 0

    def test_no_overlap_raises(self) -> None:
        d = SLiCEPrimerDesigner()
        with pytest.raises(ValueError):
            d.find_optimal_overlap("AAAAAAAAAAAAAA", "CCCCCCCCCCCCCC")

    def test_design_primers(self) -> None:
        d = SLiCEPrimerDesigner()
        seq1 = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
        frag = SLiCEFragment("A", 0, len(seq1), seq1)
        primers = d.design_primers([frag], circular=True)
        assert len(primers) >= 1
        assert all(isinstance(p, SLiCEPrimer) for p in primers)

    def test_design_no_fragments(self) -> None:
        d = SLiCEPrimerDesigner()
        with pytest.raises(ValueError):
            d.design_primers([])

    def test_validate_assembly(self) -> None:
        d = SLiCEPrimerDesigner()
        seq = "AGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG"
        frag = SLiCEFragment("A", 0, len(seq), seq)
        issues = d.validate_assembly([frag], circular=True)
        assert isinstance(issues, dict)
        assert set(issues) == {"short_fragments", "low_tm_overlaps", "high_tm_overlaps"}
