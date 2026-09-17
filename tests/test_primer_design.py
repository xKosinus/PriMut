"""Tests for primut.core.primer_design."""

from __future__ import annotations

import pytest

from primut.core.mutation import parse_mutation
from primut.core.primer_design import PrimerGenerator, PrimerSet


class TestPrimerGenerator:
    def test_constants(self) -> None:
        gen = PrimerGenerator()
        assert gen.MIN_PRIMER_LEN == 30
        assert gen.MIN_EXTENSION_LEN == 15
        assert gen.TARGET_TM == 68.0
        assert gen.MAX_OVERLAP_LEN == 15
        assert gen.MAX_PRIMER_LEN == 45
        assert gen.MAX_MUT_NT == 6
        assert gen.MERGE_DIST_NT == 21

    def test_validity_ok(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        ok, problem = gen.check_sequence_validity(template_dna)
        assert ok
        assert problem is None

    def test_validity_empty(self) -> None:
        gen = PrimerGenerator()
        ok, problem = gen.check_sequence_validity("")
        assert not ok

    def test_validity_bad_length(self) -> None:
        gen = PrimerGenerator()
        ok, problem = gen.check_sequence_validity("ATGAAATAGAT")
        assert not ok
        assert problem is not None

    def test_validate_mutations_ok(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        gen.validate_mutations(template_dna, [["K2N"]])

    def test_validate_mutations_mismatch(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        with pytest.raises(ValueError):
            gen.validate_mutations(template_dna, [["A2N"]])

    def test_generate_single_primer_set(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        sets = gen.generate_primers(template_dna, ["K2N"])
        assert len(sets) >= 1
        first = sets[0]
        assert isinstance(first, PrimerSet)
        assert first.forward_primer
        assert first.reverse_primer
        assert first.forward_length == len(first.forward_primer)
        assert first.reverse_length == len(first.reverse_primer)
        assert first.set_id

    def test_generate_multiple_mutations(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        sets = gen.generate_primers(template_dna, ["K2N", "L3A"])
        assert len(sets) >= 1

    def test_primer_set_fields(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        sets = gen.generate_primers(template_dna, ["K2N"])
        ps = sets[0]
        # GC statuses should be one of the three valid values
        for status in (ps.forward_gc_status, ps.reverse_gc_status, ps.overlap_gc_status):
            assert status in ("optimal", "acceptable", "warning")

    def test_accepts_tuples(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        sets = gen.generate_primers(template_dna, [parse_mutation("K2N")])
        assert len(sets) >= 1

    def test_primer_set_roundtrip(self) -> None:
        ps = PrimerSet(
            set_id="A1B",
            depends_on=[],
            mutations=["A1B"],
            all_covered_mutations=["A1B"],
            overlap_sequence="ATGCATGC",
            overlap_tm=60.0,
            forward_primer="ATGCATGCATGC",
            reverse_primer="GCAATGCATGCA",
            forward_tm=66.0,
            reverse_tm=66.5,
            forward_length=12,
            reverse_length=12,
            overlap_length=8,
            tm_difference=0.5,
            forward_gc_content=58.3,
            forward_gc_status="optimal",
            reverse_gc_content=58.3,
            reverse_gc_status="optimal",
            overlap_gc_content=62.5,
            overlap_gc_status="acceptable",
        )
        assert ps.set_id == "A1B"
        assert ps.forward_primer == "ATGCATGCATGC"
