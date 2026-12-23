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


class TestBareCdsTemplate:
    """A bare CDS (no flanks) must not crash the workflow (zip length bug)."""

    # A coding sequence that starts with ATG and is short enough that a
    # mid-sequence mutation would land past the end if the 30-codon flank offset
    # were (wrongly) applied.
    BARE_CDS = "ATGAAAAGCTCTACGAGTGCAGCTAGCTAGCATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"

    def test_prepare_template_detects_bare_cds(self) -> None:
        gen = PrimerGenerator()
        template, offset = gen.prepare_template(self.BARE_CDS)
        assert offset == 0  # no flanks present
        assert template == self.BARE_CDS

    def test_prepare_template_detects_flanked(self, template_dna: str) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        template, offset = gen.prepare_template(template_dna)
        assert offset == 10  # 30 bp flank = 10 codons
        assert template == template_dna

    @pytest.mark.parametrize("position", [1, 5, 15, 20, 23])
    def test_generate_primers_bare_cds(self, position: int) -> None:
        """A mid/late-sequence mutation on a bare CDS must not raise a zip error."""
        gen = PrimerGenerator()
        primer_sets = gen.generate_primers(self.BARE_CDS, [f"N{position}G"])
        assert len(primer_sets) >= 1

    def test_generate_primers_flanked_still_works(self, template_dna: str) -> None:
        """The flanked-template contract is unchanged."""
        gen = PrimerGenerator(flank_size_bases=30)
        primer_sets = gen.generate_primers(template_dna, ["K2N"])
        assert len(primer_sets) >= 1


class TestMutationCoverage:
    """Every mutation of a pair must sit inside at least one primer, with two bases after it."""

    flank_codons = 10

    @staticmethod
    def _template(seed: int, n_codons: int = 120) -> str:
        import random

        from primut.core.sequence import GENETIC_CODE

        rng = random.Random(seed)  # noqa: S311
        sense = [c for c, aa in GENETIC_CODE.items() if aa != "*"]
        flank = "".join(rng.choice("ACGT") for _ in range(30))
        cds = "ATG" + "".join(rng.choice(sense) for _ in range(n_codons - 2)) + "TAA"
        return flank + cds + flank

    def _mutation(self, template: str, position: int, offset: int) -> str:
        from primut.core.sequence import GENETIC_CODE

        start = (position - 1 + self.flank_codons) * 3
        old = GENETIC_CODE[template[start : start + 3]]
        new = "ACDEFGHIKLMNPQRSTVWY"[(position + offset) % 20]
        if new == old:
            new = "W" if old != "W" else "Y"
        return f"{old}{position}{new}"

    def _uncovered(self, template: str, primer_sets: list[PrimerSet]) -> list[str]:
        from primut.core.mutation import apply_mutations

        missing: list[str] = []
        applied: list[str] = []
        for ps in primer_sets:
            applied += ps.mutations
            mutated = apply_mutations(template, [parse_mutation(m) for m in applied], self.flank_codons)
            overlap_start = mutated.find(ps.overlap_sequence)
            overlap_end = overlap_start + ps.overlap_length
            fwd_end = overlap_start + ps.forward_length
            rev_start = overlap_end - ps.reverse_length
            for m in ps.mutations:
                start = (parse_mutation(m)[1] - 1 + self.flank_codons) * 3
                in_fwd = overlap_start <= start and start + 3 + 2 <= fwd_end
                in_rev = rev_start <= start - 2 and start + 3 <= overlap_end
                if not (in_fwd or in_rev):
                    missing.append(m)
        return missing

    @pytest.mark.parametrize("distance", [1, 2, 3, 5, 6, 7])
    def test_two_mutations_always_covered(self, distance: int) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        for seed in range(30):
            template = self._template(seed)
            position = 20 + seed
            muts = [self._mutation(template, position, seed), self._mutation(template, position + distance, seed + 3)]
            sets = gen.generate_primers(template, muts)
            assert self._uncovered(template, sets) == [], (seed, muts)
            assert all(ps.forward_length <= gen.MAX_PRIMER_LEN for ps in sets)
            assert all(ps.reverse_length <= gen.MAX_PRIMER_LEN for ps in sets)

    def test_three_mutations_spread_over_group_covered(self) -> None:
        gen = PrimerGenerator(flank_size_bases=30)
        for seed in range(30):
            template = self._template(seed)
            position = 30 + seed
            muts = [self._mutation(template, position + d, seed + d) for d in (0, 4, 7)]
            sets = gen.generate_primers(template, muts)
            assert self._uncovered(template, sets) == [], (seed, muts)
            covered = {m for ps in sets for m in ps.mutations}
            assert covered == set(muts)
