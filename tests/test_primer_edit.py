"""Tests for the pure primer-editing helpers."""

from __future__ import annotations

from primut.core.sequence import reverse_complement
from primut.planning.model import PrimerPair
from primut.planning.primer_edit import apply_primer_edit, locate_primer, mutated_positions, next_template_base

TEMPLATE = "GATTACAGGCTTAACCGGTTAGCATCGATCGGATCCTTAAGGCCATATGCGCTAGCTAGGATC"


def _pair(**kw) -> PrimerPair:
    base = {
        "forward": "AACCGGTTAGC",
        "reverse": "GCTAACCGGTT",
        "forward_tm": 50.0,
        "reverse_tm": 50.0,
        "forward_gc": 54.5,
        "reverse_gc": 54.5,
        "mutations": ("K2N",),
        "binding_start": 0,
        "binding_end": 11,
        "overlap_start": 0,
        "overlap_end": 11,
    }
    return PrimerPair(**{**base, **kw})


def test_exact_forward_match_and_neighbours() -> None:
    primer = TEMPLATE[10:25]
    assert next_template_base(primer, "5prime", TEMPLATE) == TEMPLATE[9]
    assert next_template_base(primer, "3prime", TEMPLATE) == TEMPLATE[25]


def test_reverse_strand_primer_reads_the_reverse_complement() -> None:
    primer = reverse_complement(TEMPLATE[10:25])
    # 3' extension of a reverse primer is the complement of the template base before its site.
    assert next_template_base(primer, "3prime", TEMPLATE) == reverse_complement(TEMPLATE[9])


def test_mismatching_mutation_still_matches() -> None:
    original = TEMPLATE[10:34]
    primer = original[:12] + ("A" if original[12] != "A" else "C") + original[13:]
    hit = locate_primer(primer, TEMPLATE)
    assert hit is not None
    assert next_template_base(primer, "3prime", TEMPLATE) == TEMPLATE[34]
    assert mutated_positions(primer, TEMPLATE) == {12}


def test_ends_of_linear_template_have_no_next_base_but_circular_wraps() -> None:
    primer = TEMPLATE[:15]
    assert next_template_base(primer, "5prime", TEMPLATE) is None
    assert next_template_base(primer, "5prime", TEMPLATE, circular=True) == TEMPLATE[-1]


def test_unrelated_primer_is_not_found() -> None:
    assert locate_primer("TTTTTTTTTTTTTTTTTTTT", TEMPLATE) is None
    assert next_template_base("", "5prime", TEMPLATE) is None


def test_apply_primer_edit_recomputes_and_marks_manual() -> None:
    pair = _pair(warnings=("custom note",))
    edited = apply_primer_edit(pair, "fwd", "AAAAAAAAAAAAAAAA")
    assert edited.forward == "AAAAAAAAAAAAAAAA"
    assert edited.forward_gc == 0.0
    assert edited.manual is True
    assert pair.manual is False
    assert "custom note" in edited.warnings
    assert any(w.startswith("forward primer GC") for w in edited.warnings)


def test_apply_primer_edit_drops_stale_generated_warnings() -> None:
    pair = _pair(warnings=("forward primer GC warning", "Tm difference 9.0 °C", "custom note"))
    # Both primers now have balanced GC and (with primer3 absent or present) equal-ish Tm.
    edited = apply_primer_edit(apply_primer_edit(pair, "fwd", "GCATGCATGCAT"), "rev", "GCATGCATGCAT")
    assert "forward primer GC warning" not in edited.warnings
    assert not any(w.startswith("Tm difference") for w in edited.warnings)
    assert "custom note" in edited.warnings
