"""Overlay value-object tests."""

from __future__ import annotations

import pytest
from primut_plasmid_editor.model.overlay import EditorOverlay, MutationMark, NoteMark, PrimerMark
from pydantic import ValidationError


def _mutation(**overrides: object) -> MutationMark:
    """Build a valid mutation mark, overriding individual fields."""
    base: dict[str, object] = {
        "mutation": "N123G",
        "codon_start": 0,
        "codon_end": 3,
        "wt_codon": "AAT",
        "mutant_codon": "GGT",
        "wt_residue": "N",
        "mutant_residue": "G",
    }
    base.update(overrides)
    return MutationMark(**base)  # type: ignore[call-arg,arg-type]


def test_mutation_mark_validates_codon_and_status() -> None:
    mark = MutationMark(
        mutation="N123G",
        codon_start=0,
        codon_end=3,
        wt_codon="AAT",
        mutant_codon="GGT",
        wt_residue="N",
        mutant_residue="G",
    )
    assert mark.status == "planned"
    assert mark.codon_end - mark.codon_start == 3
    with pytest.raises(ValidationError):
        MutationMark(
            mutation="N123G",
            codon_start=0,
            codon_end=2,
            wt_codon="AA",
            mutant_codon="GGT",
            wt_residue="N",
            mutant_residue="G",
        )


def test_mutation_mark_rejects_bad_mutation_labels() -> None:
    for label in ("n123G", "N123", "NN123G", "N123456G"):
        with pytest.raises(ValidationError, match="mutation"):
            _mutation(mutation=label)


def test_mutation_mark_rejects_bad_residues_and_codons() -> None:
    for field, value in (("wt_residue", "NA"), ("mutant_residue", ""), ("wt_codon", "AA"), ("mutant_codon", "A")):
        with pytest.raises(ValidationError, match=field):
            _mutation(**{field: value})


def test_mutation_mark_rejects_unknown_status() -> None:
    with pytest.raises(ValidationError, match="status"):
        _mutation(status="done")


def test_mutation_mark_accepts_all_statuses() -> None:
    for status in ("planned", "achieved", "verified", "failed", "salvage"):
        assert _mutation(status=status).status == status


def test_primer_mark_uppercases_and_checks_span_and_strand() -> None:
    primer = PrimerMark(name="fwd", sequence="atgc", binding_start=0, binding_end=4)
    assert primer.sequence == "ATGC"
    assert primer.strand == 1
    assert primer.tm is None
    with pytest.raises(ValidationError, match="length"):
        PrimerMark(name="fwd", sequence="ATGC", binding_start=0, binding_end=5)
    with pytest.raises(ValidationError, match="strand"):
        PrimerMark(name="rev", sequence="ATGC", binding_start=0, binding_end=4, strand=0)  # type: ignore[arg-type]
    assert PrimerMark(name="rev", sequence="ATGC", binding_start=0, binding_end=4, strand=-1).strand == -1


def test_note_mark_defaults() -> None:
    note = NoteMark(note_id="7", position=2, excerpt="clone 5")
    assert note.pinned is False


def test_overlay_groups_marks() -> None:
    overlay = EditorOverlay(
        cds_id="c1",
        mutations=[
            MutationMark(
                mutation="N1G",
                codon_start=0,
                codon_end=3,
                wt_codon="AAT",
                mutant_codon="GGT",
                wt_residue="N",
                mutant_residue="G",
            )
        ],
        primers=[PrimerMark(name="fwd", sequence="ATGC", binding_start=0, binding_end=4)],
        notes=[NoteMark(note_id="7", position=2, excerpt="clone 5")],
    )
    assert overlay.cds_id == "c1"
    assert len(overlay.mutations) == 1
    assert overlay.primers[0].binding_end == 4


def test_overlay_defaults_are_empty() -> None:
    overlay = EditorOverlay()
    assert overlay.cds_id is None
    assert overlay.mutations == []
    assert overlay.primers == []
    assert overlay.notes == []


def test_overlay_is_frozen() -> None:
    overlay = EditorOverlay()
    with pytest.raises(ValidationError):
        overlay.cds_id = "x"  # type: ignore[misc]
