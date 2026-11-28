"""GenBank round-trip tests."""

from __future__ import annotations

from pathlib import Path

from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.model.annotations import CDSAnnotation, PrimerAnnotation

FIXTURE = Path(__file__).parent / "fixtures" / "example.gb"


def test_read_genbank_maps_coordinates_and_features() -> None:
    doc = read_genbank(FIXTURE)
    assert doc.sequence == "ATGAAATAGATGAAATAGATGAAATAG"
    assert doc.topology == "circular"
    cds = doc.cds_annotations[0]
    assert isinstance(cds, CDSAnnotation)
    assert (cds.segments[0].start, cds.segments[0].end) == (0, 9)
    assert cds.protein == "MK*"
    assert cds.start_codon == "ATG"
    assert cds.stop_codon == "TAG"
    primer = next(a for a in doc.annotations if isinstance(a, PrimerAnnotation))
    assert primer.sequence == "ATGAAA"
    assert (primer.binding_site.start, primer.binding_site.end) == (0, 6)


def test_genbank_round_trip(tmp_path: Path) -> None:
    original = read_genbank(FIXTURE)
    out = write_genbank(original, tmp_path / "out.gb")
    reopened = read_genbank(out)
    assert reopened.sequence == original.sequence
    assert reopened.topology == original.topology
    assert {(a.name, a.kind, a.start, a.end) for a in reopened.annotations} == {
        (a.name, a.kind, a.start, a.end) for a in original.annotations
    }
