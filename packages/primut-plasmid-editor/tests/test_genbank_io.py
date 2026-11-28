"""GenBank round-trip tests."""

from __future__ import annotations

from pathlib import Path

from Bio import SeqIO
from primut_plasmid_editor.io.genbank import read_genbank, write_genbank
from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation, Segment
from primut_plasmid_editor.model.document import PlasmidDocument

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


def test_generic_annotation_exports_as_misc_feature(tmp_path: Path) -> None:
    doc = PlasmidDocument.from_sequence("pGen", "ATGAAATAGATGAAATAGATGAAATAG").add_annotation(
        Annotation(id="f1", name="my_feature", kind="feature", segments=[Segment(2, 7)])  # type: ignore[call-arg]
    )
    out = write_genbank(doc, tmp_path / "out.gb")
    record = SeqIO.read(out, "genbank")
    misc = [f for f in record.features if f.type == "misc_feature"]
    assert len(misc) == 1
    assert misc[0].qualifiers["label"] == ["my_feature"]


def test_negative_strand_cds_codons_are_reverse_complement(tmp_path: Path) -> None:
    # Sequence "ATGAAATAG..." with a CDS on [0,9) of the negative strand.
    # The coding sequence is the reverse complement of "ATGAAATAG" = "CTATTTCAT",
    # so the start codon is "CTA" and the stop codon is "CAT" (not the forward
    # "ATG"/"TAG").
    body = (
        "LOCUS       pNegCds                   27 bp    DNA     circular BCT 28-NOV-2026\n"
        "DEFINITION  Negative strand CDS test.\n"
        "ACCESSION   pNegCds\n"
        "VERSION     pNegCds.1\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             complement(1..9)\n"
        '                     /label="neg_cds"\n'
        '                     /translation="*"\n'
        "ORIGIN\n"
        "        1 atgaaataga tgaaatagat gaaatag\n"
        "//\n"
    )
    path = tmp_path / "neg.gb"
    path.write_text(body)
    doc = read_genbank(path)
    cds = doc.cds_annotations[0]
    assert cds.strand == -1
    assert (cds.segments[0].start, cds.segments[0].end) == (0, 9)
    assert cds.start_codon == "CTA"
    assert cds.stop_codon == "CAT"
