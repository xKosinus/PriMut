"""Tests for the deterministic annotation colouring (resistance genes, CDS, features)."""

from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation, CDSAnnotation, PrimerAnnotation, Segment
from primut_plasmid_editor.render.annotation_colors import (
    RESISTANCE_COLORS,
    annotation_color_hex,
    resistance_color,
)


def _feature(name: str, start: int = 0, end: int = 10) -> Annotation:
    return Annotation(id=name, name=name, segments=[Segment(start, end)])


def test_resistance_colour_detection() -> None:
    assert resistance_color("ampR") == RESISTANCE_COLORS["ampicillin"]
    assert resistance_color("bla") == RESISTANCE_COLORS["ampicillin"]
    assert resistance_color("Kanamycin resistance") == RESISTANCE_COLORS["kanamycin"]
    assert resistance_color("tetA") == RESISTANCE_COLORS["tetracycline"]
    assert resistance_color("cat") == RESISTANCE_COLORS["chloramphenicol"]
    assert resistance_color("random gene") is None


def test_distinct_colours_for_different_genes() -> None:
    names = ["geneA", "geneB", "geneC", "geneD", "geneE", "geneF", "geneG"]
    colours = {annotation_color_hex(_feature(name)) for name in names}
    assert len(colours) == len(names)


def test_resistance_gene_colour_differs_from_plain_cds() -> None:
    plain = CDSAnnotation(id="1", name="gfp", segments=[Segment(0, 30)])
    ampr = CDSAnnotation(id="2", name="ampR", segments=[Segment(0, 30)])
    assert annotation_color_hex(ampr) == RESISTANCE_COLORS["ampicillin"]
    assert annotation_color_hex(plain) != annotation_color_hex(ampr)
    assert annotation_color_hex(plain) != annotation_color_hex(
        CDSAnnotation(id="3", name="mCherry", segments=[Segment(0, 30)])
    )


def test_explicit_color_wins_and_primer_uses_theme_primer() -> None:
    explicit = Annotation(id="f", name="ampR", color="#123456", segments=[Segment(0, 10)])
    assert annotation_color_hex(explicit) == "#123456"
    primer = PrimerAnnotation(
        id="p", name="p1", sequence="ACGTACGTAC", binding_site=Segment(0, 10), segments=[Segment(0, 10)]
    )
    assert annotation_color_hex(primer) is None  # primers keep the theme colour


def test_same_name_stable_colour() -> None:
    assert annotation_color_hex(_feature("geneX")) == annotation_color_hex(_feature("geneX"))
