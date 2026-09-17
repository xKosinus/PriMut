"""Tests for primut.core.plasmid_annotate."""

from __future__ import annotations

from primut.core.plasmid_annotate import RESTRICTION_ENZYMES, PlasmidAnnotator


class TestPlasmidAnnotator:
    def test_ecori_site(self) -> None:
        features = PlasmidAnnotator.annotate_sequence("ATGAAAGCTGAATTCGAGCTCTTAAG")
        descriptions = [f["description"] for f in features]
        assert any("EcoRI" in d for d in descriptions)

    def test_bamhi_site(self) -> None:
        features = PlasmidAnnotator.annotate_sequence("ATGAAAGCTGAATTCGAGCTCTTAAGGGATCC")
        descriptions = [f["description"] for f in features]
        assert any("BamHI" in d for d in descriptions)

    def test_no_sites(self) -> None:
        features = PlasmidAnnotator.annotate_sequence("ATGAAATAG")
        restriction_features = [f for f in features if f["type"] == "restriction"]
        assert restriction_features == []

    def test_feature_shape(self) -> None:
        features = PlasmidAnnotator.annotate_sequence("ATGAAAGCTGAATTCGAGCTCTTAAG")
        for feature in features:
            assert "type" in feature
            assert "start" in feature
            assert "end" in feature
            assert "description" in feature
            assert "sequence" in feature

    def test_sorted_by_position(self) -> None:
        features = PlasmidAnnotator.annotate_sequence("ATGAAAGCTGAATTCGAGCTCTTAAG")
        starts = [f["start"] for f in features]
        assert starts == sorted(starts)

    def test_enzyme_list(self) -> None:
        assert "EcoRI" in RESTRICTION_ENZYMES
        assert "BamHI" in RESTRICTION_ENZYMES
