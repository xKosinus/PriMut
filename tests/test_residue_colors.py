"""Unit tests for the per-residue colour scheme module."""

from __future__ import annotations

from primut.gui.residue_colors import (
    BASE_RESIDUES,
    CVD_SAFE_RESIDUE_SCHEMES,
    PROTEIN_RESIDUES,
    ResidueColorScheme,
    all_residue_schemes,
    get_residue_color,
    residue_name,
    residue_scheme_display_name,
    residue_scheme_is_cvd_safe,
    residue_text_color,
)


class TestResidueNames:
    """residue_name returns the full name for amino acids and bases."""

    def test_amino_acid_name(self) -> None:
        assert residue_name("A", True) == "Ala"
        assert residue_name("M", True) == "Met"

    def test_base_name(self) -> None:
        assert residue_name("G", False) == "Guanine"
        assert residue_name("U", False) == "Uracil"

    def test_unknown(self) -> None:
        assert residue_name("Z", True) == "Unknown"


class TestGetResidueColor:
    """get_residue_color returns a valid hex colour for every residue and scheme."""

    def test_protein_classic(self) -> None:
        color = get_residue_color("A", True, ResidueColorScheme.CLASSIC)
        assert color.startswith("#")
        assert len(color) == 7

    def test_base_classic(self) -> None:
        assert get_residue_color("A", False, ResidueColorScheme.CLASSIC) == "#2ecc71"

    def test_every_protein_residue_has_a_colour(self) -> None:
        for scheme in all_residue_schemes():
            for residue in PROTEIN_RESIDUES:
                color = get_residue_color(residue, True, scheme)
                assert color.startswith("#") and len(color) == 7

    def test_every_base_has_a_colour(self) -> None:
        for scheme in all_residue_schemes():
            for residue in BASE_RESIDUES:
                color = get_residue_color(residue, False, scheme)
                assert color.startswith("#") and len(color) == 7

    def test_unknown_residue_falls_back_to_grey(self) -> None:
        assert get_residue_color("Z", True, ResidueColorScheme.CLASSIC) == "#888888"


class TestResidueTextColor:
    """residue_text_color picks a readable label colour by luminance."""

    def test_returns_black_or_white(self) -> None:
        color = residue_text_color("A", True, ResidueColorScheme.CLASSIC)
        assert color in ("#000000", "#ffffff")

    def test_light_bg_gets_dark_text(self) -> None:
        # A light background should get a dark label.
        color = residue_text_color("A", True, ResidueColorScheme.MONOCHROME)
        assert color == "#000000"


class TestSchemes:
    """Scheme metadata: display names and CVD-safe flagging."""

    def test_all_schemes_have_display_names(self) -> None:
        for scheme in all_residue_schemes():
            assert isinstance(residue_scheme_display_name(scheme), str)
            assert residue_scheme_display_name(scheme)

    def test_cvd_safe_schemes_flagged(self) -> None:
        assert residue_scheme_is_cvd_safe(ResidueColorScheme.DEUTERANOPIA_SAFE)
        assert not residue_scheme_is_cvd_safe(ResidueColorScheme.CLASSIC)

    def test_cvd_safe_set(self) -> None:
        assert ResidueColorScheme.DEUTERANOPIA_SAFE in CVD_SAFE_RESIDUE_SCHEMES
        assert ResidueColorScheme.PROTANOPIA_SAFE in CVD_SAFE_RESIDUE_SCHEMES
        assert ResidueColorScheme.TRITANOPIA_SAFE in CVD_SAFE_RESIDUE_SCHEMES
        assert ResidueColorScheme.CLASSIC not in CVD_SAFE_RESIDUE_SCHEMES
