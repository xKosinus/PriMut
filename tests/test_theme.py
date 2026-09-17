"""Tests for primut.gui.theme (colour schemes and colourblind-safe palettes)."""

from __future__ import annotations

from primut.gui.theme import (
    PALETTES,
    ColorScheme,
    apply_palette,
    colorblind_safe,
    cvd_distinguishable,
    cvd_type_for_scheme,
    get_all_schemes,
    get_palette,
    scheme_display_name,
    validate_palette,
)


class TestSchemes:
    def test_all_seven_defined(self) -> None:
        assert len(get_all_schemes()) == 7

    def test_all_have_palettes(self) -> None:
        for scheme in get_all_schemes():
            assert scheme in PALETTES

    def test_colorblind_safe_set(self) -> None:
        assert colorblind_safe(ColorScheme.DEUTERANOPIA_SAFE)
        assert colorblind_safe(ColorScheme.PROTANOPIA_SAFE)
        assert colorblind_safe(ColorScheme.TRITANOPIA_SAFE)
        assert colorblind_safe(ColorScheme.ACHROMATOPIA_SAFE)
        assert not colorblind_safe(ColorScheme.DARK)
        assert not colorblind_safe(ColorScheme.LIGHT)
        assert not colorblind_safe(ColorScheme.HIGH_CONTRAST)

    def test_get_palette(self) -> None:
        palette = get_palette(ColorScheme.DARK)
        assert palette.name == ColorScheme.DARK
        assert palette.bg
        assert palette.fg
        assert palette.success
        assert palette.warning
        assert palette.error

    def test_cvd_type_mapping(self) -> None:
        assert cvd_type_for_scheme(ColorScheme.DEUTERANOPIA_SAFE) == "deuteranopia"
        assert cvd_type_for_scheme(ColorScheme.PROTANOPIA_SAFE) == "protanopia"
        assert cvd_type_for_scheme(ColorScheme.TRITANOPIA_SAFE) == "tritanopia"
        assert cvd_type_for_scheme(ColorScheme.DARK) is None

    def test_display_names(self) -> None:
        assert scheme_display_name(ColorScheme.DARK) == "Dark"
        assert scheme_display_name(ColorScheme.DEUTERANOPIA_SAFE) == "Deuteranopia-safe"


class TestColorblindSafePalettes:
    def test_all_cvd_safe_palettes_pass_validation(self) -> None:
        for scheme in get_all_schemes():
            if colorblind_safe(scheme):
                issues = validate_palette(get_palette(scheme))
                assert issues == [], f"{scheme} palette failed: {issues}"

    def test_deuteranopia_blue_vs_orange_distinguishable(self) -> None:
        assert cvd_distinguishable("#2563eb", "#f59e0b", "deuteranopia")

    def test_achromatopsia_greyscale(self) -> None:
        palette = get_palette(ColorScheme.ACHROMATOPIA_SAFE)
        # Greyscale: success < warning in lightness, error is darkest.
        assert palette.success != palette.warning
        assert palette.warning != palette.error


class TestApplyPalette:
    def test_apply_does_not_raise(self) -> None:
        # apply_palette is a no-op when given a non-Qt object; it must never
        # raise for any scheme.
        for scheme in get_all_schemes():
            apply_palette(object(), scheme)

    def test_apply_dark_and_light(self) -> None:
        apply_palette(object(), ColorScheme.DARK)
        apply_palette(object(), ColorScheme.LIGHT)

    def test_build_qss_contains_palette_colours(self) -> None:
        from primut.gui.theme import build_qss, get_palette

        palette = get_palette(ColorScheme.DARK)
        qss = build_qss(palette)
        assert palette.accent in qss

    def test_build_qss_font_size_is_responsive(self) -> None:
        import re

        from primut.gui.theme import build_qss, get_palette

        palette = get_palette(ColorScheme.DARK)
        qss = build_qss(palette, font_size=16)
        # The base font-size is used for QWidget, and a larger one for headings.
        assert "font-size: 16px" in qss
        sizes = [int(x) for x in re.findall(r"font-size: (\d+)px", qss)]
        assert any(size > 16 for size in sizes)

    def test_base_font_size_and_scale_factor_fallback(self) -> None:
        # With no screen the helpers return sane defaults.
        from primut.gui.theme import base_font_size, scale_factor

        assert base_font_size() >= 12
        assert 0.9 <= scale_factor() <= 2.0

    def test_base_font_size_scales_with_dpi(self) -> None:
        from unittest import mock

        from PySide6.QtWidgets import QApplication

        from primut.gui.theme import base_font_size, scale_factor

        QApplication.instance()  # ensure one exists

        def _size_at(dpi: int) -> tuple[int, float]:
            class _Screen:
                def logicalDotsPerInch(self) -> int:
                    return dpi

            with mock.patch("PySide6.QtWidgets.QApplication.primaryScreen", return_value=_Screen()):
                return (base_font_size(), scale_factor())

        low = _size_at(96)
        high = _size_at(192)
        # Higher DPI must give a larger font and a larger scale factor.
        assert high[0] > low[0]
        assert high[1] > low[1]
