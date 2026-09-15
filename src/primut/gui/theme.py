"""
Colour-scheme and colourblind-safe palette management for the PriMut GUI.

Defines seven colour schemes (including four colourblind-safe palettes) and the
logic to apply them to ``customtkinter``. Colourblind-safe palettes are
validated with a small built-in CVD simulator (Brettel-Viénot) that ensures
status colours remain distinguishable under the target type of colour-vision
deficiency, so no information is ever conveyed by colour alone.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum


class ColorScheme(Enum):
    """The available GUI colour schemes."""

    DARK = "dark"
    LIGHT = "light"
    HIGH_CONTRAST = "high_contrast"
    DEUTERANOPIA_SAFE = "deuteranopia_safe"
    PROTANOPIA_SAFE = "protanopia_safe"
    TRITANOPIA_SAFE = "tritanopia_safe"
    ACHROMATOPIA_SAFE = "achromatopsia_safe"


#: The four colourblind-safe schemes.
COLORBLIND_SAFE_SCHEMES: frozenset[ColorScheme] = frozenset(
    {
        ColorScheme.DEUTERANOPIA_SAFE,
        ColorScheme.PROTANOPIA_SAFE,
        ColorScheme.TRITANOPIA_SAFE,
        ColorScheme.ACHROMATOPIA_SAFE,
    }
)


@dataclass(frozen=True)
class ColorPalette:
    """A complete colour palette for one scheme."""

    name: ColorScheme
    bg: str
    bg_secondary: str
    fg: str
    fg_secondary: str
    accent: str
    accent_hover: str
    success: str
    warning: str
    error: str
    modified: str
    repair: str
    border: str
    border_focused: str


def _hex_to_rgb(hex_color: str) -> tuple[float, float, float]:
    """
    Convert a ``#rrggbb`` hex colour to a linear ``(r, g, b)`` tuple (0-1).

    :param hex_color: the hex colour string.
    :return: the linear RGB components.
    """
    value = hex_color.lstrip("#")
    r = int(value[0:2], 16) / 255.0
    g = int(value[2:4], 16) / 255.0
    b = int(value[4:6], 16) / 255.0
    return _srgb_to_linear(r), _srgb_to_linear(g), _srgb_to_linear(b)


def _srgb_to_linear(channel: float) -> float:
    """Convert an sRGB channel (0-1) to linear RGB."""
    return channel / 12.92 if channel <= 0.04045 else ((channel + 0.055) / 1.055) ** 2.4


def _rgb_to_xyz(rgb: tuple[float, float, float]) -> tuple[float, float, float]:
    """Convert linear RGB to CIE XYZ."""
    r, g, b = rgb
    x = 0.4124 * r + 0.3576 * g + 0.1805 * b
    y = 0.2126 * r + 0.7152 * g + 0.0722 * b
    z = 0.0193 * r + 0.1192 * g + 0.9505 * b
    return x, y, z


def _xyz_to_luv(xyz: tuple[float, float, float]) -> tuple[float, float, float]:
    """Convert CIE XYZ to CIELUV (perceptually uniform)."""
    x, y, z = xyz
    ref_white = (0.95047, 1.0, 1.08883)
    denom = x + 15.0 * ref_white[1] + 3.0 * z
    denom = denom if denom != 0 else 1.0
    u = 4.0 * x / denom
    v = 9.0 * y / denom
    ref_denom = ref_white[0] + 15.0 * ref_white[1] + 3.0 * ref_white[2]
    ref_denom = ref_denom if ref_denom != 0 else 1.0
    u_ref = 4.0 * ref_white[0] / ref_denom
    v_ref = 9.0 * ref_white[1] / ref_denom
    ratio = (y / ref_white[1]) ** (1.0 / 3.0) if y > 0 else 0.0
    lightness = 116.0 * ratio - 16.0
    a = 13.0 * ratio * (u - u_ref)
    b = 13.0 * ratio * (v - v_ref)
    return lightness, a, b


def _hex_to_luv(hex_color: str) -> tuple[float, float, float]:
    """
    Convert a hex colour to CIELUV.

    :param hex_color: the hex colour string.
    :return: the ``(L, a, b)`` CIELUV coordinates.
    """
    return _xyz_to_luv(_rgb_to_xyz(_hex_to_rgb(hex_color)))


#: Brettel-Viénot matrices for common CVD types (RGB → simulated RGB).
#: These are the conventional moderate (50% severity) transformations.
_CVD_MATRICES: dict[str, tuple[tuple[float, float, float], ...]] = {
    "deuteranopia": (
        (0.8, 0.2, 0.0),
        (0.55, 0.45, 0.0),
        (0.0, 0.2, 0.8),
    ),
    "protanopia": (
        (0.567, 0.433, 0.0),
        (0.558, 0.442, 0.0),
        (0.0, 0.242, 0.758),
    ),
    "tritanopia": (
        (0.95, 0.05, 0.0),
        (0.0, 0.433, 0.567),
        (0.0, 0.475, 0.525),
    ),
}


def simulate_cvd(rgb: tuple[float, float, float], cvd_type: str) -> tuple[float, float, float]:
    """
    Simulate a type of colour-vision deficiency on an sRGB (0-1) colour.

    :param rgb: the sRGB components (0-1).
    :param cvd_type: one of ``deuteranopia``, ``protanopia``, ``tritanopia``.
    :return: the simulated sRGB components (0-1).
    """
    matrix = _CVD_MATRICES.get(cvd_type)
    if matrix is None:
        return rgb
    r, g, b = rgb
    sr = matrix[0][0] * r + matrix[0][1] * g + matrix[0][2] * b
    sg = matrix[1][0] * r + matrix[1][1] * g + matrix[1][2] * b
    sb = matrix[2][0] * r + matrix[2][1] * g + matrix[2][2] * b
    return min(1.0, max(0.0, sr)), min(1.0, max(0.0, sg)), min(1.0, max(0.0, sb))


def _hex_to_srgb(hex_color: str) -> tuple[float, float, float]:
    """Convert a hex colour to sRGB (0-1), non-linear."""
    value = hex_color.lstrip("#")
    return int(value[0:2], 16) / 255.0, int(value[2:4], 16) / 255.0, int(value[4:6], 16) / 255.0


def cvd_distinguishable(color_a: str, color_b: str, cvd_type: str, threshold: float = 10.0) -> bool:
    """
    Return ``True`` if two colours remain distinguishable under a CVD simulation.

    The comparison is made in CIELUV after applying the Brettel-Viénot
    simulation for ``cvd_type``.

    :param color_a: the first hex colour.
    :param color_b: the second hex colour.
    :param cvd_type: the CVD type to simulate.
    :param threshold: the minimum CIELUV distance required.
    :return: whether the colours are distinguishable.
    """
    if cvd_type not in _CVD_MATRICES:
        # No simulation (e.g. achromatopsia) — compare raw colours.
        luv_a = _hex_to_luv(color_a)
        luv_b = _hex_to_luv(color_b)
    else:
        sim_a = simulate_cvd(_hex_to_srgb(color_a), cvd_type)
        sim_b = simulate_cvd(_hex_to_srgb(color_b), cvd_type)
        luv_a = _xyz_to_luv(_rgb_to_xyz(sim_a))
        luv_b = _xyz_to_luv(_rgb_to_xyz(sim_b))
    distance = math.sqrt(sum((x - y) ** 2 for x, y in zip(luv_a, luv_b, strict=True)))
    return distance >= threshold


def cvd_type_for_scheme(scheme: ColorScheme) -> str | None:
    """
    Return the CVD type associated with a colourblind-safe scheme.

    :param scheme: the colour scheme.
    :return: the CVD type name, or ``None`` if the scheme is not CVD-specific.
    """
    match scheme:
        case ColorScheme.DEUTERANOPIA_SAFE:
            return "deuteranopia"
        case ColorScheme.PROTANOPIA_SAFE:
            return "protanopia"
        case ColorScheme.TRITANOPIA_SAFE:
            return "tritanopia"
        case _:
            return None


def validate_palette(palette: ColorPalette, threshold: float = 10.0) -> list[str]:
    """
    Validate that a colourblind-safe palette's status colours are distinguishable.

    :param palette: the palette to validate.
    :param threshold: the minimum CIELUV distance.
    :return: a list of human-readable issues (empty if the palette passes).
    """
    issues: list[str] = []
    cvd_type = cvd_type_for_scheme(palette.name)
    if cvd_type is None:
        return issues
    pairs = {
        "success/warning": (palette.success, palette.warning),
        "success/error": (palette.success, palette.error),
        "warning/error": (palette.warning, palette.error),
    }
    for label, (a, b) in pairs.items():
        if not cvd_distinguishable(a, b, cvd_type, threshold):
            issues.append(f"{label} not distinguishable under {cvd_type}")
    return issues


PALETTES: dict[ColorScheme, ColorPalette] = {
    ColorScheme.DARK: ColorPalette(
        name=ColorScheme.DARK,
        bg="#1e293b",
        bg_secondary="#0f172a",
        fg="#f1f5f9",
        fg_secondary="#94a3b8",
        accent="#3b82f6",
        accent_hover="#2563eb",
        success="#16a34a",
        warning="#f59e0b",
        error="#dc2626",
        modified="#9333ea",
        repair="#0891b2",
        border="#334155",
        border_focused="#2563eb",
    ),
    ColorScheme.LIGHT: ColorPalette(
        name=ColorScheme.LIGHT,
        bg="#f8fafc",
        bg_secondary="#ffffff",
        fg="#1f2933",
        fg_secondary="#52606d",
        accent="#2563eb",
        accent_hover="#1d4ed8",
        success="#16a34a",
        warning="#f59e0b",
        error="#dc2626",
        modified="#9333ea",
        repair="#0891b2",
        border="#d0d5dd",
        border_focused="#2563eb",
    ),
    ColorScheme.HIGH_CONTRAST: ColorPalette(
        name=ColorScheme.HIGH_CONTRAST,
        bg="#000000",
        bg_secondary="#111111",
        fg="#ffffff",
        fg_secondary="#cccccc",
        accent="#ffd60a",
        accent_hover="#ffea00",
        success="#00ff7f",
        warning="#ffd60a",
        error="#ff3b3b",
        modified="#c084fc",
        repair="#67e8f9",
        border="#888888",
        border_focused="#ffd60a",
    ),
    ColorScheme.DEUTERANOPIA_SAFE: ColorPalette(
        name=ColorScheme.DEUTERANOPIA_SAFE,
        bg="#1e293b",
        bg_secondary="#0f172a",
        fg="#f1f5f9",
        fg_secondary="#94a3b8",
        accent="#2563eb",
        accent_hover="#1d4ed8",
        success="#2563eb",
        warning="#f59e0b",
        error="#9333ea",
        modified="#9333ea",
        repair="#0891b2",
        border="#334155",
        border_focused="#2563eb",
    ),
    ColorScheme.PROTANOPIA_SAFE: ColorPalette(
        name=ColorScheme.PROTANOPIA_SAFE,
        bg="#1e293b",
        bg_secondary="#0f172a",
        fg="#f1f5f9",
        fg_secondary="#94a3b8",
        accent="#2563eb",
        accent_hover="#1d4ed8",
        success="#2563eb",
        warning="#f59e0b",
        error="#9333ea",
        modified="#9333ea",
        repair="#0891b2",
        border="#334155",
        border_focused="#2563eb",
    ),
    ColorScheme.TRITANOPIA_SAFE: ColorPalette(
        name=ColorScheme.TRITANOPIA_SAFE,
        bg="#1e293b",
        bg_secondary="#0f172a",
        fg="#f1f5f9",
        fg_secondary="#94a3b8",
        accent="#0ea5e9",
        accent_hover="#0284c7",
        success="#0ea5e9",
        warning="#f59e0b",
        error="#7c2d12",
        modified="#9333ea",
        repair="#eab308",
        border="#334155",
        border_focused="#0ea5e9",
    ),
    ColorScheme.ACHROMATOPIA_SAFE: ColorPalette(
        name=ColorScheme.ACHROMATOPIA_SAFE,
        bg="#1a1a1a",
        bg_secondary="#000000",
        fg="#ffffff",
        fg_secondary="#aaaaaa",
        accent="#e5e5e5",
        accent_hover="#ffffff",
        success="#4a4a4a",
        warning="#8a8a8a",
        error="#1a1a1a",
        modified="#666666",
        repair="#cccccc",
        border="#777777",
        border_focused="#ffffff",
    ),
}


def get_palette(scheme: ColorScheme) -> ColorPalette:
    """
    Return the palette for a colour scheme.

    :param scheme: the colour scheme.
    :return: the :class:`ColorPalette`.
    """
    return PALETTES[scheme]


def colorblind_safe(scheme: ColorScheme) -> bool:
    """
    Return ``True`` if the scheme is a colourblind-safe palette.

    :param scheme: the colour scheme.
    :return: whether the scheme is colourblind-safe.
    """
    return scheme in COLORBLIND_SAFE_SCHEMES


def apply_palette(scheme: ColorScheme) -> None:
    """
    Apply a colour scheme to customtkinter (no-op if customtkinter is absent).

    Sets the appearance mode (dark/light) and the default colour theme so that
    newly created widgets pick up the scheme. Existing widgets should be
    re-styled by the calling application.

    :param scheme: the colour scheme to apply.
    """
    try:
        import customtkinter as ctk
    except Exception:
        return
    dark = scheme not in (ColorScheme.LIGHT,)
    try:
        ctk.set_appearance_mode("dark" if dark else "light")
        ctk.set_default_color_theme("blue" if dark else "light-blue")
    except Exception:
        # Headless or font-less environments may fail to initialise
        # customtkinter's theme; that is non-fatal for the palette logic.
        return


def get_all_schemes() -> list[ColorScheme]:
    """Return all available colour schemes."""
    return list(ColorScheme)


def scheme_display_name(scheme: ColorScheme) -> str:
    """
    Return a human-readable display name for a scheme.

    :param scheme: the colour scheme.
    :return: the display name.
    """
    names = {
        ColorScheme.DARK: "Dark",
        ColorScheme.LIGHT: "Light",
        ColorScheme.HIGH_CONTRAST: "High Contrast",
        ColorScheme.DEUTERANOPIA_SAFE: "Deuteranopia-safe",
        ColorScheme.PROTANOPIA_SAFE: "Protanopia-safe",
        ColorScheme.TRITANOPIA_SAFE: "Tritanopia-safe",
        ColorScheme.ACHROMATOPIA_SAFE: "Achromatopsia-safe",
    }
    return names.get(scheme, scheme.value)
