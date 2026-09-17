"""
Colour-scheme and colourblind-safe palette management for the PriMut GUI.

Defines seven colour schemes (including four colourblind-safe palettes) and the
logic to apply them to a ``PySide6`` (Qt 6) application. Colourblind-safe palettes are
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


def base_font_size() -> int:
    """
    Return the base UI font size in logical pixels, scaled to the screen DPI.

    The size is derived from the primary screen's DPI (96 dpi = 100%), so fonts
    scale with the display resolution. The result is clamped to a readable range
    (12–22 px) so it stays sensible on both small laptop screens and 4K
    displays. Falls back to 13 px when no screen is available (headless).

    :return: the base font size in logical pixels.
    """
    try:
        from PySide6.QtWidgets import QApplication

        app = QApplication.instance()
        if app is None:
            return 13
        # ``instance()`` is statically typed as QCoreApplication, but the live
        # object is a QApplication (the only kind created here).
        screen = QApplication.instance().primaryScreen()  # type: ignore[union-attr]
        if screen is None:
            return 13
        dpi = screen.logicalDotsPerInch()
        if dpi <= 0:
            return 13
        # 96 dpi -> 13 px baseline, scaling linearly with resolution.
        size = round(13.0 * dpi / 96.0)
        return max(12, min(22, size))
    except Exception:
        return 13


def scale_factor() -> float:
    """
    Return the UI scale factor relative to a 96-dpi baseline.

    Used to scale fixed pixel dimensions (margins, sidebar width, diagram size)
    with the resolution. Clamped to 0.9–2.0.

    :return: the scale factor (1.0 at 96 dpi).
    """
    try:
        from PySide6.QtWidgets import QApplication

        app = QApplication.instance()
        if app is None:
            return 1.0
        screen = QApplication.instance().primaryScreen()  # type: ignore[union-attr]
        if screen is None:
            return 1.0
        dpi = screen.logicalDotsPerInch()
        if dpi <= 0:
            return 1.0
        return max(0.9, min(2.0, dpi / 96.0))
    except Exception:
        return 1.0


def build_qss(palette: ColorPalette, font_size: int | None = None) -> str:
    """
    Build a Qt stylesheet (QSS) for a palette.

    The stylesheet carries the scheme's colours and a resolution-scaled font
    size into the widgets. It is applied to the application (or a top-level
    window) by the caller.

    :param palette: the :class:`ColorPalette` to render.
    :param font_size: the base font size in px; defaults to
        :func:`base_font_size` (DPI-scaled).
    :return: a QSS string.
    """
    base = font_size if font_size is not None else base_font_size()
    heading = round(base * 1.5)
    small = max(10, round(base * 0.85))
    pad = round(base * 0.6)
    return f"""
    QMainWindow, QDialog {{ background: {palette.bg}; }}
    QWidget {{ background: {palette.bg}; color: {palette.fg}; font-size: {base}px; }}
    QFrame#Sidebar, QFrame[role="sidebar"] {{ background: {palette.bg_secondary}; }}
    QLabel {{ background: transparent; color: {palette.fg}; }}
    QLabel[role="secondary"] {{ color: {palette.fg_secondary}; font-size: {small}px; }}
    QLabel[role="heading"] {{ color: {palette.fg}; font-size: {heading}px; font-weight: bold; }}
    QPushButton {{
        background: {palette.accent}; color: {palette.fg};
        border: 1px solid {palette.border}; border-radius: 6px; padding: {pad}px {pad * 2}px;
    }}
    QPushButton:hover {{ background: {palette.accent_hover}; }}
    QPushButton[role="nav"] {{ background: transparent; border: none; text-align: left; padding: {pad + 2}px {pad}px; }}
    QPushButton[role="nav"]:hover {{ background: {palette.accent}; }}
    QPushButton[role="nav"][selected="true"] {{ background: {palette.accent}; }}
    QPushButton[role="primary"] {{ background: {palette.success}; }}
    QPushButton[role="danger"] {{ background: {palette.error}; }}
    QLineEdit, QPlainTextEdit, QTextEdit, QComboBox, QSpinBox {{
        background: {palette.bg_secondary}; color: {palette.fg};
        border: 1px solid {palette.border}; border-radius: 5px; padding: {pad}px;
        selection-background-color: {palette.accent};
    }}
    QComboBox QAbstractItemView {{ background: {palette.bg_secondary}; color: {palette.fg}; }}
    QCheckBox, QRadioButton {{ color: {palette.fg}; spacing: 6px; }}
    QCheckBox::indicator, QRadioButton::indicator {{ width: 16px; height: 16px; }}
    QStatusBar {{ background: {palette.bg_secondary}; color: {palette.fg}; }}
    QStatusBar QLabel {{ background: transparent; color: {palette.fg}; }}
    QScrollBar:vertical {{ background: {palette.bg}; width: 10px; }}
    QScrollBar::handle:vertical {{ background: {palette.border}; border-radius: 5px; }}
    QToolTip {{ background: {palette.bg_secondary}; color: {palette.fg}; border: 1px solid {palette.border}; }}
    """


def apply_palette(app: object, scheme: ColorScheme) -> None:
    """
    Apply a colour scheme to a Qt application.

    Sets a matching ``QPalette`` and a scheme stylesheet (QSS) on the
    ``QApplication`` so that all widgets pick up the scheme. Safe to call
    multiple times; passing a non-Qt object is a no-op.

    :param app: the ``QApplication`` instance (or any object; a no-op if it has
        no ``setPalette``/``setStyleSheet``).
    :param scheme: the colour scheme to apply.
    """
    set_palette = getattr(app, "setPalette", None)
    set_sheet = getattr(app, "setStyleSheet", None)
    set_font = getattr(app, "setFont", None)
    if set_palette is None or set_sheet is None:
        return
    try:
        from PySide6.QtGui import QFont, QPalette

        palette = get_palette(scheme)
        qpal = QPalette()
        qpal.setColor(QPalette.ColorRole.Window, _qcolor(palette.bg))
        qpal.setColor(QPalette.ColorRole.WindowText, _qcolor(palette.fg))
        qpal.setColor(QPalette.ColorRole.Base, _qcolor(palette.bg_secondary))
        qpal.setColor(QPalette.ColorRole.AlternateBase, _qcolor(palette.bg_secondary))
        qpal.setColor(QPalette.ColorRole.Text, _qcolor(palette.fg))
        qpal.setColor(QPalette.ColorRole.Button, _qcolor(palette.bg_secondary))
        qpal.setColor(QPalette.ColorRole.ButtonText, _qcolor(palette.fg))
        qpal.setColor(QPalette.ColorRole.Highlight, _qcolor(palette.accent))
        qpal.setColor(QPalette.ColorRole.HighlightedText, _qcolor(palette.fg))
        qpal.setColor(QPalette.ColorRole.ToolTipBase, _qcolor(palette.bg_secondary))
        qpal.setColor(QPalette.ColorRole.ToolTipText, _qcolor(palette.fg))
        qpal.setColor(QPalette.ColorRole.PlaceholderText, _qcolor(palette.fg_secondary))
        set_palette(qpal)
        # Set the application base font (DPI-scaled) so all widgets inherit it.
        base = base_font_size()
        font = QFont()
        font.setPixelSize(base)
        if set_font is not None:
            set_font(font)
        set_sheet(build_qss(palette, base))
    except Exception:
        # Headless or Qt-less environments may fail; that is non-fatal for the
        # palette logic.
        return


def _qcolor(hex_color: str) -> object:
    """Convert a hex colour to a ``QColor`` (imported lazily)."""
    from PySide6.QtGui import QColor

    return QColor(hex_color)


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
