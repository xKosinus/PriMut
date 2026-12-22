"""
Per-residue colour schemes for the editor views (bases and amino acids).

Mirrors the application's residue colour settings without depending on the
application package: the editor package is standalone and only consumes the
scheme name. The colours are always paired with the one-letter code, so no
information is conveyed by colour alone.
"""

from __future__ import annotations

#: The residue colour scheme names (matching ``primut.gui.residue_colors``).
RESIDUE_SCHEMES: tuple[str, ...] = (
    "classic",
    "hydrophobic",
    "deuteranopia_safe",
    "protanopia_safe",
    "tritanopia_safe",
    "monochrome",
)

#: Default scheme name.
DEFAULT_SCHEME = "classic"

#: Amino-acid colours per scheme.
_PROTEIN: dict[str, dict[str, str]] = {
    "classic": {
        "A": "#f6c453",
        "C": "#8fd3f4",
        "D": "#5b8def",
        "E": "#7c4dff",
        "F": "#c98b4e",
        "G": "#a3e635",
        "H": "#2dd4bf",
        "I": "#fb923c",
        "K": "#4f46e5",
        "L": "#facc15",
        "M": "#f472b6",
        "N": "#22d3ee",
        "P": "#c084fc",
        "Q": "#38bdf8",
        "R": "#ef4444",
        "S": "#94a3b8",
        "T": "#a78bfa",
        "V": "#fbbf24",
        "W": "#a855f7",
        "Y": "#eab308",
    },
    "hydrophobic": {
        "A": "#fde68a",
        "C": "#fcd34d",
        "D": "#93c5fd",
        "E": "#60a5fa",
        "F": "#fbbf24",
        "G": "#fef08a",
        "H": "#67e8f9",
        "I": "#f59e0b",
        "K": "#3b82f6",
        "L": "#fcd34d",
        "M": "#fb923c",
        "N": "#a5b4fc",
        "P": "#c4b5fd",
        "Q": "#93c5fd",
        "R": "#2563eb",
        "S": "#bfdbfe",
        "T": "#c7d2fe",
        "V": "#facc15",
        "W": "#f97316",
        "Y": "#fde047",
    },
    "deuteranopia_safe": {
        "A": "#ffbe0b",
        "C": "#48bfe3",
        "D": "#3a0ca3",
        "E": "#9d4edd",
        "F": "#f77f00",
        "G": "#e0e0e0",
        "H": "#023e8a",
        "I": "#ffb703",
        "K": "#4361ee",
        "L": "#ffd166",
        "M": "#c9184a",
        "N": "#80ffdb",
        "P": "#7209b7",
        "Q": "#0096c7",
        "R": "#d62828",
        "S": "#9a8c98",
        "T": "#46227e",
        "V": "#fb8500",
        "W": "#560bad",
        "Y": "#e0a458",
    },
    "protanopia_safe": {
        "A": "#ffca3a",
        "C": "#3ec6f0",
        "D": "#240046",
        "E": "#8338ec",
        "F": "#f48c06",
        "G": "#d8d8d8",
        "H": "#0466c8",
        "I": "#ff8500",
        "K": "#3a0ca3",
        "L": "#ffb703",
        "M": "#c1121f",
        "N": "#4ea8de",
        "P": "#9b5de5",
        "Q": "#00b4d8",
        "R": "#d00000",
        "S": "#b0b7bd",
        "T": "#5a4fcf",
        "V": "#ffab00",
        "W": "#6f1da6",
        "Y": "#e6a117",
    },
    "tritanopia_safe": {
        "A": "#fff3b0",
        "C": "#2a9d8f",
        "D": "#e63946",
        "E": "#c1121f",
        "F": "#e9c46a",
        "G": "#f4f1bb",
        "H": "#588157",
        "I": "#f4a261",
        "K": "#d62828",
        "L": "#ffd60a",
        "M": "#e76f51",
        "N": "#81b29a",
        "P": "#f28c28",
        "Q": "#2a9d8f",
        "R": "#b5179e",
        "S": "#b8b8b8",
        "T": "#7f5539",
        "V": "#ffc300",
        "W": "#9d0208",
        "Y": "#eab308",
    },
    "monochrome": {
        "A": "#ffffff",
        "C": "#f0f0f0",
        "D": "#e0e0e0",
        "E": "#d0d0d0",
        "F": "#c0c0c0",
        "G": "#b0b0b0",
        "H": "#a0a0a0",
        "I": "#909090",
        "K": "#808080",
        "L": "#707070",
        "M": "#606060",
        "N": "#505050",
        "P": "#404040",
        "Q": "#383838",
        "R": "#2f2f2f",
        "S": "#272727",
        "T": "#1f1f1f",
        "V": "#181818",
        "W": "#111111",
        "Y": "#0a0a0a",
    },
}

#: DNA/RNA base colours per scheme (hydrophobic shares the classic bases).
_BASES: dict[str, dict[str, str]] = {
    "classic": {"A": "#2ecc71", "C": "#3498db", "G": "#f1c40f", "T": "#e74c3c"},
    "hydrophobic": {"A": "#2ecc71", "C": "#3498db", "G": "#f1c40f", "T": "#e74c3c"},
    "deuteranopia_safe": {"A": "#4cc9f0", "C": "#ffd166", "G": "#f77f00", "T": "#9d4edd"},
    "protanopia_safe": {"A": "#4cc9f0", "C": "#ffd166", "G": "#f77f00", "T": "#9d4edd"},
    "tritanopia_safe": {"A": "#4cc9f0", "C": "#ffd166", "G": "#f77f00", "T": "#9d4edd"},
    "monochrome": {"A": "#f2f2f2", "C": "#c0c0c0", "G": "#8f8f8f", "T": "#4a4a4a"},
}


def base_color(residue: str, scheme: str = DEFAULT_SCHEME) -> str:
    """Return the ``#rrggbb`` colour for a nucleotide letter under ``scheme``."""
    return _BASES.get(scheme, _BASES[DEFAULT_SCHEME]).get(residue.upper(), "#888888")


def amino_acid_color(residue: str, scheme: str = DEFAULT_SCHEME) -> str:
    """Return the ``#rrggbb`` colour for an amino-acid letter under ``scheme``."""
    return _PROTEIN.get(scheme, _PROTEIN[DEFAULT_SCHEME]).get(residue.upper(), "#888888")


def text_color(background: str) -> str:
    """Return a readable label colour (black or white) for a ``#rrggbb`` background."""
    value = background.lstrip("#")
    if len(value) != 6:
        return "#ffffff"
    red, green, blue = (int(value[i : i + 2], 16) / 255.0 for i in (0, 2, 4))

    def _linear(channel: float) -> float:
        return channel / 12.92 if channel <= 0.04045 else ((channel + 0.055) / 1.055) ** 2.4

    luminance = 0.2126 * _linear(red) + 0.7152 * _linear(green) + 0.0722 * _linear(blue)
    return "#000000" if luminance > 0.4 else "#ffffff"
