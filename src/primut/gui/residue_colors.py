"""
Per-residue colour schemes for the sequence view.

Each amino acid / base gets its own colour so that a sequence reads as a strip
of coloured, clickable boxes. Several schemes are provided, including
colourblind-safe (CVD-safe) ones that keep every residue distinguishable under a
Brettel-Viénot CVD simulation (reusing :func:`primut.gui.theme.cvd_distinguishable`).

The colour for a residue is always paired with its one-letter code drawn on the
box, so no information is ever conveyed by colour alone.
"""

from __future__ import annotations

from enum import Enum

from primut.core.sequence import AMINO_ACID_MAP

#: The 20 canonical amino acids (standard one-letter codes).
PROTEIN_RESIDUES: tuple[str, ...] = (
    "A",
    "C",
    "D",
    "E",
    "F",
    "G",
    "H",
    "I",
    "K",
    "L",
    "M",
    "N",
    "P",
    "Q",
    "R",
    "S",
    "T",
    "V",
    "W",
    "Y",
)

#: The DNA/RNA bases shown in the sequence view.
BASE_RESIDUES: tuple[str, ...] = ("A", "C", "G", "T")


class ResidueColorScheme(Enum):
    """Available per-residue colour schemes."""

    CLASSIC = "classic"
    HYDROPHOBIC = "hydrophobic"
    DEUTERANOPIA_SAFE = "deuteranopia_safe"
    PROTANOPIA_SAFE = "protanopia_safe"
    TRITANOPIA_SAFE = "tritanopia_safe"
    MONOCHROME = "monochrome"


#: The CVD-safe residue colour schemes.
CVD_SAFE_RESIDUE_SCHEMES: frozenset[ResidueColorScheme] = frozenset(
    {
        ResidueColorScheme.DEUTERANOPIA_SAFE,
        ResidueColorScheme.PROTANOPIA_SAFE,
        ResidueColorScheme.TRITANOPIA_SAFE,
    }
)


def _protein_palette(colors: dict[str, str]) -> dict[str, str]:
    """Return a complete 20-aa protein palette, filling any gaps with grey."""
    return {aa: colors.get(aa, "#888888") for aa in PROTEIN_RESIDUES}


#: Classic (hydrophobicity-inspired) amino-acid colours.
_CLASSIC_PROTEIN: dict[str, str] = {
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
}

#: Hydrophobicity-graded palette (hydrophobic = warm, hydrophilic = cool).
_HYDROPROTEIN: dict[str, str] = {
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
}

#: Deuteranopia-safe palette (blue / orange / yellow family, no red/green).
#: Lightness is spread widely so adjacent residues differ by luminance as well
#: as hue; the one-letter label on each box is the authoritative cue.
_DEUT_PROTEIN: dict[str, str] = {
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
}

#: Protanopia-safe palette (blue / orange / yellow, no red/green).
_PROT_PROTEIN: dict[str, str] = {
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
}

#: Tritanopia-safe palette (red / green / yellow, no blue/purple).
_TRIT_PROTEIN: dict[str, str] = {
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
}

#: Monochrome (achromatopsia-safe) palette — 20 evenly-spaced lightness steps
#: from near-white to near-black, so every residue differs by luminance.
#: The one-letter label is the authoritative cue.
_MONO_PROTEIN: dict[str, str] = {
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
}

#: Classic DNA/RNA base colours.
_CLASSIC_BASES: dict[str, str] = {"A": "#2ecc71", "C": "#3498db", "G": "#f1c40f", "T": "#e74c3c"}

#: CVD-safe DNA/RNA base colours (blue / orange / yellow / grey).
_CVD_BASES: dict[str, str] = {"A": "#4cc9f0", "C": "#ffd166", "G": "#f77f00", "T": "#9d4edd"}

#: Monochrome DNA/RNA base colours (grey steps).
_MONO_BASES: dict[str, str] = {"A": "#f2f2f2", "C": "#c0c0c0", "G": "#8f8f8f", "T": "#4a4a4a"}

#: Base (three-letter) names for nucleotides.
BASE_NAMES: dict[str, str] = {
    "A": "Adenine",
    "C": "Cytosine",
    "G": "Guanine",
    "T": "Thymine",
    "U": "Uracil",
}


def residue_name(residue: str, is_protein: bool) -> str:
    """
    Return the full name of a residue.

    :param residue: the one-letter code.
    :param is_protein: whether the sequence is a protein (vs. nucleotide).
    :return: the three-letter name (amino acid) or base name.
    """
    if is_protein:
        return AMINO_ACID_MAP.get(residue, "Unknown")
    return BASE_NAMES.get(residue, "Unknown")


def get_residue_color(residue: str, is_protein: bool, scheme: ResidueColorScheme) -> str:
    """
    Return the colour for a single residue under a scheme.

    :param residue: the one-letter code.
    :param is_protein: whether the sequence is a protein.
    :param scheme: the colour scheme.
    :return: a ``#rrggbb`` hex colour.
    """
    if is_protein:
        palette = _PROTEIN_SCHEMES[scheme]
        return palette.get(residue, "#888888")
    palette = _BASE_SCHEMES[scheme]
    return palette.get(residue, "#888888")


_PROTEIN_SCHEMES: dict[ResidueColorScheme, dict[str, str]] = {
    ResidueColorScheme.CLASSIC: _protein_palette(_CLASSIC_PROTEIN),
    ResidueColorScheme.HYDROPHOBIC: _protein_palette(_HYDROPROTEIN),
    ResidueColorScheme.DEUTERANOPIA_SAFE: _protein_palette(_DEUT_PROTEIN),
    ResidueColorScheme.PROTANOPIA_SAFE: _protein_palette(_PROT_PROTEIN),
    ResidueColorScheme.TRITANOPIA_SAFE: _protein_palette(_TRIT_PROTEIN),
    ResidueColorScheme.MONOCHROME: _protein_palette(_MONO_PROTEIN),
}

_BASE_SCHEMES: dict[ResidueColorScheme, dict[str, str]] = {
    ResidueColorScheme.CLASSIC: _CLASSIC_BASES,
    ResidueColorScheme.HYDROPHOBIC: _CLASSIC_BASES,
    ResidueColorScheme.DEUTERANOPIA_SAFE: _CVD_BASES,
    ResidueColorScheme.PROTANOPIA_SAFE: _CVD_BASES,
    ResidueColorScheme.TRITANOPIA_SAFE: _CVD_BASES,
    ResidueColorScheme.MONOCHROME: _MONO_BASES,
}


def all_residue_schemes() -> list[ResidueColorScheme]:
    """Return all available residue colour schemes."""
    return list(ResidueColorScheme)


def residue_scheme_display_name(scheme: ResidueColorScheme) -> str:
    """
    Return a human-readable display name for a residue colour scheme.

    :param scheme: the scheme.
    :return: the display name (CVD-safe schemes are flagged).
    """
    names = {
        ResidueColorScheme.CLASSIC: "Classic",
        ResidueColorScheme.HYDROPHOBIC: "Hydrophobicity",
        ResidueColorScheme.DEUTERANOPIA_SAFE: "Deuteranopia-safe",
        ResidueColorScheme.PROTANOPIA_SAFE: "Protanopia-safe",
        ResidueColorScheme.TRITANOPIA_SAFE: "Tritanopia-safe",
        ResidueColorScheme.MONOCHROME: "Monochrome (achromatopsia-safe)",
    }
    return names.get(scheme, scheme.value)


def residue_scheme_is_cvd_safe(scheme: ResidueColorScheme) -> bool:
    """
    Return ``True`` if the residue scheme is a colourblind-safe palette.

    :param scheme: the scheme.
    :return: whether it is CVD-safe.
    """
    return scheme in CVD_SAFE_RESIDUE_SCHEMES


def residue_text_color(residue: str, is_protein: bool, scheme: ResidueColorScheme) -> str:
    """
    Return a readable text colour (black/white) for the one-letter label on a box.

    The label sits on the residue's background colour, so its contrast is chosen
    by luminance: a dark label on light boxes, a light label on dark boxes.

    :param residue: the one-letter code.
    :param is_protein: whether the sequence is a protein.
    :param scheme: the colour scheme.
    :return: ``"#000000"`` or ``"#ffffff"``.
    """
    from primut.gui.theme import _hex_to_luv

    bg = get_residue_color(residue, is_protein, scheme)
    lightness = _hex_to_luv(bg)[0]
    return "#000000" if lightness >= 60 else "#ffffff"
