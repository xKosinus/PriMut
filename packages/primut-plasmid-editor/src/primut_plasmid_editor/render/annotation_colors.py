"""
Deterministic annotation colours for the plasmid maps.

Every gene on the map gets its own colour (inspired by OVE's gene colouring):

- an explicit ``annotation.color`` always wins;
- primers keep the theme's primer colour (``None`` is returned so the view
  falls back to the theme);
- known antibiotic-resistance genes are matched by name/keywords and get a
  fixed colour per antibiotic class;
- CDS annotations get a colour derived from their name (distinct per gene,
  stable for the same name);
- other features get a colour derived from their name from the same
  colourblind-friendly palette.

A colour is always paired with the annotation's name label, so nothing is
conveyed by colour alone. No Qt is imported here.
"""

from __future__ import annotations

from primut_plasmid_editor.model.annotations import Annotation

#: Fixed colours per antibiotic-resistance class (hex).
RESISTANCE_COLORS: dict[str, str] = {
    "ampicillin": "#e67e22",
    "kanamycin": "#8e44ad",
    "tetracycline": "#27ae60",
    "chloramphenicol": "#2980b9",
    "spectinomycin": "#16a085",
    "erythromycin": "#d81b60",
    "gentamicin": "#c0392b",
    "neomycin": "#7f8c8d",
    "streptomycin": "#2c3e50",
    "rifampicin": "#e84393",
}

#: Lower-cased keywords mapped to the resistance class.
_RESISTANCE_KEYWORDS: tuple[tuple[tuple[str, ...], str], ...] = (
    (("ampr", "bla", "ampicillin", "beta-lactam", "beta lactam", "penicillin"), "ampicillin"),
    (("kanr", "kanamycin", "nptr", "neor"), "kanamycin"),
    (("tetr", "teta", "tetb", "tetracycline"), "tetracycline"),
    (("cat", "cml", "chloramphenicol", "camr"), "chloramphenicol"),
    (("spec", "aada", "spectinomycin"), "spectinomycin"),
    (("erm", "erythromycin"), "erythromycin"),
    (("aac", "gentamicin", "gentr"), "gentamicin"),
    (("neomycin", "neor"), "neomycin"),
    (("str", "streptomycin"), "streptomycin"),
    (("rif", "rifampicin"), "rifampicin"),
)

#: Colourblind-friendly colour palette; names are hashed into stable indices.
_PALETTE: tuple[str, ...] = (
    "#3498db",
    "#e67e22",
    "#2ecc71",
    "#9b59b6",
    "#f1c40f",
    "#e74c3c",
    "#1abc9c",
    "#d35400",
    "#27ae60",
    "#8e44ad",
    "#16a085",
    "#c0392b",
)


def resistance_color(name: str) -> str | None:
    """
    Return the fixed colour for an antibiotic-resistance gene name, or ``None``.

    :param name: the annotation name (e.g. ``"ampR"``, ``"Kanamycin resistance"``).
    :return: the ``#rrggbb`` colour, or ``None`` when not a known resistance gene.
    """
    lowered = name.lower()
    for keywords, resistance_class in _RESISTANCE_KEYWORDS:
        if any(keyword in lowered for keyword in keywords):
            return RESISTANCE_COLORS[resistance_class]
    return None


def _name_color(name: str) -> str:
    """Return a stable palette colour for a gene name."""
    digest = 0
    for char in name:
        digest = (digest * 31 + ord(char)) & 0xFFFFFFFF
    return _PALETTE[digest % len(_PALETTE)]


def _spread_colors(annotations: list[Annotation]) -> dict[str, str]:
    """Assign distinct palette colours, resolving hash collisions by probing forward."""
    result: dict[str, str] = {}
    used: set[str] = set()
    for annotation in annotations:
        if annotation.name in result:
            continue
        start = _PALETTE.index(_name_color(annotation.name))
        for offset in range(len(_PALETTE)):
            candidate = _PALETTE[(start + offset) % len(_PALETTE)]
            if candidate not in used:
                result[annotation.name] = candidate
                used.add(candidate)
                break
        else:
            result[annotation.name] = _PALETTE[start]
    return result


def annotation_colour_map(annotations: list[Annotation]) -> dict[str, str | None]:
    """Return a name -> colour map for all annotations (computed once per paint)."""
    spread = _spread_colors([a for a in annotations if resistance_color(a.name) is None and a.kind != "primer"])
    result: dict[str, str | None] = {}
    for annotation in annotations:
        if annotation.color:
            result[annotation.name] = annotation.color
        elif annotation.kind == "primer":
            result[annotation.name] = None
        else:
            resistance = resistance_color(annotation.name)
            if resistance is not None:
                result[annotation.name] = resistance
            else:
                result[annotation.name] = spread.get(annotation.name) or _name_color(annotation.name)
    return result


def annotation_color_hex(
    annotation: Annotation,
    annotations: list[Annotation] | None = None,
) -> str | None:
    """
    Return the ``#rrggbb`` colour for an annotation.

    :param annotation: the annotation to colour.
    :param annotations: optional full list so genes on the same map get
        distinct colours (collisions resolved by probing the palette).
    :return: the colour hex string, or ``None`` for primers (theme colour).
    """
    if annotation.color:
        return annotation.color
    if annotation.kind == "primer":
        return None
    resistance = resistance_color(annotation.name)
    if resistance is not None:
        return resistance
    if annotations is not None:
        return annotation_colour_map(annotations).get(annotation.name)
    return _name_color(annotation.name)
