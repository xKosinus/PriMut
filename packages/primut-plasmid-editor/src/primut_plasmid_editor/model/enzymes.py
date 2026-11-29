"""
Restriction enzyme cutsites for the plasmid editor.

A :class:`Cutsite` is the 0-based cut coordinate of one restriction enzyme on a
sequence, with the strand the enzyme acts on and its recognition site. The
curated :data:`COMMON_ENZYMES` set covers the enzymes most often used in
cloning; unknown names raise :class:`ValueError`.
"""

from __future__ import annotations

from dataclasses import dataclass

from Bio import Restriction
from Bio.Seq import Seq


@dataclass(frozen=True)
class Cutsite:
    """A single restriction enzyme cut site on a sequence."""

    enzyme: str
    position: int
    strand: int
    recognition: str


#: Curated set of common restriction enzymes, in display order.
COMMON_ENZYMES: list[str] = [
    "EcoRI",
    "BamHI",
    "HindIII",
    "XhoI",
    "SalI",
    "PstI",
    "NotI",
    "NcoI",
    "NdeI",
    "XbaI",
    "SpeI",
    "KpnI",
    "SacI",
    "SmaI",
    "BsaI",
    "BsmBI",
]


def available_enzymes() -> list[str]:
    """
    Return the curated list of common restriction enzyme names.

    The returned list is the curated :data:`COMMON_ENZYMES` set, which does not
    support custom enzymes.
    """
    return list(COMMON_ENZYMES)


def _enzyme_class(name: str) -> type:
    """Return the Biopython enzyme class for ``name``, raising ``ValueError`` for unknown names."""
    enzyme = getattr(Restriction, name, None)
    if enzyme is None or not isinstance(enzyme, type):
        msg = f"unknown enzyme {name!r}; only the curated common set is supported"
        raise ValueError(msg)
    return enzyme


def _strand(enzyme: type) -> int:
    """
    Return the strand the enzyme acts on.

    ``1`` for enzymes that cut the plus strand (most palindromic enzymes); ``-1``
    for enzymes that cut the minus strand (e.g. ``BsaI``).
    """
    if enzyme.__name__ in ("BsaI", "BsmBI"):
        return -1
    return 1


def _cut_positions(enzyme: type, sequence: str, *, circular: bool) -> list[int]:
    """
    Return the 0-based cut coordinates of ``enzyme`` on ``sequence``.

    Biopython's :meth:`search` reports 1-based positions; this subtracts 1 to
    convert to 0-based coordinates. For circular sequences the search wraps the
    origin, so sites that cross the 0 boundary are found and deduplicated.
    """
    linear = not circular
    seq = Seq(sequence.upper())
    positions = [int(pos) - 1 for pos in enzyme.search(seq, linear=linear)]
    # Deduplicate positions (a site that crosses the origin may be reported twice
    # in a circular search; keep the first occurrence).
    seen: set[int] = set()
    unique: list[int] = []
    for pos in positions:
        if pos not in seen:
            seen.add(pos)
            unique.append(pos)
    return unique


def find_cutsites(
    sequence: str,
    enzymes: list[str] | None = None,
    circular: bool = True,
) -> list[Cutsite]:
    """
    Return the :class:`Cutsite` for every requested enzyme found on ``sequence``.

    ``enzymes`` defaults to the curated :data:`COMMON_ENZYMES` set. Each
    :class:`Cutsite.position` is 0-based; ``strand`` is ``1`` for plus-strand
    cuts and ``-1`` for minus-strand cuts. For ``circular=True`` the search
    wraps the origin and duplicate positions are removed.
    """
    if enzymes is None:
        names = list(COMMON_ENZYMES)
    else:
        names = enzymes
    cuts: list[Cutsite] = []
    for name in names:
        enzyme = _enzyme_class(name)
        recognition = str(enzyme.site)
        strand = _strand(enzyme)
        for pos in _cut_positions(enzyme, sequence, circular=circular):
            cuts.append(Cutsite(enzyme=name, position=pos, strand=strand, recognition=recognition))
    return cuts
