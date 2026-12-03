"""
Restriction enzyme cutsites for the plasmid editor.

A :class:`Cutsite` is the 0-based cut coordinate of one restriction enzyme on a
sequence, with the strand the enzyme acts on and its recognition site. The
curated :data:`COMMON_ENZYMES` set covers the palindromic enzymes most often
used in cloning; non-palindromic enzymes are out of scope. Unknown names
raise :class:`ValueError`.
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
]


def available_enzymes() -> list[str]:
    """
    Return the curated list of common restriction enzyme names.

    The returned list is the curated :data:`COMMON_ENZYMES` set, which does not
    support custom enzymes.
    """
    return list(COMMON_ENZYMES)


def _enzyme_class(name: str) -> type:
    """
    Return the Biopython enzyme class for ``name``.

    Raises ``ValueError`` for names outside the curated :data:`COMMON_ENZYMES`
    set; custom enzymes (including the non-palindromic ``BsaI``/``BsmBI``) are
    out of scope for Phase 2A.
    """
    if name not in COMMON_ENZYMES:
        msg = f"unsupported enzyme {name!r}; only the curated common set is supported"
        raise ValueError(msg)
    enzyme = getattr(Restriction, name, None)
    if enzyme is None or not isinstance(enzyme, type):  # pragma: no cover - curated names all resolve
        msg = f"unknown enzyme {name!r}; Biopython has no such enzyme"
        raise ValueError(msg)
    return enzyme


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

    ``enzymes`` defaults to the curated :data:`COMMON_ENZYMES` set, which is
    restricted to palindromic enzymes. Each :class:`Cutsite.position` is the
    0-based cut coordinate and ``strand`` is ``1``. For ``circular=True`` the
    search wraps the origin and duplicate positions are removed.
    """
    if enzymes is None:
        names = list(COMMON_ENZYMES)
    else:
        names = enzymes
    cuts: list[Cutsite] = []
    for name in names:
        enzyme = _enzyme_class(name)
        recognition = str(enzyme.site)
        for pos in _cut_positions(enzyme, sequence, circular=circular):
            cuts.append(Cutsite(enzyme=name, position=pos, strand=1, recognition=recognition))
    return cuts
