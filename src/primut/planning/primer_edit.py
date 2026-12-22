"""
Manual primer editing helpers (pure, no Qt, no database).

The primer editor lets the user trim or extend a designed primer by single
bases. The base to add is taken from the template (the plan's base plasmid):
the primer is located on the template (either strand, tolerating the
mismatches that carry the mutation) and the neighbouring template base is read.

After any change :func:`apply_primer_edit` recomputes length-dependent values
(Tm, GC, warnings) and marks the pair ``manual``.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Literal

from primut.core.sequence import calculate_gc_content, calculate_tm, check_gc_content, reverse_complement
from primut.planning.model import PrimerPair

Side = Literal["fwd", "rev"]
End = Literal["5prime", "3prime"]

#: Minimum fraction of identical bases for an approximate template match.
MIN_IDENTITY = 0.8

#: Tm difference (°C) above which a pair gets a warning (same as the designer).
MAX_TM_DIFFERENCE = 3.0

_GENERATED_PREFIXES = ("forward primer GC", "reverse primer GC", "Tm difference")


@dataclass(frozen=True)
class TemplateHit:
    """Where a primer sits on the template: ``reference`` strand and 0-based ``position``."""

    reference: str
    position: int


def locate_primer(primer: str, template: str, *, circular: bool = False) -> TemplateHit | None:
    """
    Find ``primer`` on ``template`` (either strand), tolerating mismatches.

    An exact match wins; otherwise the best window with at least
    :data:`MIN_IDENTITY` identity is used.

    :param primer: the primer sequence (5'→3').
    :param template: the template plasmid sequence.
    :param circular: whether the template is circular (matches may wrap the origin).
    :return: the hit, or ``None`` when nothing matches well enough.
    """
    primer = primer.upper()
    template = template.upper()
    if not primer or len(primer) > len(template):
        return None
    best: tuple[float, TemplateHit] | None = None
    for reference in (template, reverse_complement(template)):
        searchable = reference + reference[: len(primer) - 1] if circular else reference
        exact = searchable.find(primer)
        if exact != -1:
            return TemplateHit(reference, exact)
        max_miss = int(len(primer) * (1 - MIN_IDENTITY))
        for start in range(len(searchable) - len(primer) + 1):
            misses = 0
            for a, b in zip(searchable[start : start + len(primer)], primer, strict=True):
                if a != b:
                    misses += 1
                    if misses > max_miss:
                        break
            else:
                score = 1 - misses / len(primer)
                if best is None or score > best[0]:
                    best = (score, TemplateHit(reference, start))
    return best[1] if best else None


def next_template_base(primer: str, end: End, template: str, *, circular: bool = False) -> str | None:
    """
    Return the template base that would extend ``primer`` at ``end``.

    :param primer: the primer sequence.
    :param end: ``"5prime"`` or ``"3prime"``.
    :param template: the template plasmid sequence.
    :param circular: whether the template is circular.
    :return: the base, or ``None`` if the primer cannot be located or the template ends.
    """
    hit = locate_primer(primer, template, circular=circular)
    if hit is None:
        return None
    reference, position = hit.reference, hit.position
    index = position - 1 if end == "5prime" else position + len(primer)
    if circular:
        return reference[index % len(reference)]
    return reference[index] if 0 <= index < len(reference) else None


def mutated_positions(primer: str, template: str, *, circular: bool = False) -> set[int]:
    """Return the primer indices that differ from the template (the mutation sites)."""
    hit = locate_primer(primer, template, circular=circular)
    if hit is None:
        return set()
    reference = hit.reference + hit.reference if circular else hit.reference
    region = reference[hit.position : hit.position + len(primer)]
    return {i for i, (p, t) in enumerate(zip(primer.upper(), region, strict=False)) if p != t}


def apply_primer_edit(pair: PrimerPair, side: Side, sequence: str) -> PrimerPair:
    """
    Return ``pair`` with one primer replaced by ``sequence``.

    Tm and GC of that primer are recomputed, the generated GC/Tm-difference
    warnings are rebuilt (other warnings are kept) and ``manual`` is set.

    :param pair: the original pair.
    :param side: ``"fwd"`` or ``"rev"``.
    :param sequence: the new primer sequence.
    :return: the updated pair.
    """
    sequence = sequence.upper()
    if side == "fwd":
        pair = replace(
            pair, forward=sequence, forward_tm=calculate_tm(sequence), forward_gc=calculate_gc_content(sequence)
        )
    else:
        pair = replace(
            pair, reverse=sequence, reverse_tm=calculate_tm(sequence), reverse_gc=calculate_gc_content(sequence)
        )
    warnings = [w for w in pair.warnings if not w.startswith(_GENERATED_PREFIXES)]
    for label, seq in (("forward", pair.forward), ("reverse", pair.reverse)):
        _gc, status, _msg = check_gc_content(seq)
        if status != "optimal":
            warnings.append(f"{label} primer GC {status}")
    difference = abs(pair.forward_tm - pair.reverse_tm)
    if difference > MAX_TM_DIFFERENCE:
        warnings.append(f"Tm difference {difference:.1f} °C")
    return replace(pair, warnings=tuple(warnings), manual=True)
