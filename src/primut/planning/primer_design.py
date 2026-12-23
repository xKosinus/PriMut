"""
Plasmid primer window and per-step primer design.

Pure helpers wrapping :class:`primut.core.primer_design.PrimerGenerator`:

- :func:`extract_window` / :func:`window_from_sequence` cut a
  ``flank + CDS + stop + flank`` window out of a plasmid (clipped at linear
  bounds, wrapped around the origin for circular plasmids, reverse-complemented
  for minus-strand CDS) so the generator's codon arithmetic is always valid.
- :func:`design_step_primers` designs the primer pairs for one plan step
  against the parent construct's actual sequence and maps the generator's
  window-relative coordinates to **plasmid-relative** coordinates.

Coordinate convention for :class:`~primut.planning.model.PrimerPair`:

- ``overlap_start``/``overlap_end``: the half-open plasmid interval of the
  primer overlap (where the step's mutations sit).
- ``binding_start``/``binding_end``: ``overlap_start .. overlap_start +
  len(forward_primer)`` (the forward primer binds the mutated strand from the
  overlap start).
- On the minus strand both intervals are mirrored with
  ``len(plasmid_sequence) - coord`` (start/end swapped).
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from typing import Any

from primut.core.mutation import apply_mutations, merge_close_mutations, parse_mutation, split_by_max_nt_changes
from primut.core.primer_design import PrimerGenerator, PrimerSet
from primut.core.sequence import reverse_complement
from primut.planning.model import CDSRef, PlasmidRef, PrimerPair, PrimerSettings


@dataclass(frozen=True)
class PrimerWindow:
    """A CDS window cut from a plasmid, ready for :class:`PrimerGenerator`."""

    sequence: str
    flank_bases: int
    window_start: int
    reverse: bool = False
    circular: bool = False


@dataclass(frozen=True)
class StepPrimerResult:
    """The outcome of designing primers for one plan step."""

    primers: tuple[PrimerPair, ...] = ()
    needs_manual_design: bool = False
    warnings: tuple[str, ...] = ()


def _cut_window(sequence: str, cds: CDSRef, topology: str, flank: int) -> PrimerWindow:
    """Cut a CDS window from ``sequence`` (see module docstring for the rules)."""
    seq = sequence.upper()
    n = len(seq)
    start, end = cds.start, cds.end
    if cds.strand == -1:
        # Work on the plus strand first, then reverse-complement the result.
        reverse = True
    else:
        reverse = False
    available_left = start
    available_right = n - end
    if topology == "circular":
        # Flanks wrap around the origin; the generator expects ``flank`` bases on
        # each side, so repeat the circular sequence if the plasmid is shorter.
        flank_bases = flank
        window_start = (start - flank) % n
        total = flank + (end - start) + flank
        parts: list[str] = []
        idx = window_start
        while sum(len(p) for p in parts) < total:
            take = min(n - idx, total - sum(len(p) for p in parts))
            parts.append(seq[idx : idx + take])
            idx = (idx + take) % n
        window_seq = "".join(parts)
    else:
        left_len = min(flank, available_left)
        right_len = min(flank, available_right)
        # The generator assumes flank_size_bases starts the CDS; keep the flank a
        # whole number of codons so the codon arithmetic stays exact.
        left_len = (left_len // 3) * 3
        right_len = (right_len // 3) * 3
        window_start = start - left_len
        window_seq = seq[window_start : end + right_len]
        flank_bases = left_len
    if reverse:
        return PrimerWindow(
            sequence=reverse_complement(window_seq),
            flank_bases=flank_bases,
            window_start=window_start,
            reverse=True,
            circular=topology == "circular",
        )
    return PrimerWindow(
        sequence=window_seq,
        flank_bases=flank_bases,
        window_start=window_start,
        reverse=False,
        circular=topology == "circular",
    )


def extract_window(plasmid: PlasmidRef, cds: CDSRef, flank: int = 30) -> PrimerWindow:
    """
    Cut the CDS window from the base plasmid.

    :param plasmid: the base plasmid reference.
    :param cds: the target CDS (half-open coordinates, strand ±1).
    :param flank: flank bases to include on each side (default 30).
    :return: the :class:`PrimerWindow`.
    """
    return _cut_window(plasmid.sequence, cds, plasmid.topology, flank)


def window_from_sequence(sequence: str, cds: CDSRef, topology: str, flank: int = 30) -> PrimerWindow:
    """
    Cut the CDS window from an arbitrary (e.g. parent-construct) sequence.

    :param sequence: the full plasmid sequence of the parent construct.
    :param cds: the target CDS.
    :param topology: ``"circular"`` or ``"linear"``.
    :param flank: flank bases to include on each side (default 30).
    :return: the :class:`PrimerWindow`.
    """
    return _cut_window(sequence, cds, topology, flank)


def _to_plasmid_coords(window: PrimerWindow, start: int, end: int, plasmid_length: int) -> tuple[int, int]:
    """
    Map a half-open window interval to plasmid coordinates.

    Reverse-strand windows map by mirroring around the window's physical span
    ``[window_start, window_start + len(window.sequence))``; circular windows
    wrap modulo the plasmid length (an interval crossing the origin is clipped
    at the plasmid end).
    """
    if window.reverse:
        length = len(window.sequence)
        p_start = window.window_start + length - end
        p_end = window.window_start + length - start
        return max(p_start, 0), min(p_end, plasmid_length)
    if window.circular:
        left = (window.window_start + start) % plasmid_length
        right = left + (end - start)
        return left, min(right, plasmid_length)
    return window.window_start + start, window.window_start + end


def _locate_overlap(primer_set: PrimerSet, mutated_window: str, flank_bases: int) -> tuple[int, int]:
    """Locate the primer set's overlap sequence in the mutated window."""
    overlap = primer_set.overlap_sequence.upper()
    codon_positions = [parse_mutation(m)[1] for m in primer_set.mutations]
    if codon_positions:
        centre_codon = (min(codon_positions) - 1 + flank_bases // 3) * 3
    else:
        centre_codon = len(mutated_window) // 2
    # Prefer the occurrence closest to the mutation codons.
    best_start = 0
    best_distance = 10**9
    search_from = 0
    while True:
        idx = mutated_window.find(overlap, search_from)
        if idx < 0:
            break
        distance = abs(idx - centre_codon)
        if distance < best_distance:
            best_distance = distance
            best_start = idx
        search_from = idx + 1
    return best_start, best_start + len(overlap)


def _pair_from_primer_set(
    primer_set: PrimerSet,
    mutated_window: str,
    window: PrimerWindow,
    plasmid_length: int,
) -> PrimerPair:
    """Map one generator :class:`PrimerSet` to a plasmid-relative :class:`PrimerPair`."""
    overlap_start, overlap_end = _locate_overlap(primer_set, mutated_window, window.flank_bases)
    binding_start = overlap_start
    binding_end = overlap_start + len(primer_set.forward_primer)
    p_overlap_start, p_overlap_end = _to_plasmid_coords(window, overlap_start, overlap_end, plasmid_length)
    p_binding_start, p_binding_end = _to_plasmid_coords(window, binding_start, binding_end, plasmid_length)
    flank_nt = window.flank_bases
    forward_span = (overlap_start, overlap_start + len(primer_set.forward_primer))
    reverse_span = (overlap_end - len(primer_set.reverse_primer), overlap_end)

    def covered(span: tuple[int, int]) -> tuple[str, ...]:
        """Return the step mutations whose whole codon lies inside ``span``."""
        return tuple(
            m
            for m in primer_set.mutations
            if span[0] <= (parse_mutation(m)[1] - 1) * 3 + flank_nt
            and (parse_mutation(m)[1] - 1) * 3 + flank_nt + 3 <= span[1]
        )

    warnings: list[str] = []
    if primer_set.forward_gc_status not in ("ok", "optimal"):
        warnings.append(f"forward primer GC {primer_set.forward_gc_status}")
    if primer_set.reverse_gc_status not in ("ok", "optimal"):
        warnings.append(f"reverse primer GC {primer_set.reverse_gc_status}")
    if primer_set.tm_difference > 3.0:
        warnings.append(f"Tm difference {primer_set.tm_difference:.1f} °C")
    return PrimerPair(
        forward=primer_set.forward_primer,
        reverse=primer_set.reverse_primer,
        forward_tm=primer_set.forward_tm,
        reverse_tm=primer_set.reverse_tm,
        forward_gc=primer_set.forward_gc_content,
        reverse_gc=primer_set.reverse_gc_content,
        mutations=tuple(primer_set.mutations),
        binding_start=p_binding_start,
        binding_end=p_binding_end,
        overlap_start=p_overlap_start,
        overlap_end=p_overlap_end,
        warnings=tuple(warnings),
        manual=False,
        overlap_tm=primer_set.overlap_tm,
        forward_mutations=covered(forward_span),
        reverse_mutations=covered(reverse_span),
    )


def design_step_primers(
    step_mutations: list[str],
    parent_sequence: str,
    cds: CDSRef,
    window: PrimerWindow,
    settings: PrimerSettings,
    parent_mutations: tuple[str, ...] = (),
    codon_overrides: dict[int, str] | None = None,
) -> StepPrimerResult:
    """
    Design the primer pairs for one plan step against the parent construct.

    :param step_mutations: the canonical mutation strings introduced by the step.
    :param parent_sequence: the full plasmid sequence of the parent construct.
    :param cds: the target CDS.
    :param window: the parent's primer window (see :func:`window_from_sequence`).
    :param settings: primer-design parameters.
    :param parent_mutations: the parent's mutations (applied to the window before
        designing, so successive builds design on the already-mutated template).
    :param codon_overrides: optional per-position mutant codon overrides.
    :return: the :class:`StepPrimerResult` (failure → ``needs_manual_design``).
    """
    plasmid_length = len(parent_sequence)
    try:
        if not step_mutations:
            msg = "no mutations for step"
            raise ValueError(msg)
        window_seq = window.sequence
        if parent_mutations:
            parsed_parent = [parse_mutation(m) for m in parent_mutations]
            window_seq = apply_mutations(
                window.sequence,
                parsed_parent,
                window.flank_bases // 3,
                codon_overrides=codon_overrides,
            )
        parsed_step = [parse_mutation(m) for m in step_mutations]
        cds_len = cds.end - cds.start
        for mutation in step_mutations:
            position = parse_mutation(mutation)[1]
            if position < 1 or (position - 1) * 3 + 3 > cds_len:
                msg = f"mutation {mutation} lies outside the CDS ({cds_len} bp)"
                raise ValueError(msg)
        # Validate the grouping rules before calling the generator so an
        # impossible group surfaces as a warning rather than a crash.
        for group in merge_close_mutations(parsed_step, settings.merge_distance_nt):
            split_by_max_nt_changes(
                window_seq,
                group,
                settings.max_nt_changes,
                window.flank_bases // 3,
                codon_overrides=codon_overrides,
            )
        generator = PrimerGenerator(flank_size_bases=window.flank_bases)
        # Pre-apply the step's mutations with the codon overrides so the
        # generator's template already carries the requested codons (its
        # internal best-codon choice then keeps the original codon when valid).
        pre_mutated = apply_mutations(
            window_seq,
            parsed_step,
            window.flank_bases // 3,
            codon_overrides=codon_overrides,
        )
        primer_sets = generator.generate_primers(pre_mutated, list(step_mutations))
        if not primer_sets:
            msg = "no primer sets designed"
            raise ValueError(msg)
        # Locate overlaps against the window with the step's mutations applied
        # progressively (the generator designs each set on the previous result).
        mutated = pre_mutated
        primers: list[PrimerPair] = []
        applied: list[str] = []
        for primer_set in primer_sets:
            applied.extend(primer_set.mutations)
            mutated = apply_mutations(
                window_seq,
                [parse_mutation(m) for m in applied],
                window.flank_bases // 3,
                codon_overrides=codon_overrides,
            )
            primers.append(_pair_from_primer_set(primer_set, mutated, window, plasmid_length))
        return StepPrimerResult(primers=tuple(primers), needs_manual_design=False, warnings=())
    except Exception as error:
        return StepPrimerResult(primers=(), needs_manual_design=True, warnings=(f"primer design failed: {error}",))


def primer_pair_to_dict(pair: PrimerPair) -> dict[str, Any]:
    """Return a JSON-compatible dictionary for one primer pair."""
    return pair.to_dict()


def primer_pair_from_dict(data: dict[str, Any]) -> PrimerPair:
    """Rebuild a primer pair from :func:`primer_pair_to_dict` output."""
    return PrimerPair.from_dict(data)


def step_primers_to_json(result: StepPrimerResult) -> str:
    """
    Serialise a :class:`StepPrimerResult` to the ``PlanStep.primer_set_json`` format.

    :param result: the primer design result.
    :return: a JSON string.
    """
    payload = {
        "primers": [primer_pair_to_dict(p) for p in result.primers],
        "needs_manual_design": result.needs_manual_design,
        "warnings": list(result.warnings),
    }
    return json.dumps(payload)


def step_primers_from_json(text: str) -> tuple[tuple[PrimerPair, ...], bool, tuple[str, ...]]:
    """
    Parse ``PlanStep.primer_set_json`` back into primers, manual flag, and warnings.

    :param text: the stored JSON string (``"{}"`` yields an empty result).
    :return: ``(primers, needs_manual_design, warnings)``.
    """
    data = json.loads(text) if text and text.strip() else {}
    primers = tuple(primer_pair_from_dict(p) for p in data.get("primers", []))
    needs_manual = bool(data.get("needs_manual_design", False))
    warnings = tuple(str(w) for w in data.get("warnings", []))
    return primers, needs_manual, warnings
