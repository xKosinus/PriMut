"""
Mutation parsing, validation, grouping, and splitting for PriMut.

Pure logic — no I/O, no GUI. A *mutation* is represented as a
``tuple[str, int, str]`` of ``(original_aa, position, new_aa)`` and, in its
string form, as ``"A123B"``.
"""

from __future__ import annotations

import re

from primut.core.sequence import GENETIC_CODE, best_codon, reverse_complement

#: A single parsed mutation: (original_amino_acid, 1-based coding position, new_amino_acid).
Mutation = tuple[str, int, str]

_MUTATION_RE = re.compile(r"([A-Z])(\d+)([A-Z])")


def parse_mutation(mut_str: str) -> Mutation:
    """
    Parse a mutation string like ``"A123B"`` into ``("A", 123, "B")``.

    :param mut_str: the mutation in single-letter notation.
    :return: the parsed ``(original_aa, position, new_aa)`` tuple.
    :raises ValueError: if the string does not match the expected format.
    """
    match = _MUTATION_RE.match(mut_str.strip())
    if not match:
        raise ValueError(f"Invalid mutation format: {mut_str!r}")
    return match.group(1), int(match.group(2)), match.group(3)


def mutation_to_string(mut: Mutation) -> str:
    """
    Render a parsed mutation back to its ``"A123B"`` string form.

    :param mut: the parsed mutation tuple.
    :return: the single-letter mutation string.
    """
    original, position, new = mut
    return f"{original}{position}{new}"


def mutation_position(mutation: str) -> int:
    """
    Extract the numeric position from a mutation string like ``"A123B"``.

    :param mutation: the mutation string.
    :return: the integer position, or ``0`` if no digit is present.
    """
    matches = re.findall(r"\d+", mutation)
    return int(matches[0]) if matches else 0


def natural_sort_key(text: str) -> list[str | int]:
    """
    Natural (alphanumeric) sort key — sorts ``"A9"`` before ``"A10"``.

    :param text: the label to derive a sort key from.
    :return: a list of mixed ``str``/``int`` tokens suitable for ``sorted``.
    """
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", text)]


def normalize_mutations(mutations: list[str]) -> list[str]:
    """
    Sort a list of mutation strings by their numeric position.

    :param mutations: raw mutation strings.
    :return: the mutations sorted by position.
    """
    return sorted(mutations, key=mutation_position)


def variant_key(mutations: list[str]) -> str:
    """
    Build a canonical, order-insensitive key for a set of mutations.

    :param mutations: raw mutation strings.
    :return: a comma-joined, position-sorted string.
    """
    return ",".join(normalize_mutations(mutations))


def validate_mutation(mut: Mutation, wt_aa: str) -> None:
    """
    Verify that a mutation's original residue matches the wild-type residue.

    :param mut: the parsed mutation tuple.
    :param wt_aa: the wild-type amino-acid at the mutation position.
    :raises ValueError: if the mutation's original residue differs from ``wt_aa``.
    """
    original, position, _new = mut
    if wt_aa != original:
        raise ValueError(
            f"Mutation {mutation_to_string(mut)} does not match WT residue {wt_aa!r} at position {position}"
        )


def merge_close_mutations(mutations: list[Mutation], max_distance_nt: int = 21) -> list[list[Mutation]]:
    """
    Group mutations that lie within ``max_distance_nt`` of each other.

    :param mutations: parsed mutations.
    :param max_distance_nt: maximum nucleotide distance to merge.
    :return: groups of merged mutations, sorted by position.
    """
    if not mutations:
        return []
    sorted_muts = sorted(mutations, key=lambda m: m[1])
    merged: list[list[Mutation]] = []
    current_group = [sorted_muts[0]]
    for mut in sorted_muts[1:]:
        if (mut[1] - current_group[-1][1]) * 3 <= max_distance_nt:
            current_group.append(mut)
        else:
            merged.append(current_group)
            current_group = [mut]
    merged.append(current_group)
    return merged


def _create_mutated_sequence(
    dna_sequence: str,
    mutations: list[Mutation],
    flank_size_codons: int,
    codon_overrides: dict[int, str] | None = None,
) -> str:
    """Return ``dna_sequence`` with the given mutations applied at the codon level."""
    mutated = list(dna_sequence)
    for original, position, new_aa in mutations:
        idx = ((position - 1) + flank_size_codons) * 3
        # Clamp the codon window to the sequence bounds. Without this, a mutation
        # whose offset lands past the end of the sequence would extend the list
        # (making it longer than the template) and break the strict zip() in
        # count_nt_changes / alignment.
        if idx < 0 or idx >= len(mutated):
            continue
        end = min(idx + 3, len(mutated))
        original_codon = dna_sequence[idx:end].ljust(3, "N")
        override = (codon_overrides or {}).get(position)
        if override is not None and GENETIC_CODE.get(override.upper()) == new_aa:
            new_codon = override.upper()
        else:
            new_codon = best_codon(new_aa, original_codon)
        if GENETIC_CODE.get(original_codon, "X") != original:
            # A mismatch is reported by validate_mutation; keep the mutation anyway.
            pass
        # Only write back as many bases as actually fit in the window.
        mutated[idx:end] = list(new_codon[: end - idx])
    return "".join(mutated)


def apply_mutations_in_cds(
    sequence: str,
    mutations: list[Mutation],
    cds_start: int,
    cds_end: int,
    strand: int = 1,
    codon_overrides: dict[int, str] | None = None,
) -> str:
    """
    Return the full plasmid ``sequence`` with protein-level ``mutations`` applied inside a CDS.

    Mutation positions count codons from the start of the CDS, so they must not be
    applied to the whole plasmid (that would count from its first base). Minus-strand
    CDSs are mutated in coding orientation and written back.

    :param sequence: the full plasmid sequence.
    :param mutations: parsed mutations (codon positions relative to the CDS).
    :param cds_start: 0-based inclusive start of the CDS on the plus strand.
    :param cds_end: 0-based exclusive end of the CDS on the plus strand.
    :param strand: ``1`` (plus) or ``-1`` (minus).
    :param codon_overrides: optional per-position mutant codon overrides.
    :return: the mutated plasmid sequence (unchanged when there are no mutations or the CDS is invalid).
    """
    if not mutations or not 0 <= cds_start < cds_end <= len(sequence):
        return sequence
    region = sequence[cds_start:cds_end]
    if strand < 0:
        region = reverse_complement(region)
    region = apply_mutations(region, mutations, 0, codon_overrides=codon_overrides)
    if strand < 0:
        region = reverse_complement(region)
    return sequence[:cds_start] + region + sequence[cds_end:]


def count_nt_changes(
    wt_seq: str,
    mutations: list[Mutation],
    flank_size_codons: int = 0,
    codon_overrides: dict[int, str] | None = None,
) -> int:
    """
    Count the nucleotide changes introduced by ``mutations`` relative to ``wt_seq``.

    :param wt_seq: the (un-mutated) template sequence.
    :param mutations: parsed mutations.
    :param flank_size_codons: codon offset of the CDS start within ``wt_seq``.
    :param codon_overrides: optional per-position mutant codon overrides.
    :return: the number of differing nucleotides.
    """
    mutated = _create_mutated_sequence(wt_seq, mutations, flank_size_codons, codon_overrides)
    return sum(1 for a, b in zip(wt_seq, mutated, strict=True) if a != b)


def split_by_max_nt_changes(
    wt_seq: str,
    mutation_group: list[Mutation],
    max_nt_changes: int = 6,
    flank_size_codons: int = 0,
    codon_overrides: dict[int, str] | None = None,
) -> list[list[Mutation]]:
    """
    Split a mutation group so that each sub-group introduces at most ``max_nt_changes``.

    :param wt_seq: the (un-mutated) template sequence.
    :param mutation_group: parsed mutations to split.
    :param max_nt_changes: maximum allowed nucleotide changes per sub-group.
    :param flank_size_codons: codon offset of the CDS start within ``wt_seq``.
    :param codon_overrides: optional per-position mutant codon overrides.
    :return: a list of sub-groups, each ≤ ``max_nt_changes`` nt changes.
    """
    sorted_muts = sorted(mutation_group, key=lambda m: m[1])
    split_groups: list[list[Mutation]] = []
    current: list[Mutation] = []
    for mut in sorted_muts:
        test = [*current, mut]
        if count_nt_changes(wt_seq, test, flank_size_codons, codon_overrides) > max_nt_changes:
            if current:
                split_groups.append(current)
            current = [mut]
        else:
            current = test
    if current:
        split_groups.append(current)
    return split_groups


def apply_mutations(
    dna_sequence: str,
    mutations: list[Mutation],
    flank_size_codons: int = 0,
    codon_overrides: dict[int, str] | None = None,
) -> str:
    """
    Return ``dna_sequence`` with the given mutations applied.

    :param dna_sequence: the template sequence.
    :param mutations: parsed mutations.
    :param flank_size_codons: codon offset of the CDS start within ``dna_sequence``.
    :param codon_overrides: optional per-position mutant codon overrides.
    :return: the mutated sequence.
    """
    return _create_mutated_sequence(dna_sequence, mutations, flank_size_codons, codon_overrides)
