"""
Target mutation parsing and validation for the planner.

Pure logic: parse the pasted target list into :class:`TargetVariant` records,
then validate every mutation against the translated target CDS: the WT residue
must match, the mutant codon must encode the requested residue (honouring a
codon override), two mutations must not share a codon, and no premature stop
may be introduced.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from primut.core.mutation import (
    Mutation,
    mutation_to_string,
    normalize_mutations,
    validate_mutation,
    variant_key,
)
from primut.core.sequence import GENETIC_CODE, best_codon, reverse_complement, translate_dna_to_protein
from primut.planning.model import CDSRef, PlanWarning, PlasmidRef, TargetVariant


@dataclass(frozen=True)
class PlanMutation:
    """A validated mutation with its chosen codon."""

    mutation: str
    position: int
    codon_index: int
    wt_codon: str
    mutant_codon: str
    resulting_codon: str


def parse_target_list(text: str) -> list[TargetVariant]:
    """
    Parse a pasted target list into variants.

    One variant per non-empty line; ``#`` starts a comment; mutations are
    comma- or whitespace-separated; an optional ``label:`` prefix names the
    variant. Mutation strings are upper-cased.

    :param text: the pasted text.
    :return: the parsed target variants (in input order).
    :raises ValueError: if a line has no mutations or a mutation is malformed.
    """
    variants: list[TargetVariant] = []
    for raw_line in text.splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        label = ""
        body = line
        if ":" in line:
            head, _, rest = line.partition(":")
            if head.strip():
                label = head.strip()
                body = rest.strip()
        mutations: list[str] = []
        for token in body.replace(",", " ").split():
            mutations.append(_parse_token(token))
        if not mutations:
            msg = f"target line has no mutations: {raw_line!r}"
            raise ValueError(msg)
        variants.append(TargetVariant(label=label, mutations=tuple(normalize_mutations(mutations))))
    return variants


def _parse_token(token: str) -> str:
    """Parse one mutation token, allowing ``*`` as the mutant residue (stop)."""
    upper = token.strip().upper()
    match = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", upper)
    if not match:
        msg = f"Invalid mutation format: {token!r}"
        raise ValueError(msg)
    return f"{match.group(1)}{int(match.group(2))}{match.group(3)}"


def _parse_mutation_allow_stop(mutation: str) -> Mutation:
    """Parse an already-normalised mutation string (``*`` allowed as the new AA)."""
    match = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", mutation.strip().upper())
    if not match:
        msg = f"Invalid mutation format: {mutation!r}"
        raise ValueError(msg)
    return match.group(1), int(match.group(2)), match.group(3)


def _cds_sequence(plasmid: PlasmidRef, cds: CDSRef) -> str:
    """Return the coding-strand CDS sequence."""
    seq = plasmid.sequence[cds.start : cds.end].upper()
    if cds.strand == -1:
        seq = reverse_complement(seq)
    return seq


def _validate_one_group(
    group: list[Mutation],
    cds_seq: str,
    overrides: dict[int, str] | None,
    target_label: str,
) -> list[PlanMutation]:
    """Validate one variant's mutations and return their :class:`PlanMutation`s."""
    if not group:
        msg = f"target {target_label!r} has an empty mutation list (identical to base)"
        raise ValueError(msg)
    protein = translate_dna_to_protein(cds_seq, table=11)
    codons = [cds_seq[i : i + 3] for i in range(0, len(cds_seq), 3)]
    by_position: dict[int, list[Mutation]] = {}
    for mutation in group:
        position = mutation[1]
        if position < 1 or position > len(protein):
            msg = (
                f"mutation {mutation_to_string(mutation)} in target {target_label!r} "
                f"is outside the CDS (1..{len(protein)})"
            )
            raise ValueError(msg)
        wt_aa = protein[position - 1]
        validate_mutation(mutation, wt_aa)
        by_position.setdefault(position, []).append(mutation)
    conflicts = {pos: muts for pos, muts in by_position.items() if len({m[2] for m in muts}) > 1 or len(muts) > 1}
    if conflicts:
        first = min(conflicts)
        msg = f"mutation conflict in target {target_label!r}: position {first} has more than one mutation"
        raise ValueError(msg)
    plan_mutations: list[PlanMutation] = []
    last_codon = len(protein)
    for mutation in sorted(group, key=lambda m: m[1]):
        _original, position, new_aa = mutation
        codon_index = position - 1
        wt_codon = codons[codon_index]
        override = (overrides or {}).get(position)
        if override is not None:
            override = override.upper()
            if GENETIC_CODE.get(override) != new_aa:
                msg = (
                    f"codon override {override!r} for {mutation_to_string(mutation)} in target "
                    f"{target_label!r} does not encode {new_aa}"
                )
                raise ValueError(msg)
            mutant_codon = override
        else:
            mutant_codon = "TAA" if new_aa == "*" else best_codon(new_aa, wt_codon)
        # Only stops *introduced* by a mutation are premature; stops already present
        # in the wild-type translation (e.g. from wide CDS bounds) are not flagged.
        if (
            GENETIC_CODE.get(mutant_codon, "X") == "*"
            and GENETIC_CODE.get(wt_codon, "X") != "*"
            and position != last_codon
        ):
            msg = f"mutation in target {target_label!r} introduces a premature stop codon"
            raise ValueError(msg)
        plan_mutations.append(
            PlanMutation(
                mutation=mutation_to_string(mutation),
                position=position,
                codon_index=codon_index,
                wt_codon=wt_codon,
                mutant_codon=mutant_codon,
                resulting_codon=mutant_codon,
            )
        )
    return plan_mutations


def validate_targets(
    targets: list[TargetVariant],
    plasmid: PlasmidRef,
    cds: CDSRef,
) -> tuple[list[TargetVariant], list[PlanMutation], list[PlanWarning]]:
    """
    Validate target variants against the target CDS.

    Duplicate mutation sets are merged into the first occurrence with a
    ``duplicate_target`` warning; a variant equal to the base is rejected
    unless it is explicitly labelled ``"WT"``.

    :param targets: the target variants to validate.
    :param plasmid: the base plasmid reference.
    :param cds: the target CDS reference.
    :return: ``(validated_targets, plan_mutations, warnings)``.
    :raises ValueError: for an invalid mutation, WT mismatch, codon conflict,
        premature stop, bad codon override, empty mutation list, or target
        identical to the base.
    """
    cds_seq = _cds_sequence(plasmid, cds)
    seen: dict[str, TargetVariant] = {}
    warnings: list[PlanWarning] = []
    all_mutations: list[PlanMutation] = []
    for target in targets:
        mutations = tuple(normalize_mutations(list(target.mutations)))
        if not mutations:
            if target.label.upper() == "WT":
                seen.setdefault("", TargetVariant(label=target.label, mutations=()))
                continue
            msg = f"target {target.label!r} has an empty mutation list (identical to base)"
            raise ValueError(msg)
        key = variant_key(list(mutations))
        if key in seen:
            warnings.append(
                PlanWarning(
                    code="duplicate_target",
                    message=f"duplicate target mutation set {key} merged into {seen[key].label or key!r}",
                    subject=key,
                )
            )
            continue
        parsed = [_parse_mutation_allow_stop(m) for m in mutations]
        all_mutations.extend(_validate_one_group(parsed, cds_seq, target.codon_overrides, target.label))
        seen[key] = TargetVariant(
            label=target.label,
            mutations=mutations,
            codon_overrides=target.codon_overrides,
            note=target.note,
        )
    return list(seen.values()), all_mutations, warnings
