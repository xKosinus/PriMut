"""
SDM primer design for PriMut.

The :class:`PrimerGenerator` turns a wild-type DNA sequence (CDS + 30 bp flanks)
and a list of mutations into forward/reverse primer pairs with balanced melting
temperatures, optimal overlaps, and GC checks. Close mutations are merged and
groups with too many nucleotide changes are split. The design algorithm is a
port of the legacy implementation, rewritten with type annotations and a
``pydantic`` :class:`PrimerSet` dataclass.
"""

from __future__ import annotations

from pydantic.dataclasses import dataclass

from primut.core import mutation as mut
from primut.core.mutation import Mutation, parse_mutation
from primut.core.sequence import (
    GENETIC_CODE,
    best_codon,
    calculate_gc_content,
    calculate_tm,
    check_gc_content,
    reverse_complement,
)


@dataclass(frozen=True)
class PrimerSet:
    """A forward/reverse primer pair for one mutation sub-group."""

    set_id: str
    depends_on: list[str]
    mutations: list[str]
    all_covered_mutations: list[str]
    overlap_sequence: str
    overlap_tm: float
    forward_primer: str
    reverse_primer: str
    forward_tm: float
    reverse_tm: float
    forward_length: int
    reverse_length: int
    overlap_length: int
    tm_difference: float
    forward_gc_content: float
    forward_gc_status: str
    reverse_gc_content: float
    reverse_gc_status: str
    overlap_gc_content: float
    overlap_gc_status: str


class PrimerGenerator:
    """SDM primer generator with multi-criteria overlap scoring."""

    MIN_PRIMER_LEN = 30
    MIN_EXTENSION_LEN = 15
    TARGET_TM = 68.0
    MIN_TM = 55.0
    MAX_TM_DIFF = 3.0
    MAX_OVERLAP_LEN = 15
    MAX_PRIMER_LEN = 45
    MAX_MUT_NT = 6
    MERGE_DIST_NT = 21
    MIN_FLANK_AFTER_MUTATION = 2

    def __init__(self, flank_size_bases: int = 30) -> None:
        """
        Create a primer generator.

        :param flank_size_bases: nucleotides of flanking sequence upstream and
            downstream of the CDS (default 30).
        """
        self.flank_size_bases = flank_size_bases
        self.flank_size_codons = flank_size_bases // 3

    # ------------------------------------------------------------------
    # Sequence validation
    # ------------------------------------------------------------------

    def check_sequence_validity(self, dna: str, flank_size: int = 30) -> tuple[bool, tuple[str, str] | None]:
        """
        Validate the template sequence.

        Checks that the length is a multiple of 3, the CDS start codon (ATG) is
        at the expected position, and a stop codon is present at the expected
        end of the CDS.

        :param dna: the full template (flanks + CDS + stop).
        :param flank_size: the expected flank size in nucleotides.
        :return: ``(ok, problem)`` where ``problem`` is a message tuple or ``None``.
        """
        seq = dna.upper().strip()
        if not seq:
            return False, ("empty", "The DNA sequence is empty")
        if len(seq) % 3 != 0:
            return False, ("length", f"Sequence length {len(seq)} is not a multiple of 3")
        cds_start = flank_size
        start_codon = seq[cds_start : cds_start + 3]
        if start_codon != "ATG":
            return False, ("start_codon", f"Expected ATG at position {cds_start}, found {start_codon}")
        protein_len = (len(seq) - flank_size) // 3
        stop_index = cds_start + (protein_len - 1) * 3
        stop_codon = seq[stop_index : stop_index + 3]
        if stop_codon not in GENETIC_CODE or GENETIC_CODE[stop_codon] != "*":
            return False, ("stop_codon", f"Expected a stop codon at position {stop_index}, found {stop_codon}")
        return True, None

    def validate_mutations(self, dna: str, variant_list: list[list[str]]) -> None:
        """
        Validate that every mutation matches the wild-type residue.

        :param dna: the full template sequence.
        :param variant_list: a list of variants, each a list of mutation strings.
        :raises ValueError: if a mutation's original residue differs from the WT.
        """
        for variant in variant_list:
            for mut_str in variant:
                original, position, _new = parse_mutation(mut_str)
                codon_start = (position - 1 + self.flank_size_codons) * 3
                codon_seq = dna[codon_start : codon_start + 3]
                wt_aa = GENETIC_CODE.get(codon_seq, "X")
                if wt_aa != original:
                    raise ValueError(
                        f"Mutation {mut_str} does not match WT residue {wt_aa!r} "
                        f"at coding position {position} (codon {codon_seq})"
                    )

    # ------------------------------------------------------------------
    # Codon / sequence helpers
    # ------------------------------------------------------------------

    def get_best_codon(self, amino_acid: str, original_codon: str) -> str:
        """
        Return ``original_codon`` if it codes for ``amino_acid``, else the first.

        :param amino_acid: the target amino-acid code.
        :param original_codon: the codon currently at the position.
        :return: a codon encoding ``amino_acid``.
        """
        return best_codon(amino_acid, original_codon)

    def create_mutated_sequence(self, dna: str, mutations: list[Mutation], flank_size_codons: int | None = None) -> str:
        """
        Return ``dna`` with the given mutations applied.

        :param dna: the template sequence.
        :param mutations: parsed mutations.
        :param flank_size_codons: codon offset override (defaults to the generator's).
        :return: the mutated sequence.
        """
        flank = self.flank_size_codons if flank_size_codons is None else flank_size_codons
        return mut.apply_mutations(dna, mutations, flank)

    # ------------------------------------------------------------------
    # Overlap optimisation
    # ------------------------------------------------------------------

    @staticmethod
    def _extension_mutation_span(mutation_positions: list[int], overlap_start: int, overlap_end: int) -> int:
        """Return the span (nt) of mutation codons falling outside the overlap."""
        outside = [p for p in mutation_positions if p < overlap_start or p >= overlap_end]
        return (max(outside) - min(outside)) if outside else 0

    def _find_optimal_overlap(
        self,
        mutated_seq: str,
        codon_starts: list[int],
        codon_ends: list[int],
    ) -> tuple[int, int, float]:
        """
        Find the best overlap window covering the mutation codons.

        :param mutated_seq: the (already-mutated) sequence.
        :param codon_starts: start indices of the mutation codons.
        :param codon_ends: end indices of the mutation codons (unused).
        :return: ``(overlap_start, overlap_end, overlap_tm)``.
        """
        min_inside_flank = 4
        crit_flank_limit = 2
        reverse_flank_weight = 2.0
        forward_flank_weight = 1.5
        wt_inside_weight = 0.5
        penalty_per_missing = 50
        upstream_bias_weight = 0.2

        mutation_positions = sorted(set(codon_starts))
        seq_len = len(mutated_seq)

        def search_len(curr_len: int) -> tuple[int, int, float, tuple[int, int], float]:
            best_score = -1e9
            best: tuple[int, int, float, tuple[int, int], float] = (0, 0, 0.0, (0, 0), best_score)
            for start_pos in range(0, seq_len - curr_len + 1):
                end_pos = start_pos + curr_len
                muts_inside = [m for m in mutation_positions if start_pos <= m < end_pos]
                if not muts_inside:
                    continue
                first_inside = min(muts_inside)
                last_inside = max(muts_inside)
                rev_flank = first_inside - start_pos
                fwd_flank = end_pos - (last_inside + 3)
                if rev_flank < crit_flank_limit or fwd_flank < crit_flank_limit:
                    continue
                count = len(muts_inside)
                ext_span = self._extension_mutation_span(mutation_positions, start_pos, end_pos)
                overlap_seq = mutated_seq[start_pos:end_pos]
                overlap_tm = calculate_tm(overlap_seq)
                total_mut_nt = count * 3
                total_wt_nt = curr_len - total_mut_nt
                flank_penalty = 0
                if fwd_flank < min_inside_flank:
                    flank_penalty += (min_inside_flank - fwd_flank) * penalty_per_missing
                if rev_flank < min_inside_flank:
                    flank_penalty += (min_inside_flank - rev_flank) * penalty_per_missing
                score = (
                    count * 1000
                    + fwd_flank * forward_flank_weight
                    + rev_flank * reverse_flank_weight
                    + total_wt_nt * wt_inside_weight
                    - ext_span * 10
                    - flank_penalty
                    - abs(overlap_tm - self.TARGET_TM)
                    - start_pos * upstream_bias_weight
                )
                if score > best[4]:
                    best = (start_pos, end_pos, overlap_tm, (fwd_flank, rev_flank), score)
            return best

        s, e, tm, (ff, rf), _ = search_len(self.MAX_OVERLAP_LEN)
        if ff >= min_inside_flank and rf >= min_inside_flank:
            return s, e, tm

        best_candidate: tuple[int, int, float] | None = None
        best_score = -1e9
        for extra in (1, 2):
            cs, ce, ctm, _, cscore = search_len(self.MAX_OVERLAP_LEN + extra)
            if cscore > best_score:
                best_candidate = (cs, ce, ctm)
                best_score = cscore
        if best_candidate is not None:
            return best_candidate

        first_mut = min(mutation_positions)
        last_mut = max(mutation_positions)
        centre = (first_mut + last_mut) // 2
        best_start = max(0, centre - self.MAX_OVERLAP_LEN // 2)
        best_end = min(seq_len, best_start + self.MAX_OVERLAP_LEN)
        return best_start, best_end, calculate_tm(mutated_seq[best_start:best_end])

    # ------------------------------------------------------------------
    # Primer extension
    # ------------------------------------------------------------------

    def _required_primer_reach(
        self,
        seq_len: int,
        codon_starts: list[int],
        overlap_start: int,
        overlap_end: int,
    ) -> tuple[int, int] | None:
        """
        Return how far the primers must extend so that no mutation codon is left out.

        Mutations inside the overlap are in both primers. A mutation downstream of the overlap has to be
        in the forward primer, followed by ``MIN_FLANK_AFTER_MUTATION`` template bases; one upstream of
        the overlap has to be in the reverse primer, preceded by as many bases.

        :param seq_len: length of the template.
        :param codon_starts: start indices of the mutation codons.
        :param overlap_start: start of the overlap window.
        :param overlap_end: end of the overlap window.
        :return: ``(forward_end, reverse_start)`` template indices the primers must reach, or ``None``
            if that needs a primer longer than ``MAX_PRIMER_LEN`` or runs off the template.
        """
        flank = self.MIN_FLANK_AFTER_MUTATION
        forward_end = overlap_end
        reverse_start = overlap_start
        for start in codon_starts:
            if start >= overlap_end:
                forward_end = max(forward_end, start + 3 + flank)
            elif start < overlap_start:
                reverse_start = min(reverse_start, start - flank)
        if forward_end > seq_len or reverse_start < 0:
            return None
        if forward_end - overlap_start > self.MAX_PRIMER_LEN or overlap_end - reverse_start > self.MAX_PRIMER_LEN:
            return None
        return forward_end, reverse_start

    def _extend_primer_one_base(
        self,
        mutated_seq: str,
        current_primer: str,
        overlap_seq: str,
        extension_start: int,
        extension_end: int,
        is_reverse: bool,
    ) -> tuple[str, float, int, int]:
        """
        Extend a primer by one nucleotide.

        :param mutated_seq: the template sequence.
        :param current_primer: the current primer (unused except for length cap).
        :param overlap_seq: the overlap region.
        :param extension_start: current start index of the extension template.
        :param extension_end: current end index of the extension template.
        :param is_reverse: whether this is the reverse primer.
        :return: ``(primer, tm, extension_start, extension_end)``.
        """
        if len(current_primer) >= self.MAX_PRIMER_LEN:
            return current_primer, calculate_tm(current_primer), extension_start, extension_end
        if is_reverse:
            if extension_start == 0:
                return current_primer, calculate_tm(current_primer), extension_start, extension_end
            extension_start = max(0, extension_start - 1)
            ext_template = mutated_seq[extension_start:extension_end]
            extension = reverse_complement(ext_template)
            primer = reverse_complement(overlap_seq) + extension
        else:
            if extension_end >= len(mutated_seq):
                return current_primer, calculate_tm(current_primer), extension_start, extension_end
            extension_end = min(len(mutated_seq), extension_end + 1)
            extension = mutated_seq[extension_start:extension_end]
            primer = overlap_seq + extension
        tm = calculate_tm(primer)
        return primer, tm, extension_start, extension_end

    # ------------------------------------------------------------------
    # Main entry point
    # ------------------------------------------------------------------

    def prepare_template(self, dna: str) -> tuple[str, int]:
        """
        Normalise the template and report the CDS start offset.

        The generator's codon arithmetic assumes the CDS starts at codon
        ``flank_size_codons`` (i.e. the template is ``flank + CDS + stop +
        flank``). A bare CDS (starting with ATG at the very beginning) has no
        flanks, so this method detects that case and reports a CDS offset of 0,
        letting primers extend into the coding sequence itself.

        :param dna: the user-supplied template (with or without flanks).
        :return: ``(template, flank_size_codons)`` — the template to use and the
            codon offset of the CDS start within it.
        """
        seq = dna.upper().strip()
        expected_atg = self.flank_size_bases
        # If the CDS start codon (ATG) sits at the expected offset, the template
        # already carries flanks — use it as-is.
        if len(seq) > expected_atg + 3 and seq[expected_atg : expected_atg + 3] == "ATG":
            return seq, self.flank_size_codons
        # Otherwise the input looks like a bare CDS (ATG at the start). Use it
        # with a zero offset so codon arithmetic and primer extension stay valid
        # without fabricating flanking sequence.
        return seq, 0

    def generate_primers(
        self, dna: str, mutations: list[Mutation] | list[str] | list[list[Mutation]]
    ) -> list[PrimerSet]:
        """
        Design forward/reverse primer pairs for all mutations on ``dna``.

        :param dna: the full template sequence (flanks + CDS + stop), or a bare
            CDS (which is automatically padded with flanking sequence).
        :param mutations: a flat list of mutation strings or parsed tuples, or a
            list of groups thereof.
        :return: a list of :class:`PrimerSet`, one per mutation sub-group.
        """
        template, flank_codons = self.prepare_template(dna)
        flat = self._flatten(mutations)
        primer_sets: list[PrimerSet] = []
        mutation_groups = mut.merge_close_mutations(flat, self.MERGE_DIST_NT)

        for group in mutation_groups:
            split_groups = mut.split_by_max_nt_changes(template, group, self.MAX_MUT_NT, flank_codons)
            previous_group: list[Mutation] = []
            pending = list(split_groups)
            while pending:
                sub_group = pending.pop(0)
                codon_starts = [((m[1] - 1) + flank_codons) * 3 for m in sub_group]
                codon_ends = [s + 3 for s in codon_starts]
                all_applied = previous_group + sub_group
                mutated_seq = self.create_mutated_sequence(template, all_applied, flank_size_codons=flank_codons)

                overlap_start, overlap_end, _ = self._find_optimal_overlap(mutated_seq, codon_starts, codon_ends)
                overlap_seq = mutated_seq[overlap_start:overlap_end]

                # Mutations outside the overlap must still sit inside one primer's extension, with at
                # least MIN_FLANK_AFTER_MUTATION template bases after the codon for annealing.
                reach = self._required_primer_reach(len(mutated_seq), codon_starts, overlap_start, overlap_end)
                if reach is None:
                    if len(sub_group) > 1:
                        # Cannot reach every mutation within MAX_PRIMER_LEN: design one pair per mutation.
                        pending[:0] = [[m] for m in sub_group]
                        continue
                    reach = (overlap_end, overlap_start)
                required_fwd_end, required_rev_start = reach

                # --- Forward primer ---
                fwd_start = overlap_end
                fwd_end = max(min(len(mutated_seq), overlap_end + self.MIN_EXTENSION_LEN), required_fwd_end)
                fwd_primer = overlap_seq + mutated_seq[fwd_start:fwd_end]
                fwd_tm = calculate_tm(fwd_primer)

                # --- Reverse primer ---
                rev_end = overlap_start
                rev_start = min(max(0, rev_end - self.MIN_EXTENSION_LEN), required_rev_start)
                rev_template = mutated_seq[rev_start:rev_end]
                rev_primer = reverse_complement(overlap_seq) + reverse_complement(rev_template)
                rev_tm = calculate_tm(rev_primer)

                # --- Balance Tm ---
                tm_diff = abs(fwd_tm - rev_tm)
                attempts = 0
                while (
                    tm_diff > self.MAX_TM_DIFF or fwd_tm < self.TARGET_TM or rev_tm < self.TARGET_TM
                ) and attempts < 30:
                    if fwd_tm < rev_tm and len(fwd_primer) < self.MAX_PRIMER_LEN:
                        fwd_primer, fwd_tm, fwd_start, fwd_end = self._extend_primer_one_base(
                            mutated_seq, fwd_primer, overlap_seq, fwd_start, fwd_end, is_reverse=False
                        )
                    elif len(rev_primer) < self.MAX_PRIMER_LEN:
                        rev_primer, rev_tm, rev_start, rev_end = self._extend_primer_one_base(
                            mutated_seq, rev_primer, overlap_seq, rev_start, rev_end, is_reverse=True
                        )
                    else:
                        break
                    tm_diff = abs(fwd_tm - rev_tm)
                    attempts += 1

                all_mut_set = {(m[0], m[1], m[2]) for m in all_applied}
                all_mut_list = sorted(all_mut_set, key=lambda x: x[1])
                set_id = "_".join(f"{m[0]}{m[1]}{m[2]}" for m in all_mut_list)
                depends_on: list[str] = [] if not primer_sets else [primer_sets[-1].set_id]

                fwd_gc, fwd_gc_status, _ = check_gc_content(fwd_primer)
                rev_gc, rev_gc_status, _ = check_gc_content(rev_primer)
                ovlp_gc, ovlp_gc_status, _ = check_gc_content(overlap_seq)

                primer_sets.append(
                    PrimerSet(
                        set_id=set_id,
                        depends_on=depends_on,
                        mutations=[f"{m[0]}{m[1]}{m[2]}" for m in sub_group],
                        all_covered_mutations=[f"{m[0]}{m[1]}{m[2]}" for m in all_mut_list],
                        overlap_sequence=overlap_seq,
                        overlap_tm=calculate_tm(overlap_seq),
                        forward_primer=fwd_primer,
                        reverse_primer=rev_primer,
                        forward_tm=fwd_tm,
                        reverse_tm=rev_tm,
                        forward_length=len(fwd_primer),
                        reverse_length=len(rev_primer),
                        overlap_length=len(overlap_seq),
                        tm_difference=tm_diff,
                        forward_gc_content=fwd_gc,
                        forward_gc_status=fwd_gc_status,
                        reverse_gc_content=rev_gc,
                        reverse_gc_status=rev_gc_status,
                        overlap_gc_content=ovlp_gc,
                        overlap_gc_status=ovlp_gc_status,
                    )
                )
                previous_group = list(all_applied)

        return primer_sets

    @staticmethod
    def _flatten(
        mutations: list[Mutation] | list[str] | list[list[Mutation]],
    ) -> list[Mutation]:
        """Accept mixed input (strings / tuples / groups) and return a flat parsed list."""
        flat: list[Mutation] = []
        for group in mutations:
            if isinstance(group, (list, tuple)) and all(isinstance(item, tuple) and len(item) == 3 for item in group):
                flat.extend(group)  # type: ignore[arg-type]
            elif isinstance(group, (list, tuple)) and all(isinstance(item, str) for item in group):
                flat.extend(parse_mutation(str(item)) for item in group)
            elif isinstance(group, str):
                flat.append(parse_mutation(group))
            elif isinstance(group, tuple):
                flat.append(group)
        return flat


def calculate_gc(seq: str) -> float:
    """Convenience wrapper around :func:`primut.core.sequence.calculate_gc_content`."""
    return calculate_gc_content(seq)
