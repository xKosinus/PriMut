"""
SLiCE / Gibson assembly primer design for PriMut.

Designs primers and overlaps for fragment assembly (circular or linear). The
overlap is the longest suffix/prefix match between fragments whose Tm lies in
the configured range; primers are the overlap plus a binding region extended to
a target Tm.
"""

from __future__ import annotations

from pydantic.dataclasses import dataclass

from primut.core.sequence import calculate_tm, reverse_complement


@dataclass(frozen=True)
class SLiCEFragment:
    """A fragment to be amplified for SLiCE/Gibson assembly."""

    name: str
    start: int
    end: int
    sequence: str
    is_insert: bool = True


@dataclass(frozen=True)
class SLiCEPrimer:
    """A primer designed for SLiCE/Gibson assembly."""

    name: str
    sequence: str
    tm: float
    length: int
    fragment_name: str
    is_forward: bool
    overlap_sequence: str = ""
    overlap_tm: float = 0.0
    overlap_length: int = 0


class SLiCEPrimerDesigner:
    """Design primers for SLiCE/Gibson assembly with configurable parameters."""

    def __init__(
        self,
        overlap_length_range: tuple[int, int] = (15, 25),
        overlap_tm_range: tuple[int, int] = (55, 65),
        primer_tm_target: float = 60.0,
        primer_tm_range: tuple[float, float] = (58.0, 62.0),
    ) -> None:
        """
        Create a designer.

        :param overlap_length_range: (min, max) overlap length in nucleotides.
        :param overlap_tm_range: (min, max) acceptable overlap Tm.
        :param primer_tm_target: target Tm for the binding region.
        :param primer_tm_range: (min, max) acceptable primer Tm.
        """
        self.overlap_min_len, self.overlap_max_len = overlap_length_range
        self.overlap_min_tm, self.overlap_max_tm = overlap_tm_range
        self.primer_tm_target = primer_tm_target
        self.primer_tm_min, self.primer_tm_max = primer_tm_range

    def find_optimal_overlap(self, seq1: str, seq2: str, circular: bool = False) -> tuple[str, int, float]:
        """
        Find the best overlap between the 3'-end of ``seq1`` and 5'-end of ``seq2``.

        :param seq1: the upstream sequence.
        :param seq2: the downstream sequence.
        :param circular: reserved for circular-assembly context (currently unused).
        :return: ``(overlap_sequence, overlap_length, overlap_tm)``.
        :raises ValueError: if no acceptable overlap is found.
        """
        for length in range(self.overlap_max_len, self.overlap_min_len - 1, -1):
            if len(seq1) < length or len(seq2) < length:
                continue
            overlap = seq1[-length:]
            if seq2[:length].upper() == overlap.upper():
                tm = calculate_tm(overlap)
                if self.overlap_min_tm <= tm <= self.overlap_max_tm:
                    return overlap, length, tm
        raise ValueError("No acceptable overlap found between fragments")

    def extend_to_tm(
        self, template: str, start_pos: int, direction: str, target_tm: float, max_length: int = 30
    ) -> tuple[str, float]:
        """
        Extend a binding region from ``start_pos`` to reach ``target_tm``.

        :param template: the template sequence.
        :param start_pos: the start index of the binding region.
        :param direction: ``"forward"`` (extend 3') or ``"reverse"`` (extend 5').
        :param target_tm: the target melting temperature.
        :param max_length: maximum primer length.
        :return: ``(primer_sequence, tm)``.
        """
        current = ""
        tm = 0.0
        if direction == "forward":
            for end in range(start_pos, min(len(template), start_pos + max_length)):
                current = template[start_pos : end + 1]
                tm = calculate_tm(current)
                if tm >= target_tm:
                    break
        else:
            for end in range(start_pos, max(start_pos - max_length, -1), -1):
                current = reverse_complement(template[end + 1 : start_pos + 1])
                tm = calculate_tm(current)
                if tm >= target_tm:
                    break
        return current, tm

    def design_primers(self, fragments: list[SLiCEFragment], circular: bool = True) -> list[SLiCEPrimer]:
        """
        Design primers for a set of fragments.

        :param fragments: the fragments in assembly order.
        :param circular: whether the assembly is circular.
        :return: a list of :class:`SLiCEPrimer`.
        :raises ValueError: if there are no fragments.
        """
        if not fragments:
            raise ValueError("No fragments provided")
        primers: list[SLiCEPrimer] = []
        n = len(fragments)
        for i, frag in enumerate(fragments):
            j = (i + 1) % n if circular else (i + 1 if i + 1 < n else None)
            if j is None:
                continue
            overlap, _len, tm = self.find_optimal_overlap(frag.sequence, fragments[j].sequence, circular)
            # Forward primer on the 5' end of this fragment (overlap with previous)
            prev = fragments[i - 1] if i > 0 else (fragments[n - 1] if circular else None)
            if prev is not None:
                ov_prev, _l, _t = self.find_optimal_overlap(prev.sequence, frag.sequence, circular)
                fwd, fwd_tm = self.extend_to_tm(frag.sequence, 0, "forward", self.primer_tm_target)
                primers.append(
                    SLiCEPrimer(
                        name=f"{frag.name}_for",
                        sequence=fwd,
                        tm=fwd_tm,
                        length=len(fwd),
                        fragment_name=frag.name,
                        is_forward=True,
                        overlap_sequence=ov_prev,
                        overlap_tm=_t,
                        overlap_length=len(ov_prev),
                    )
                )
            rev, rev_tm = self.extend_to_tm(frag.sequence, len(frag.sequence) - 1, "reverse", self.primer_tm_target)
            primers.append(
                SLiCEPrimer(
                    name=f"{frag.name}_rev",
                    sequence=rev,
                    tm=rev_tm,
                    length=len(rev),
                    fragment_name=frag.name,
                    is_forward=False,
                    overlap_sequence=overlap,
                    overlap_tm=tm,
                    overlap_length=len(overlap),
                )
            )
        return primers

    def validate_assembly(self, fragments: list[SLiCEFragment], circular: bool = True) -> dict[str, list[str]]:
        """
        Validate a set of fragments for assembly.

        :param fragments: the fragments in assembly order.
        :param circular: whether the assembly is circular.
        :return: a dict of issue category → list of messages.
        """
        issues: dict[str, list[str]] = {"short_fragments": [], "low_tm_overlaps": [], "high_tm_overlaps": []}
        n = len(fragments)
        for i, frag in enumerate(fragments):
            if len(frag.sequence) < self.overlap_min_len * 2:
                issues["short_fragments"].append(f"{frag.name} is shorter than 2x the min overlap")
            j = (i + 1) % n if circular else (i + 1 if i + 1 < n else None)
            if j is None:
                continue
            try:
                _ov, _len, tm = self.find_optimal_overlap(frag.sequence, fragments[j].sequence, circular)
                if tm < self.overlap_min_tm:
                    issues["low_tm_overlaps"].append(f"{frag.name}->{fragments[j].name}: Tm {tm:.1f} too low")
                elif tm > self.overlap_max_tm:
                    issues["high_tm_overlaps"].append(f"{frag.name}->{fragments[j].name}: Tm {tm:.1f} too high")
            except ValueError:
                issues["low_tm_overlaps"].append(f"{frag.name}->{fragments[j].name}: no acceptable overlap")
        return issues
