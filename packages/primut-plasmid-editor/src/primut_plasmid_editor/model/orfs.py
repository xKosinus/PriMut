"""
Open reading frame detection for plasmid sequences.

An :class:`ORF` runs from an ``ATG`` start codon through the first in-frame
stop codon (``TAA``/``TAG``/``TGA``), with the stop included in ``end``.
Coordinates are 0-based half-open on the plus strand regardless of the strand
an ORF is read on.

Phase 2A reports origin-spanning ORFs linearly (they are not wrapped back past
the sequence end); Phase 2B may refine circular ORF reporting.
"""

from __future__ import annotations

from dataclasses import dataclass

from Bio.Seq import Seq

from primut_plasmid_editor.model.annotations import Annotation, Segment

_STOP_CODONS: frozenset[str] = frozenset({"TAA", "TAG", "TGA"})


@dataclass(frozen=True)
class ORF:
    """A single open reading frame, with coordinates on the plus strand."""

    start: int
    end: int
    strand: int
    frame: int
    protein: str

    def to_annotation(self, annotation_id: str, name: str | None = None) -> Annotation:
        """Return an ``orf``-kind :class:`Annotation` covering this ORF's segment."""
        return Annotation(
            id=annotation_id,
            name=name if name is not None else f"ORF {self.start + 1}-{self.end}",
            kind="orf",
            segments=[Segment(self.start, self.end)],
            strand=self.strand,
            qualifiers={"protein": self.protein, "frame": str(self.frame)},
        )


def _scan(frame_codons: list[str], offset: int, frame: int, strand: int, min_aa: int) -> list[ORF]:
    """
    Return the ORFs in one reading frame of a codon list.

    ``frame_codons`` are the codons starting at ``offset`` on the plus strand
    (for the minus strand, ``offset`` is in reverse-complement space and will be
    mapped back). ``min_aa`` counts residues excluding the stop codon.
    """
    orfs: list[ORF] = []
    residues: list[str] = []
    start_codon_index: int | None = None
    for index, codon in enumerate(frame_codons):
        if start_codon_index is None:
            if codon == "ATG":
                start_codon_index = index
                residues = ["M"]
            continue
        if codon in _STOP_CODONS:
            protein = "".join(residues)
            if len(protein) >= min_aa:
                plus_start = offset + 3 * start_codon_index
                plus_end = offset + 3 * (index + 1)
                orfs.append(ORF(start=plus_start, end=plus_end, strand=strand, frame=frame, protein=protein + "*"))
            start_codon_index = None
            continue
        residues.append(str(Seq(codon).translate(table=1)))
    if start_codon_index is not None:
        # An unterminated ORF runs to the end of the sequence.
        protein = "".join(residues)
        if len(protein) >= min_aa:
            plus_start = offset + 3 * start_codon_index
            plus_end = offset + 3 * len(frame_codons)
            orfs.append(ORF(start=plus_start, end=plus_end, strand=strand, frame=frame, protein=protein))
    return orfs


def _frame_orfs(sequence: str, frame: int, strand: int, min_aa: int, length: int) -> list[ORF]:
    """Return the ORFs in one reading frame of one strand."""
    if strand == 1:
        codons = [sequence[i : i + 3] for i in range(frame, length - 2, 3)]
        return _scan(codons, frame, frame, strand, min_aa)
    rc = str(Seq(sequence).reverse_complement())
    codons = [rc[i : i + 3] for i in range(frame, length - 2, 3)]
    # Map reverse-complement coordinates back to plus-strand coordinates.
    orfs = _scan(codons, frame, frame, strand, min_aa)
    return [
        ORF(start=length - orf.end, end=length - orf.start, strand=strand, frame=frame, protein=orf.protein)
        for orf in orfs
    ]


def find_orfs(
    sequence: str,
    min_aa: int = 30,
    circular: bool = False,
    both_strands: bool = True,
) -> list[ORF]:
    """
    Return the open reading frames of ``sequence``.

    Scans all three frames on the plus strand and, when ``both_strands`` is
    true, the reverse complement as well. ``frame`` is the sense frame the ORF
    is read in (``0``/``1``/``2``); ``strand`` is ``-1`` for ORFs on the minus
    strand. ``min_aa`` counts residues excluding the stop codon. Origin-spanning
    ORFs on circular sequences are reported linearly, not wrapped.

    The result is sorted by start position, then end position.
    """
    upper = sequence.upper()
    length = len(upper)
    orfs: list[ORF] = []
    strands = (1, -1) if both_strands else (1,)
    for strand in strands:
        for frame in (0, 1, 2):
            orfs.extend(_frame_orfs(upper, frame, strand, min_aa, length))
    orfs.sort(key=lambda orf: (orf.start, orf.end, -orf.strand))
    return orfs
